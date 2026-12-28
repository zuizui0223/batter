"""Disentangle individual raw trait-gap interactions in recurrent dyads."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'functional_axis_gedi_spacing_v1/run.py'
# Frozen source definitions only; do not execute the parent fits.
exec(compile(src.read_text().split("pairs=pairify(a)")[0],str(src),'exec'))
F=['finger','peak','band','mass']
loadings=pd.read_csv(R/'analysis/functional_trait_space_niche_v1/pca_loadings.csv',index_col=0)[F[:3]].to_numpy()
food=pd.read_csv(R/'analysis/congeneric_diet_niche_v1/pairs.csv.gz')
food_pairs=set(food.loc[food.same_food,'pair'])
def augment(h):
 q=pairify(h)
 for c in F:
  q[c+'_signed']=q.hi.map(P[c])-q.lo.map(P[c])
  q[c+'_abs']=q[c+'_signed'].abs()
 assert np.isfinite(q[[c+'_signed' for c in F]]).all().all()
 assert np.allclose(q[[c+'_signed' for c in F[:3]]].to_numpy()@loadings.T,q[['PC1_diff','PC2_diff','PC3_diff']].to_numpy(),atol=1e-9)
 q['congeneric']=q.a.map(P.genus).eq(q.b.map(P.genus));q['shared_food']=q.pair.isin(food_pairs)
 return q
pairs=augment(a);pairs.to_csv(O/'component_pairs.csv',index=False)
known=['db_effort','simultaneous_equal_design','published_effort']
native={'native_effort':augment(d[d.basis.isin(known)]),'native_all':augment(d)}
coverage=[];effects=[];diagnostics=[];nested=[];rotation=[]
def prune(h,terms,y,panel=True):
 q=h.dropna(subset=terms+[y]).copy()
 while len(q):
  n=len(q);q=q[q.groupby('pair').forest.transform('nunique')>=2]
  if panel:q=q[q.groupby('block').pair.transform('nunique')>=2]
  if len(q)==n:break
 return q.reset_index(drop=True)
def design(q,terms,y,panel=True):
 if not len(q):return None
 X=q[terms].to_numpy(float);Y=q[y].to_numpy(float);w=1/np.sqrt(q.groupby('forest').pair.transform('size').to_numpy(float))
 D=pd.get_dummies(q.pair,dtype=float).to_numpy()
 if panel:D=np.c_[D,pd.get_dummies(q.block,dtype=float).to_numpy()]
 D*=w[:,None];Z=np.c_[X,Y]*w[:,None]
 coef,_,rk,_=np.linalg.lstsq(D,Z,rcond=1e-10);Z-=D@coef;X=Z[:,:-1];Y=Z[:,-1]
 if len(q)-rk-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
 return X,Y
def solve(d,full_detail=False):
 if d is None:return None
 X,Y=d
 b=np.linalg.lstsq(X,Y,rcond=None)[0]
 if not full_detail:return b
 sse=float(np.sum((Y-X@b)**2));ss=float(Y@Y)
 return b,sse,ss
def vectors(h,terms,y,detail=False,panel=True):
 des=design(h,terms,y,panel);b=solve(des)
 if b is None:return None
 out=b.tolist();names=terms.copy()
 # direct coefficient differences, same units (frozen log SD).
 if detail:
  for i,j in [(0,1),(0,2),(1,2)]:
   out.append(b[i]-b[j]);names.append(terms[i]+' - '+terms[j])
  X,Y=des
  for i in range(3):
   ix2=[i,3];v=np.linalg.lstsq(X[:,ix2],Y,rcond=None)[0];out.append(v[0]);names.append('one_'+terms[i])
 return np.array(out),names,des
def statistic(h,method,guild,scope,y,sample,envs,kind,primary=False,detail=False,panel=True):
 h=h.copy();terms=[]
 for e in envs:
  for c in F:
   k=c+'_'+kind+'@'+e;h[k]=h[c+'_'+kind]*h[e];terms.append(k)
 diag_start=len(diagnostics);nested_start=len(nested)
 q=prune(h,terms,y,panel);nf=q.forest.nunique();sp=sorted(set(q.a)|set(q.b));nu=q.pair.nunique()
 row=dict(method=method,guild=guild,scope=scope,outcome=y,sample=sample,env='+'.join(envs),kind=kind,primary=primary,panel=panel,raw_rows=len(h),rows=len(q),forests=nf,species=len(sp),pairs=nu,blocks=q.block.nunique(),fit=False,complete_deletions=False)
 coverage.append(row)
 if nf<3 or len(sp)<10 or nu<10:return
 v=vectors(q,terms,y,detail,panel)
 if v is None:return
 b,names,des=v;row['fit']=True;X,Y=des
 if detail:
  assert len(terms)==4
  bs,sse,ss=solve(des,True)
  # Correlation and VIF of weighted-within-fixed-effect predictors, no test selection.
  norms=np.linalg.norm(X,axis=0);Xn=X/norms;condition=np.linalg.cond(Xn);corr=Xn.T@Xn
  vif=np.diag(np.linalg.inv(corr))
  diagnostics.append(dict(**row,condition=condition,within_R2=1-sse/ss,**{f'vif_{c}':v for c,v in zip(F,vif)},**{f'corr_{F[i]}_{F[j]}':corr[i,j] for i in range(4) for j in range(i+1,4)}))
  for i,c in enumerate(F):
   ix2=[j for j in range(4) if j!=i];vdrop=np.linalg.lstsq(X[:,ix2],Y,rcond=None)[0];drop=float(np.sum((Y-X[:,ix2]@vdrop)**2))
   z=dict(**row,term=terms[i],partial_R2=(drop-sse)/drop if drop>0 else np.nan,full_R2=1-sse/ss,drop_R2=1-drop/ss)
   if c!='mass':
    ix1=[i,3];b1=np.linalg.lstsq(X[:,ix1],Y,rcond=None)[0];ss1=float(np.sum((Y-X[:,ix1]@b1)**2));z.update(one_beta=b1[0],one_R2=1-ss1/ss)
   nested.append(z)
 ses=[];ranges=[]
 for axis,keys in [('forest',q.forest.unique()),('species',sp),('pair',q.pair.unique())]:
  vv=[]
  for k in keys:
   r=q[(q.a!=k)&(q.b!=k)] if axis=='species' else q[q[axis]!=k]
   r=prune(r,terms,y,panel);u=vectors(r,terms,y,detail,panel)
   if u is not None:vv.append(u[0])
  if len(vv)==len(keys) and len(vv)>=3:
   vs=np.array(vv);ses.append(np.sqrt((len(vs)-1)/len(vs)*((vs-vs.mean(0))**2).sum(0)));ranges.append([vs.min(0),vs.max(0)])
  else:ses.append(np.full(len(b),np.nan));ranges.append([np.full(len(b),np.nan)]*2)
 row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses);df=min(nf,len(sp),nu)-1
 for record in diagnostics[diag_start:]+nested[nested_start:]:record['complete_deletions']=row['complete_deletions']
 for i,k in enumerate(names):
  ci=t.ppf(.975,df)*se[i];p=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
  effects.append(dict(**row,term=k,term_type='joint' if i<len(terms) else 'contrast' if ' - ' in k else 'one_mass',beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=p,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i],pair_delete_min=ranges[2][0][i],pair_delete_max=ranges[2][1][i]))
 if kind=='signed' and sample=='primary' and envs==['upper30'] and scope=='family':
  prev=pd.read_csv(R/'analysis/functional_axis_gedi_spacing_v1/effects.csv')
  r=prev[(prev.method==method)&(prev.guild==guild)&(prev['sample']=='primary')&(prev.spec=='joint')&(prev.outcome==y)&(prev.unit=='pair')].set_index('term')
  if all(c+'_diff@upper30' in r.index for c in PC):
   expected=loadings.T@r.loc[[c+'_diff@upper30' for c in PC[:3]],'beta'].to_numpy();expected=np.r_[expected,r.loc['mass_diff@upper30','beta']]
   assert np.allclose(expected,b[:4],atol=1e-9)
   for i,c in enumerate(F):rotation.append(dict(method=method,guild=guild,outcome=y,term=terms[i],fit_beta=b[i],rotated_pc_beta=expected[i],abs_error=abs(expected[i]-b[i])))
for m in ['capture','acoustic']:
 focal='fruit' if m=='capture' else 'aerial';h0=pairs[pairs.method==m]
 for g in ['pooled']+G:
  h=h0 if g=='pooled' else h0[h0.guild==g];z=merge_env(h)
  statistic(z,m,g,'family','absolute_gap','primary',['upper30'],'abs',primary=g==focal,detail=g in ['pooled',focal])
  if g not in ['pooled',focal]:continue
  # Signed raw coefficients are exact rotations of the previous joint PC interactions.
  for y in ['signed_gap','absolute_gap']:
   statistic(z,m,g,'family',y,'primary',['upper30'],'signed')
   statistic(merge_env(h),m,g,'family',y,'lower_adjusted',['upper30','lower'],'signed')
  for label,support,exclude,n,envs0 in [
   ('n20','primary',(),20,['upper30']),('reference_only','primary',('Nouragues','Redwood_CA'),10,['upper30']),('no_BDFFP','primary',('BDFFP',),10,['upper30']),
   ('upper20','primary',(),10,['upper']),('near20','near',(),10,['upper']),('lower_adjusted','primary',(),10,['upper30','lower']),
   ('pgap','primary',(),10,['pgap']),('trough','primary',(),10,['trough'])]:
   v=merge_env(h[h.n>=n],support,exclude);statistic(v,m,g,'family','absolute_gap',label,envs0,'abs')
  for scope,filtered in [('genus',h[h.congeneric]),('shared_food',h[h.shared_food])]:
   statistic(merge_env(filtered),m,g,scope,'absolute_gap','primary',['upper30'],'abs')
  for sample,h2 in native.items():
   h2=h2[h2.method==m];h2=h2 if g=='pooled' else h2[h2.guild==g]
   for y in ['absolute_gap','width_gap']:
    statistic(merge_env(h2),m,g,'family',y,sample,['upper30'],'abs')
 print(m,'complete',flush=True)
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
sel=E.primary&E.term_type.eq('joint')&E.term.isin([c+'_abs@upper30' for c in F[:3]])&E.p.notna()
p=E.loc[sel,'p'].sort_values()
if len(p):E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(6,6-len(p),-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False)
pd.DataFrame(diagnostics).to_csv(O/'collinearity.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested_models.csv',index=False);pd.DataFrame(rotation).to_csv(O/'rotation_check.csv',index=False)
print(C[(C['sample']=='primary')&(C.kind=='abs')&(C.scope=='family')].to_string(index=False))
print(E[(E['sample']=='primary')&(E.guild.isin(['fruit','aerial','pooled']))&(E.scope=='family')][['method','guild','outcome','kind','term','forests','species','pairs','beta','lo','hi','p','p_holm']].to_string(index=False))
