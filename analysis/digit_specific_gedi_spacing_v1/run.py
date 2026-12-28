"""Direct source-matched digit-specific canopy-spacing contrasts."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'within_guild_phylo_niche_v1/run.py'
exec(compile(src.read_text().split("for (lab,m),h0 in sets.items():")[0],str(src),'exec'))
# Rebuild source triplets from canonical trait_values, using a separate namespace.
ds=R/'analysis/digit_decomposition_v1/run.py'
ns={'__file__':__file__}
exec(compile(ds.read_text().split("a=read('forest_species')")[0],str(ds),'exec'),ns)
B=ns['ms'];L=np.log(1.1)
G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
for h in [a,d]:h['block']=h.block+'|'+h.family
a=a[a.guild.isin(G)];d=d[d.guild.isin(G)&d.method.isin(['capture','acoustic'])]
env=pd.concat([pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment.csv'),pd.read_csv(R/'analysis/acoustic_gedi_expansion_v1/environment_new.csv')],ignore_index=True)
sc=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment_scale.csv',index_col=0)
metrics=['upper30','upper','lower','pgap','trough'];env[metrics]=(env[metrics]-sc.loc[metrics,'mean'])/sc.loc[metrics,'sd']
assert not env[['forest','support']].duplicated().any()
def merge_env(h,support='primary',exclude=()):
 e=env[env.eligible&env.support.eq(support)].set_index('forest')
 return h[~h.forest.isin(exclude)].join(e[metrics],on='forest',how='inner').reset_index(drop=True)
food=pd.read_csv(R/'analysis/congeneric_diet_niche_v1/pairs.csv.gz');food_pairs=set(food.loc[food.same_food,'pair'])
F=['d3rel','d5rel','fa','mass','peak','band']
def pairify(h,b):
 # common source-specific logs; same 10% unit for digit and forearm.
 z=b[['d3_rel','d5_rel','fa','ratio','extent']].rename(columns={'d3_rel':'d3rel','d5_rel':'d5rel','ratio':'direct_ratio'}).div(L)
 q=h.join(z,on='key').dropna(subset=F+['family','guild'])
 rows=[]
 for block,g in q.groupby('block'):
  assert not g.key.duplicated().any()
  for x,y in itertools.combinations(g.sort_values('key').itertuples(),2):
   hi,lo=(x,y) if x.direct_ratio>=y.direct_ratio else (y,x)
   p=x.key+'|'+y.key
   v=dict(method=x.method,forest=x.forest,block=block,guild=x.guild,family=x.family,pair=p,a=x.key,b=y.key,hi=hi.key,lo=lo.key,n=min(x.n,y.n),signed_gap=hi.center-lo.center,absolute_gap=abs(hi.center-lo.center),congeneric=x.genus==y.genus,shared_food=p in food_pairs)
   for c in F+['direct_ratio','extent','finger']:
    k=getattr(hi,c)-getattr(lo,c);v[c+'_signed']=k;v[c+'_abs']=abs(k)
   if hasattr(x,'width'):v['width_gap']=abs(x.width-y.width)
   rows.append(v)
 return pd.DataFrame(rows)
pairs={k:pairify(a,v) for k,v in B.items()}
pairs['direct'].to_csv(O/'pairs_direct.csv',index=False)
# Import exact prior weighted FE design (definition only).
parent=R/'analysis/component_gap_gedi_v1/run.py'
s=parent.read_text();exec(compile(s[s.index('def prune('):s.index('def solve(')],str(parent),'exec'))
coverage=[];effects=[];diag=[];nested=[];rotation=[]
def stat(h,m,g,scope,y,sample,envs0,kind='abs',model='digits',primary=False,detail=False):
 cols={'digits':F,'ratio_extent':['direct_ratio','extent','fa','mass','peak','band'],'direct_ratio':['direct_ratio','fa','mass','peak','band'],'canonical_ratio':['finger','fa','mass','peak','band'],'mass_only_size':['d3rel','d5rel','mass','peak','band'],'forearm_only_size':['d3rel','d5rel','fa','peak','band']}[model]
 h=h.copy();terms=[]
 for e in envs0:
  for c in cols:
   k=c+'_'+kind+'@'+e;h[k]=h[c+'_'+kind]*h[e];terms.append(k)
 q=prune(h,terms,y);nf=q.forest.nunique();sp=sorted(set(q.a)|set(q.b));nu=q.pair.nunique()
 row=dict(method=m,guild=g,scope=scope,outcome=y,sample=sample,env='+'.join(envs0),kind=kind,model=model,primary=primary,raw_rows=len(h),rows=len(q),forests=nf,species=len(sp),pairs=nu,blocks=q.block.nunique(),fit=False,complete_deletions=False)
 coverage.append(row)
 if nf<3 or len(sp)<10 or nu<10:return
 def fit(z):
  d0=design(z,terms,y)
  if d0 is None:return None
  X,Y=d0;b=np.linalg.lstsq(X,Y,rcond=None)[0];v=b.tolist();names=terms.copy()
  if model=='digits' and len(envs0)==1:
   v.append(b[0]-b[1]);names.append('D3_minus_D5')
   if kind=='signed':
    v.extend([(b[0]-b[1])/2,b[0]+b[1]]);names.extend(['ratio_rotation','extent_rotation'])
   if detail:
    for i in [0,1]:
     j=[i,2,3,4,5];u=np.linalg.lstsq(X[:,j],Y,rcond=None)[0];v.append(u[0]);names.append('one_'+terms[i])
  return np.array(v),names,d0
 fit0=fit(q)
 if fit0 is None:return
 b,names,(X,Y)=fit0;row['fit']=True
 ss=Y@Y;sse=np.sum((Y-X@b[:len(terms)])**2)
 if detail:
  z=X/np.linalg.norm(X,axis=0);corr=z.T@z;vif=np.diag(np.linalg.inv(corr))
  diag.append(dict(**row,condition=np.linalg.cond(z),within_R2=1-sse/ss,**{f'vif_{c}':v for c,v in zip(cols,vif)},corr_D3_D5=corr[0,1]))
  for i,c in enumerate(cols):
   xx=np.delete(X,i,axis=1);bb=np.linalg.lstsq(xx,Y,rcond=None)[0];drop=np.sum((Y-xx@bb)**2)
   nested.append(dict(**row,term=terms[i],partial_R2=(drop-sse)/drop,full_R2=1-sse/ss,drop_R2=1-drop/ss))
 ses=[];ranges=[]
 for axis,keys in [('forest',q.forest.unique()),('species',sp),('pair',q.pair.unique())]:
  vv=[]
  for k in keys:
   z=q[(q.a!=k)&(q.b!=k)] if axis=='species' else q[q[axis]!=k]
   v=fit(prune(z,terms,y))
   if v is not None:vv.append(v[0])
  if len(vv)==len(keys) and len(vv)>=3:
   z=np.array(vv);ses.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)));ranges.append([z.min(0),z.max(0)])
  else:ses.append(np.full(len(b),np.nan));ranges.append([np.full(len(b),np.nan)]*2)
 row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses);df=min(nf,len(sp),nu)-1
 for rec in diag+nested:
  if all(rec[k]==row[k] for k in ['method','guild','scope','outcome','sample','env','kind','model']):rec['complete_deletions']=row['complete_deletions']
 for i,k in enumerate(names):
  ci=t.ppf(.975,df)*se[i];p=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
  effects.append(dict(**row,term=k,term_type='joint' if i<len(terms) else 'derived',beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=p,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i],pair_delete_min=ranges[2][0][i],pair_delete_max=ranges[2][1][i],within_R2=1-sse/ss))
for m in ['capture','acoustic']:
 focal='fruit' if m=='capture' else 'aerial'
 h0=pairs['direct'][pairs['direct'].method==m]
 for g in ['pooled']+G:
  h=h0 if g=='pooled' else h0[h0.guild==g]
  z=merge_env(h)
  stat(z,m,g,'family','absolute_gap','primary',['upper30'],primary=g==focal,detail=g in ['pooled',focal])
  if g not in ['pooled',focal]:continue
  for y in ['signed_gap','absolute_gap']:
   stat(z,m,g,'family',y,'primary',['upper30'],'signed')
   stat(z,m,g,'family',y,'primary',['upper30'],'signed','ratio_extent')
   stat(z,m,g,'family',y,'lower_adjusted',['upper30','lower'],'signed')
  # exact same complete-case cohort for ratio / extent and ratio-only comparison
  z=z.dropna(subset=[c+'_abs' for c in F]+['finger_abs'])
  for model in ['digits','ratio_extent','direct_ratio','canonical_ratio','mass_only_size','forearm_only_size']:
   stat(z,m,g,'family','absolute_gap','matched_ratio',['upper30'],'abs',model)
  for lab,support,ex,n,ee in [('n20','primary',(),20,['upper30']),('no_BDFFP','primary',('BDFFP',),10,['upper30']),('reference_only','primary',('Nouragues','Redwood_CA'),10,['upper30']),('upper20','primary',(),10,['upper']),('near20','near',(),10,['upper']),('lower_adjusted','primary',(),10,['upper30','lower']),('pgap','primary',(),10,['pgap']),('trough','primary',(),10,['trough'])]:
   stat(merge_env(h[h.n>=n],support,ex),m,g,'family','absolute_gap',lab,ee)
  for lab in ['castillo','castillo_n3']:
   w=pairs[lab];w=w[w.method==m];w=w if g=='pooled' else w[w.guild==g]
   stat(merge_env(w),m,g,'family','absolute_gap',lab,['upper30'])
  for scope,w in [('genus',h[h.congeneric]),('shared_food',h[h.shared_food])]:
   stat(merge_env(w),m,g,scope,'absolute_gap','primary',['upper30'])
  for lab,w in [('native_effort',d[d.basis.isin(known)]),('native_all',d)]:
   w=pairify(w,B['direct']);w=w[w.method==m];w=w if g=='pooled' else w[w.guild==g]
   for y in ['absolute_gap','width_gap']:stat(merge_env(w),m,g,'family',y,lab,['upper30'])
 print(m,'complete',flush=True)
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
sel=E.primary&E.term.isin(['d3rel_abs@upper30','d5rel_abs@upper30'])&E.p.notna();p=E.loc[sel,'p'].sort_values()
if len(p):E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(4,4-len(p),-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False);pd.DataFrame(diag).to_csv(O/'collinearity.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested_models.csv',index=False)
print(C[C.primary].to_string(index=False));print(E[E.primary][['term','beta','lo','hi','p','p_holm']].to_string(index=False))
