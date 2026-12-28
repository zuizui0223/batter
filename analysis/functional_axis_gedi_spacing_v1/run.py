"""Repeated species and dyadic tests of GEDI-conditioned trait-axis expression."""
from pathlib import Path
source=Path(__file__).resolve().parent.parent/'within_guild_phylo_niche_v1/run.py'
# Reuse exactly PR134 canonical data, covariance correction, static GLS, and fixed inputs.
exec(compile(source.read_text().split("for (lab,m),h0 in sets.items():")[0],str(source),'exec'))
PC=['PC1','PC2','PC3','mass'];G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
P=pd.read_csv(R/'analysis/functional_trait_space_niche_v1/trait_space.csv').set_index('accepted_key')
a=a.join(P[PC[:3]],on='key');d=d[d.method.isin(['capture','acoustic'])].join(P[PC[:3]],on='key')
for h in [a,d]:h['block']=h.block+'|'+h.family;h.dropna(subset=PC+['family'],inplace=True)
a=a[a.guild.isin(G)];d=d[d.guild.isin(G)]
old=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment.csv')
new=pd.read_csv(R/'analysis/acoustic_gedi_expansion_v1/environment_new.csv')
env=pd.concat([old,new],ignore_index=True);scale=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment_scale.csv',index_col=0)
metrics=['upper30','upper','lower','pgap','trough']
env[metrics]=(env[metrics]-scale.loc[metrics,'mean'])/scale.loc[metrics,'sd']
assert not env[['forest','support']].duplicated().any()
def merge_env(h,support='primary',exclude=()):
 e=env[env.eligible & env.support.eq(support)].set_index('forest')
 return h[~h.forest.isin(exclude)].join(e[metrics],on='forest',how='inner').reset_index(drop=True)
def pairify(h):
 out=[]
 for block,q in h.groupby('block'):
  assert not q.key.duplicated().any()
  for x,y in itertools.combinations(q.sort_values('key').itertuples(),2):
   if x.PC1==y.PC1:continue
   hi,lo=(x,y) if x.PC1>y.PC1 else (y,x)
   v=dict(method=x.method,forest=x.forest,block=block,guild=x.guild,family=x.family,pair=x.key+'|'+y.key,a=x.key,b=y.key,hi=hi.key,lo=lo.key,n=min(x.n,y.n),signed_gap=hi.center-lo.center,absolute_gap=abs(hi.center-lo.center),**{c+"_diff":getattr(hi,c)-getattr(lo,c) for c in PC})
   if hasattr(x,'width'):v['width_gap']=abs(x.width-y.width)
   out.append(v)
 return pd.DataFrame(out)
pairs=pairify(a)
pairs.to_csv(O/'oriented_pairs.csv',index=False)
# Coverage/pruning and weighted two-way FE. Do not reuse the static GLS analysis's global lists.
coverage=[];effects_fe=[];ranks=[]
def prep_fe(h,terms,y,unit,panel):
 q=h.dropna(subset=terms+[y]).copy()
 while len(q):
  n=len(q);q=q[q.groupby(unit).forest.transform('nunique')>=2]
  if panel:q=q[q.groupby('block')[unit].transform('nunique')>=2]
  if len(q)==n:break
 return q.reset_index(drop=True)
def fit_fe(q,terms,y,unit,panel):
 if len(q)==0:return None
 X=q[terms].to_numpy(float);Y=q[y].to_numpy(float)
 w=1/np.sqrt(q.groupby('forest')[unit].transform('size').to_numpy(float))
 D=pd.get_dummies(q[unit],dtype=float).to_numpy()
 if panel:D=np.c_[D,pd.get_dummies(q.block,dtype=float).to_numpy()]
 D*=w[:,None];Z=np.c_[X,Y]*w[:,None]
 coef,_,rk,_=np.linalg.lstsq(D,Z,rcond=1e-10);Z=Z-D@coef;X=Z[:,:-1];Y=Z[:,-1]
 if len(q)-rk-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
 return np.linalg.lstsq(X,Y,rcond=None)[0]
def fe(h,method,guild,y,sample,spec,envs,unit='pair',panel=True,short=False,primary=False):
 h=h.copy();pair=unit=='pair';traits=[c+'_diff' for c in PC] if pair else PC.copy()
 if short:traits=[traits[0],traits[-1]]
 terms=[]
 # Pair-only model permits overall environment slope at the mean trait differences.
 if not panel:
  for e in envs:terms.append(e)
  means=h[[unit]+traits].drop_duplicates(unit)[traits].mean()
 else:means=pd.Series(0.,index=traits)
 for e in envs:
  for c in traits:
   k=c+'@'+e;h[k]=(h[c]-means[c])*h[e];terms.append(k)
 q=prep_fe(h,terms,y,unit,panel);nf=q.forest.nunique();sp=sorted(set(q.a)|set(q.b)) if pair else sorted(q.key.unique());nu=q[unit].nunique()
 row=dict(method=method,guild=guild,outcome=y,sample=sample,spec=spec,env='+'.join(envs),unit=unit,panel=panel,primary=primary,raw_rows=len(h),rows=len(q),forests=nf,species=len(sp),units=nu,blocks=q.block.nunique(),fit=False,complete_deletions=False)
 coverage.append(row)
 if nf<3 or len(sp)<10 or nu<10:return
 b=fit_fe(q,terms,y,unit,panel)
 if b is None:return
 row['fit']=True;ses=[];ranges=[]
 levels=[('forest',q.forest.unique()),('species',sp)]+([('pair',q.pair.unique())] if pair else [])
 for axis,keys in levels:
  vv=[]
  for key in keys:
   z=q[(q.a!=key)&(q.b!=key)] if axis=='species' and pair else q[q['key' if axis=='species' else axis]!=key]
   z=prep_fe(z,terms,y,unit,panel);v=fit_fe(z,terms,y,unit,panel)
   if v is not None:vv.append(v)
  if len(vv)==len(keys) and len(vv)>=3:
   z=np.array(vv);ses.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)));ranges.append([z.min(0),z.max(0)])
  else:ses.append(np.full(len(terms),np.nan));ranges.append([np.full(len(terms),np.nan)]*2)
 row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses);df=min(nf,len(sp),nu)-1
 if not pair:ranges.append([np.full(len(terms),np.nan)]*2)
 for i,k in enumerate(terms):
  ci=t.ppf(.975,df)*se[i];p=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
  effects_fe.append(dict(**row,term=k,beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=p,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i],pair_delete_min=ranges[2][0][i],pair_delete_max=ranges[2][1][i]))
def rankdiag(h,method,guild):
 q=h.groupby(['pair','forest'],as_index=False).agg(signed_gap=('signed_gap','mean'),absolute_gap=('absolute_gap','mean'),upper30=('upper30','first'))
 for key,z in q.groupby('pair'):
  if len(z)<2:continue
  p=(z.signed_gap>1e-9).sum();n=(z.signed_gap< -1e-9).sum();tt=len(z)-p-n
  slope=np.polyfit(z.upper30,z.signed_gap,1)[0] if z.upper30.nunique()>=2 else np.nan
  ab=np.polyfit(z.upper30,z.absolute_gap,1)[0] if z.upper30.nunique()>=2 else np.nan
  ranks.append(dict(method=method,guild=guild,pair=key,forests=len(z),high_PC1_higher=p,high_PC1_lower=n,ties=tt,rank_switch=bool(p and n),mean_signed_gap=z.signed_gap.mean(),slope_signed=slope,slope_absolute=ab))
# All same-guild dyads, focal plus pooled; no alternative metric search.
for m in ['capture','acoustic']:
 focal='fruit' if m=='capture' else 'aerial'
 h0=pairs[pairs.method==m];h1=a[a.method==m]
 for g in ['pooled']+G:
  h=h0 if g=='pooled' else h0[h0.guild==g];z=merge_env(h)
  fe(z,m,g,'signed_gap','primary','joint',['upper30'],primary=g==focal)
  rankdiag(z,m,g)
  # Remaining guilds screened in primary-like model only.
  if g not in ['pooled',focal]:continue
  fe(z,m,g,'absolute_gap','primary','joint',['upper30'])
  fe(z,m,g,'signed_gap','primary','pair_FE_only',['upper30'],panel=False)
  fe(z,m,g,'absolute_gap','primary','pair_FE_only',['upper30'],panel=False)
  fe(z,m,g,'signed_gap','primary','PC1_mass',['upper30'],short=True)
  for sample,support,exclude,n,metrics0 in [
   ('n20','primary',(),20,['upper30']),('reference_only','primary',('Nouragues','Redwood_CA'),10,['upper30']),('no_BDFFP','primary',('BDFFP',),10,['upper30']),
   ('upper20','primary',(),10,['upper']),('near20','near',(),10,['upper']),('lower_adjusted','primary',(),10,['upper30','lower']),
   ('pgap','primary',(),10,['pgap']),('trough','primary',(),10,['trough'])]:
   v=merge_env(h[h.n>=n],support,exclude);fe(v,m,g,'signed_gap',sample,'joint',metrics0)
   fe(v,m,g,'absolute_gap',sample,'joint',metrics0)
  s=h1 if g=='pooled' else h1[h1.guild==g];v=merge_env(s)
  fe(v,m,g,'center','primary','joint',['upper30'],unit='key')
  fe(v,m,g,'center','primary','PC1_mass',['upper30'],unit='key',short=True)
  # Static association conditional on phylogenetic residual covariance.
  for c in PC:v[c+'@upper30']=v[c]*v.upper30
  analyze(v,'binary_GEDI',m,g,'center','joint_axis_env',PC+[c+'@upper30' for c in PC],'full',False)
  # Native profiles: no independent width from two-bin observations.
  for sample,h2 in [('native_effort',d[d.basis.isin(known)]),('native_all',d)]:
   h2=h2[h2.method==m];h2=h2 if g=='pooled' else h2[h2.guild==g]
   for y in ['center','width']:
    fe(merge_env(h2),m,g,y,sample,'joint',['upper30'],unit='key')
 print(m,'complete',flush=True)
C=pd.DataFrame(coverage);E=pd.DataFrame(effects_fe);E['p_holm']=np.nan
mask=E.primary&E.term.eq('PC1_diff@upper30')&E.p.notna();p=E.loc[mask,'p'].sort_values()
if len(p):E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(2,2-len(p),-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False);pd.DataFrame(cov).to_csv(O/'static_phylo_coverage.csv',index=False);pd.DataFrame(effects).to_csv(O/'static_phylo_effects.csv',index=False)
Q=pd.DataFrame(ranks);Q.to_csv(O/'rank_pairs.csv',index=False)
summary=Q.groupby(['method','guild']).agg(pairs=('pair','nunique'),switches=('rank_switch','sum'),pair_mean_signed_gap=('mean_signed_gap','mean'),mean_signed_slope=('slope_signed','mean'),negative_signed_slope=('slope_signed',lambda v:(v<0).sum()),mean_absolute_slope=('slope_absolute','mean'),negative_absolute_slope=('slope_absolute',lambda v:(v<0).sum())).reset_index()
Q['agreement']=Q.high_PC1_higher/(Q.high_PC1_higher+Q.high_PC1_lower).replace(0,np.nan)
summary=summary.merge(Q.groupby(['method','guild']).agreement.mean().reset_index(),on=['method','guild'])
summary.to_csv(O/'rank_summary.csv',index=False)
print(C[(C['sample']=='primary')&(C.spec=='joint')&(C.outcome=='signed_gap')].to_string(index=False))
print(E[(E.term.str.startswith('PC1'))&(E.guild.isin(['fruit','aerial','pooled']))][['method','guild','sample','spec','outcome','unit','term','forests','species','units','beta','lo','hi','p','p_holm']].to_string(index=False))
print(summary.to_string(index=False))
