from pathlib import Path
import json
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'
def read(x):return pd.read_csv(DB/(x+'.csv.gz'),low_memory=False)
F=['finger','peak','band']; ALL=F+['mass']; rng=np.random.default_rng(271226); B=4999
T=read('traits').set_index('accepted_key'); S=read('species').set_index('accepted_key')
basis=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(basis.isin(['used in the synthesis','measured digits','one adult CT specimen'])),'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
for v in pd.read_csv(R/'analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
 if v.key in U.index and pd.isna(U.loc[v.key,v.trait]): U.loc[v.key,v.trait]=v.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
U=np.log(U); scaling=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0)
U=(U-scaling.mean_log)/scaling.sd_log;U['family']=S.family
a=read('forest_species')
a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012',na=False)&a.value_kind.str.startswith('share')&a.method.isin(['capture','acoustic'])]
a=a.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].copy()
a['p_low']=1-a.center;a['p_high']=a.center;a['block']=a.method+'|'+a.forest+'|'+a.panel
d=pd.read_csv(R/'analysis/niche_three_traits_v1/multilayer_profiles.csv')
d=d[d.basis.isin(['db_effort','published_effort','simultaneous_equal_design'])].drop(columns=ALL+['family'])
def prob(r):
 p=np.array(json.loads(r.counts))/np.array(json.loads(r.efforts));return p/p.sum()
v=[prob(r) for r in d.itertuples()];d['p_low']=[p[0] for p in v];d['p_high']=[p[-1] for p in v]
ds={'binary':a,'multi_effort':d}
out=[]; detail=[]; cov=[]; residuals=[]
def effective(p):return p.sum()**2/np.sum(p*p) if p.sum()>0 else 0
def metric(v,l,h):
 # v: permutations x species x traits
 pool=v.mean(axis=1);var=((v-pool[:,None,:])**2).mean(axis=1)
 lo=np.einsum('bsc,s->bc',v,l);hi=np.einsum('bsc,s->bc',v,h)
 lv=np.einsum('bsc,s->bc',(v-lo[:,None,:])**2,l);hv=np.einsum('bsc,s->bc',(v-hi[:,None,:])**2,h)
 den=np.where(var>1e-12,var,np.nan)
 return np.stack(((hi-lo)/np.sqrt(den),(hv-lv)/den),axis=-1)
for lab,h0 in ds.items():
 for method in ['capture','acoustic']:
  h=h0[h0.method==method].join(U,on='key').dropna(subset=ALL+['family'])
  eligible=[]
  for block,g in h.groupby('block'):
   if len(g)>=4 and effective(g.p_low)>=2 and effective(g.p_high)>=2: eligible.append(block)
  h=h[h.block.isin(eligible)]
  cov.append([lab,method,len(h),h.forest.nunique(),h.key.nunique(),h.block.nunique()])
  if h.key.nunique()<10 or h.forest.nunique()<3:continue
  sp=h[['key','family']+ALL].drop_duplicates().sort_values('key').reset_index(drop=True)
  assert not sp.key.duplicated().any()
  # Residualize each trait by other two, mass, and family, with unique taxa equally weighted.
  Xfamily=pd.get_dummies(sp.family,dtype=float).to_numpy()
  resid=[]
  for c in F:
   X=np.c_[Xfamily,sp[[x for x in ALL if x!=c]].to_numpy()]
   y=sp[c].to_numpy();r=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
   resid.append(r)
  res=np.array(resid).T
  for i,row in sp.iterrows(): residuals.append([lab,method,row.key,row.family,*res[i]])
  idx=np.tile(np.arange(len(sp)),(B+1,1))
  for family,g in sp.groupby('family'):
   ids=g.index.to_numpy()
   if len(ids)>1:
    idx[1:,ids]=ids[np.argsort(rng.random((B,len(ids))),axis=1)]
  vals=res[idx]
  pos=pd.Series(sp.index,index=sp.key)
  forestscores={}
  for block,g in h.groupby('block'):
   l=g.p_low.to_numpy();u=g.p_high.to_numpy()
   z=metric(vals[:,g.key.map(pos).to_numpy(),:],l/l.sum(),u/u.sum())
   forest=g.forest.iloc[0]
   forestscores.setdefault(forest,[]).append(z)
   for j,c in enumerate(F):
    detail.append([lab,method,forest,block,len(g),effective(l),effective(u),c,*z[0,j]])
  fs={f:np.mean(v,axis=0) for f,v in forestscores.items()}
  Z=np.array(list(fs.values())); agg=Z.mean(axis=0)
  # Standardized observed and randomized deviations; all permutations share species labels.
  for j,c in enumerate(F):
   for k,kind in enumerate(['mean','dispersion']):
    v=agg[:,j,k];null=v[1:];mu=null.mean()
    p=(1+np.sum(np.abs(null-mu)>=abs(v[0]-mu)))/(B+1)
    jack=np.array([(Z[:,0,j,k].sum()-x)/(len(Z)-1) for x in Z[:,0,j,k]])
    out.append([lab,method,c,kind,len(Z),len(sp),h.block.nunique(),v[0],mu,np.quantile(null,.025),np.quantile(null,.975),p,jack.min(),jack.max()])
out=pd.DataFrame(out,columns=['dataset','method','trait','metric','forests','species','panels','effect','null_mean','null_lo','null_hi','p_perm','delete_forest_min','delete_forest_max'])
out['holm_primary']=np.nan
ids=out.index[out.dataset.eq('binary')]; order=out.loc[ids].sort_values('p_perm').index
out.loc[order,'holm_primary']=np.minimum(1,np.maximum.accumulate(out.loc[order,'p_perm'].to_numpy()*np.arange(len(order),0,-1)))
out.to_csv(O/'effects.csv',index=False)
pd.DataFrame(detail,columns=['dataset','method','forest','block','species','eff_low','eff_high','trait','mean','dispersion']).to_csv(O/'panels.csv',index=False)
pd.DataFrame(cov,columns=['dataset','method','profiles','forests','species','panels']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(residuals,columns=['dataset','method','key','family']+F).to_csv(O/'species_residuals.csv',index=False)
print(pd.read_csv(O/'coverage.csv').to_string(index=False));print(out.to_string(index=False))
