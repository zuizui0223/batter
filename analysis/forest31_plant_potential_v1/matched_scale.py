"""Identical bat observations across spatial extent and equal minimum flora support."""
from pathlib import Path
import numpy as np, pandas as pd
P=Path(__file__).parent;O=P/'outputs'
a=pd.read_csv(O/'resource_potential_profiles.csv.gz')
v=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest_species_bridge.csv.gz')
v=v[v.guild.eq('fruit')&v.method.eq('capture')].copy()
a=a[(a.fruit_position_factor==.8)&(a.threshold=='absolute_10m')&a['mode'].eq('annual_unweighted')&a.eligible].copy()
names=['presence_union','presence_GBIF_scientificName_facet','presence_iNaturalist']
records=[];site=[];boot=[]
rng=np.random.default_rng(20261229)
def keep(z):return z[z.groupby('bat_key').forest.transform('nunique').ge(2)].copy()
def fit(z,x,ctrl,counts=None):
 if counts is None:w=np.ones(len(z))
 else:w=np.array([counts.get(f,0) for f in z.forest],float)
 z=z.assign(w=w);z=z[z.w.gt(0)];z=keep(z)
 if len(z)<4 or z.forest.nunique()<2:return np.nan
 w=z.w.to_numpy(float)/z.groupby('bat_key').w.transform('sum').to_numpy()
 X=pd.get_dummies(z.bat_key,dtype=float).to_numpy()
 for c in ctrl:
  if c=='region':X=np.column_stack([X,pd.get_dummies(z.region,dtype=float).to_numpy()])
  else:X=np.column_stack([X,z[c].to_numpy(float)])
 q=np.sqrt(w);Y=z[[x,'upper_share']].to_numpy(float);r=Y-X@np.linalg.lstsq(X*q[:,None],Y*q[:,None],rcond=None)[0];den=np.sum(w*r[:,0]**2)
 return float(np.sum(w*r[:,0]*r[:,1])/den) if den>1e-10 else np.nan
for src in names:
 p=[]
 for r in [5,15]:
  t=a[a.panel.eq(src+f'_{r}km')][['forest','upper_share_potential','fruit_species','weighted_completeness']].rename(columns={'upper_share_potential':f'x{r}','fruit_species':f'n{r}','weighted_completeness':f'completeness{r}'})
  p.append(t)
 d=v.merge(p[0],on='forest',validate='many_to_one').merge(p[1],on='forest',validate='many_to_one')
 for nmin in [5,15,30,50]:
  z=keep(d[(d.n5>=nmin)&(d.n15>=nmin)].dropna(subset=['rh99','upper_pavd_share']))
  for f,t in z.groupby('forest'):
   site.append(dict(source=src,min_species=nmin,forest=f,bat_species=t.bat_key.nunique(),n5=t.n5.iloc[0],n15=t.n15.iloc[0],x5=t.x5.iloc[0],x15=t.x15.iloc[0]))
  for ctrl in [[],['rh99','upper_pavd_share'],['rh99','upper_pavd_share','region']]:
   for r in [5,15]:
    b=fit(z,f'x{r}',ctrl)
    loo=[fit(z[z.forest.ne(f)],f'x{r}',ctrl) for f in z.forest.unique()];loo=[x for x in loo if np.isfinite(x)]
    records.append(dict(source=src,min_species=nmin,radius_km=r,controls='+'.join(ctrl),rows=len(z),species=z.bat_key.nunique(),forests=z.forest.nunique(),beta=b,loo_min=min(loo) if loo else np.nan,loo_max=max(loo) if loo else np.nan))
   # Forest-pair cluster bootstrap on common support, only main comparison; dependent observations never independent.
   if nmin==5 and src=='presence_union' and ctrl==['rh99','upper_pavd_share']:
    forests=z.forest.unique()
    for i in range(500):
     counts=pd.Series(rng.choice(forests,len(forests),replace=True)).value_counts().to_dict()
     b5=fit(z,'x5',ctrl,counts);b15=fit(z,'x15',ctrl,counts)
     boot.append(dict(rep=i,beta5=b5,beta15=b15,difference=b15-b5))
pd.DataFrame(records).to_csv(O/'matched_scale_results.csv',index=False)
pd.DataFrame(site).to_csv(O/'matched_scale_forest_support.csv',index=False)
pd.DataFrame(boot).to_csv(O/'matched_scale_forest_bootstrap.csv',index=False)
q=a[a.panel.isin(['presence_union_15km','named_stem_counts','named_stems_DBH_height'])].pivot(index='forest',columns='panel',values='upper_share_potential').dropna(subset=['named_stem_counts']).reset_index()
q['named_minus_region']=q.named_stem_counts-q.presence_union_15km;q.to_csv(O/'named_vs_region_potential.csv',index=False)
print(pd.DataFrame(records).query("source=='presence_union'").to_string(index=False));print(pd.DataFrame(boot).quantile([.025,.5,.975]).to_string())
