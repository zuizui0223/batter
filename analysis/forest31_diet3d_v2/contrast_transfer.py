"""Exploratory contrast-only held-forest assessment after absolute calibration.
Predict deviations from each forest's sample mean, not its unknown absolute mean.
Within-forest uniform resource is constant and hence cannot explain contrasts.
All observed rows, forest-equal weighting, fixed ridge alpha=4.
"""
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent;O=P/'outputs';M=pd.read_csv(O/'matched_capture_rows.csv.gz')
pred=[];summary=[]
for (scope,panel),q in M.groupby(['scope','panel']):
 q=q[q.groupby('forest').forest.transform('size').gt(1)].copy()
 if q.forest.nunique()<5:continue
 base=['climate_score','ln_mass']+(['rel_d3','rel_d5','ln_peak'] if scope=='dual9' else [])
 fs=base+['external_diet','external_diet_common_width']
 for c in fs+['upper_share']:q[c+'_centered']=q[c]-q.groupby('forest')[c].transform('mean')
 for f in q.forest.unique():
  tr=q[q.forest.ne(f)];te=q[q.forest.eq(f)];w=1/tr.groupby('forest').forest.transform('size').to_numpy(float);w=w/w.mean();y=tr.upper_share_centered.to_numpy()
  arms={'zero':[],'climate':['climate_score'],'traits_climate':base,'diet_only':['external_diet'],'traits_climate_diet':base+['external_diet'],'traits_climate_common_width':base+['external_diet_common_width']}
  for model,features in arms.items():
   if len(features):
    x=tr[[c+'_centered' for c in features]].to_numpy();z=te[[c+'_centered' for c in features]].to_numpy();sd=np.maximum(np.sqrt(np.average(x**2,axis=0,weights=w)),1e-7);x=x/sd;z=z/sd
    b=np.linalg.solve(x.T@(w[:,None]*x)+4*np.eye(len(features)),x.T@(w*y));p=z@b
   else:p=np.zeros(len(te))
   for (_,r),pp in zip(te.iterrows(),p):pred.append(dict(scope=scope,panel=panel,forest=f,bat_key=r.bat_key,model=model,obs_centered=r.upper_share_centered,pred_centered=pp))
A=pd.DataFrame(pred);A['sq']=(A.obs_centered-A.pred_centered)**2
Z=A.groupby(['scope','panel','model','forest']).sq.mean().reset_index()
scores=Z.groupby(['scope','panel','model']).agg(forest_equal_mse=('sq','mean'),forests=('forest','nunique')).reset_index()
A.to_csv(O/'contrast_only_held_forest_rows.csv.gz',index=False,compression={'method':'gzip','mtime':0});scores.to_csv(O/'contrast_only_held_forest_scores.csv',index=False)
print(scores.query("scope=='stature19'").to_string(index=False))
# Refit on identical capture membership across 15km and comparator to avoid comparing cohort changes.
common=[]
for scope,t in M.groupby('scope'):
 a=t[t.panel.eq('presence_union_15km')]
 for alt in ['presence_union_5km','named_counts']:
  b=t[t.panel.eq(alt)];key=a[['forest','bat_key']].merge(b[['forest','bat_key']],on=['forest','bat_key'],validate='one_to_one')
  for panel,z in [('presence_union_15km',a),(alt,b)]:
   q=z.merge(key,on=['forest','bat_key'],validate='one_to_one');q=q[q.groupby('forest').forest.transform('size').gt(1)].copy()
   if q.forest.nunique()<5:continue
   base=['climate_score','ln_mass']+(['rel_d3','rel_d5','ln_peak'] if scope=='dual9' else [])
   for c in base+['external_diet','upper_share']:q[c+'_c']=q[c]-q.groupby('forest')[c].transform('mean')
   for f in q.forest.unique():
    tr=q[q.forest.ne(f)];te=q[q.forest.eq(f)];w=1/tr.groupby('forest').forest.transform('size').to_numpy(float);w/=w.mean();y=tr.upper_share_c.to_numpy()
    for model,feat in [('traits_climate',base),('traits_climate_diet',base+['external_diet'])]:
     x=tr[[c+'_c' for c in feat]].to_numpy();z1=te[[c+'_c' for c in feat]].to_numpy();sd=np.maximum(np.sqrt(np.average(x**2,axis=0,weights=w)),1e-7);x/=sd;z1/=sd
     b=np.linalg.solve(x.T@(w[:,None]*x)+4*np.eye(len(feat)),x.T@(w*y));err=np.mean((te.upper_share_c-z1@b)**2)
     common.append(dict(scope=scope,comparison=alt,panel=panel,forest=f,model=model,n_rows=len(te),mse=err))
CD=pd.DataFrame(common);CD.to_csv(O/'contrast_common_scale_forest_scores.csv',index=False)
g=CD.groupby(['scope','comparison','panel','model']).agg(forest_equal_mse=('mse','mean'),forests=('forest','nunique'),rows=('n_rows','sum')).reset_index();g.to_csv(O/'contrast_common_scale_summary.csv',index=False)
print(g.query("scope=='stature19'").to_string(index=False))
