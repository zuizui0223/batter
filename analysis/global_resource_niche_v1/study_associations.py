# Post-audit descriptive study-context sensitivity; not inferential.
import pandas as pd,numpy as np
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
p=pd.read_pickle('inputs/study_profiles.pkl')
def z(x):
 x=np.asarray(x,float);s=x.std(axis=0);return (x-x.mean(axis=0))/np.where(s>0,s,1)
def fit(X,Y,W):
 X=X*np.sqrt(W)[:,None];Y=Y*np.sqrt(W);B=np.linalg.lstsq(X,Y,rcond=None)[0];return ((Y-X@B)**2).sum(),np.linalg.matrix_rank(X),B
cl=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
sets={'mass':['mass_g'],'digits':['digit3_mm','digit5_mm'],'peak':['peak_frequency_khz'],'wing':['aspect_ratio','wing_loading_N_m2']}
out=[]
for (ds,dom,met),g in p[p.gate.eq('primary')].groupby(['dataset','domain','metric']):
 a=g.join(m,on='bat',how='inner'); a=a[a.diet_primary&((a.diet_invertebrate_pct>=70) if dom=='arthropod' else (a.diet_fruit_pct>=70))]
 for name,t in sets.items():
  for clim in [False,True]:
   cols=list(dict.fromkeys(['mass_g']+t+(cl if clim else [])))
   b=a.dropna(subset=cols).copy()
   b=b[(b[['mass_g']+t]>0).all(axis=1)]
   if clim:b=b[b.climate_primary]
   # remove studies with only one bat and taxa represent only within-study contexts
   b=b[b.study.map(b.study.value_counts())>=2]; n=b.bat.nunique(); w=b.study.nunique()
   # >=15 independently represented bat species, >=5 studies; this is sensitivity, not primary model
   pre=dict(dataset=ds,domain=dom,metric=met,traits=name,climate=clim,species=n,studies=w,rows=len(b))
   if n<15 or w<5 or b['mean'].std()==0:
    out.append(dict(pre,status='insufficient'));continue
   W=(1/b.bat.map(b.bat.value_counts())).to_numpy()
   Y=z(b['mean']); X=np.column_stack([np.ones(len(b)),pd.get_dummies(b.study,drop_first=True,dtype=float),pd.get_dummies(b.family,drop_first=True,dtype=float)])
   if clim:X=np.column_stack([X,z(b[cl])])
   if name!='mass':X=np.column_stack([X,z(np.log(b[['mass_g']]))])
   T=z(np.log(b[t]));e0,r0,_=fit(X,Y,W);e,r,B=fit(np.column_stack([X,T]),Y,W)
   if len(b)-r<5 or e0<1e-12:out.append(dict(pre,status='insufficient_df'));continue
   out.append(dict(pre,status='ok',partial_R2=1-e/e0,beta1=B[-len(t)],beta2=B[-1] if len(t)==2 else np.nan))
pd.DataFrame(out).to_csv('outputs/study_associations.csv',index=False)
print(pd.DataFrame(out).query("status=='ok' and metric in ['log_length_mm','log_fruit_width_mm','tree_or_palm']").to_string(index=False))
