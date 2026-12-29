from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import solve_triangular
src=Path('same_cohort.py').read_text();exec(src.split("for typname,b in [('all_positive',a)")[0])
w=m[m.guild.eq('insect')].dropna(subset=['mass']+clim+['peak','open_vs_clutter'])
w=w.loc[w.index.intersection(ids)]
mem=pd.read_csv(OUT/'afrobat_same_cohort_membership.csv')
selected=mem.query("trait=='peak' and gate=='all_positive'").bat
Q=[];A=[]
for label,g in [('broad_habitat',w),('food_complete',w.loc[w.index.intersection(selected)])]:
 for fam,x in g.groupby('family'):
  for h,x2 in x.groupby('open_vs_clutter'):
   Q.append(dict(panel=label,family=fam,habitat=h,n=len(x2),median_peak_khz=float(np.exp(x2.peak).median())))
 for mode in ['OLS','family_FE','PGLS0.5','PGLS0.9']:
  a=gls(g,g[['open_vs_clutter']].to_numpy(),['mass']+clim,['peak'],mode,{'peak':['peak']})
  meta=dict(panel=label,mode=mode,n=len(g),families=g.family.nunique(),open=int(g.open_vs_clutter.eq(1).sum()),clutter=int(g.open_vs_clutter.eq(0).sum()),mixed_families=int((g.groupby('family').open_vs_clutter.nunique()==2).sum()))
  A.append(dict(meta,status='exploratory',**a) if a else dict(meta,status='rank_or_zero_variance_failure'))
pd.DataFrame(Q).to_csv(OUT/'afrobat_habitat_family_support.csv',index=False)
pd.DataFrame(A).to_csv(OUT/'afrobat_broad_habitat_models.csv',index=False)
print(pd.DataFrame(A).to_string(index=False))
# Do not interpret site observations in a taxon panel as African unless actually in Africa.
q=v[v.bat.isin(selected)][['method','landscape_id','bat']].drop_duplicates();q.to_csv(OUT/'afrobat_complete_vertical_overlap.csv',index=False)
print(q.groupby(['method','landscape_id']).bat.nunique().to_string())
