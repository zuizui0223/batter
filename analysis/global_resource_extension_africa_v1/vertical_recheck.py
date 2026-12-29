from pathlib import Path
import pandas as pd,numpy as np
def sib(a,b):return Path('../'+a) if Path('../'+a).exists() else Path('../'+b)
BASE=sib('global_functional_niche_atlas_v1','global_macro');VERT=sib('global_observed_niche_bridge_v1','global_vertical')
OUT=Path('outputs')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').rename(columns={'accepted_key':'bat'})
for x,c in [('mass','mass_g'),('DIII','digit3_mm'),('DV','digit5_mm'),('peak','peak_frequency_khz')]:m[x]=np.log(m[c].where(m[c]>0))
clim=['bio1_mean','bio4_mean','bio12_mean','bio15_mean'];m.loc[~m.climate_primary,clim]=np.nan
m['guild']=np.select([m.diet_primary&m.diet_invertebrate_pct.ge(70),m.diet_primary&m.diet_fruit_pct.ge(70),m.diet_primary&m.diet_nectar_pct.ge(70)],['insect','fruit','nectar'],default='other')
# Exact original #177 panel-centered estimator, not separate method.
src=(VERT/'analyze.py').read_text();exec(src[src.index('def standardize'):src.index('R=[]; M=[]; D=[]; dyads=[]')])
v=pd.read_csv(VERT/'outputs/vertical_profiles.csv.gz').merge(m,on='bat',validate='many_to_one')
Pp=pd.read_csv(OUT/'plant_profiles.csv');Ip=pd.read_csv(OUT/'insect_profiles.csv')
R=[]
for a,grp in [(Pp,['dataset','channel','metric','gate']),(Ip,['version','dataset','scope','gate'])]:
 for key,food in a.groupby(grp):
  if key[-1]!='primary':continue
  f=food[['bat','mean']].rename(columns={'mean':'resource'})
  for threshold in [5,10]:
   for method in ['capture','acoustic']:
    h=v[v.n.ge(threshold)&v.method.eq(method)].merge(f,on='bat',validate='many_to_one')
    for guild in ['insect','fruit','nectar','other']:
     q=h[h.guild.eq(guild)]
     meta=dict(panel='|'.join(key),threshold=threshold,method=method,guild=guild)
     for t,extras in [('resource_only',['resource']),('digits',['DIII','DV','resource']),('peak',['peak','resource']),('all_traits',['DIII','DV','peak','resource'])]:
      R.append(fit_record(q,['mass']+clim,extras,dict(meta,tier=t),robust=True))
out=pd.DataFrame(R);out.to_csv(OUT/'vertical_resource_recheck.csv',index=False)
print(out.query("status=='exploratory' and threshold==5").reindex(columns=['panel','guild','method','tier','species','forests','beta_resource','beta_DIII','beta_DV','beta_peak','partial_R2_food']).to_string(index=False))
