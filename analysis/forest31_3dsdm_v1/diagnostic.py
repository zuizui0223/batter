"""Post-fit diagnostic: observed external diets as an oracle, matched across arms."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import ndtr
P=Path(__file__).parent;I=P/'inputs';O=P/'outputs'
def read(n):return pd.read_csv(O/n)
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
E=read('held_genus_affinity_estimates.csv')
M=read('matched_bat_membership.csv.gz')
R=pd.read_csv(I/'fruit_resource_candidates.csv.gz')
rows=[]
for r in M.itertuples(index=False):
 q=E[(E['mode']==r.mode)&(E.cohort==r.cohort)&(E.bat_key==r.bat_key)&(E.model=='generic')]
 if len(q)!=1:continue
 q=q.iloc[0]
 if not np.isfinite(q.stature_obs) or (r.mode=='dual' and not np.isfinite(q.width_obs)):continue
 z=R[(R.forest==r.forest)&(R.resource_panel==r.panel)].dropna(subset=['log_stature']+(['log_width'] if r.mode=='dual' else []))
 h=.8*z.h.to_numpy(float);sg=z.sigma.to_numpy(float);w=z.weight.to_numpy(float)
 lp=-.5*((z.log_stature.to_numpy()-q.stature_obs)/q.stature_sigma)**2
 if r.mode=='dual':lp-=.5*((z.log_width.to_numpy()-q.width_obs)/q.width_sigma)**2
 w=w*np.exp(lp)
 if w.sum()<=1e-12:continue
 upper=w@(1-ndtr((np.log(r.rh99/2)-np.log(h))/sg))/w.sum()
 rows.append(dict(**r._asdict(),oracle_external_diet=upper))
D=pd.DataFrame(rows);save(D,'oracle_external_diet_membership.csv.gz')
def contrast(z,x,y,group):
 zz=z[z.groupby(group)[x].transform('size')>=2].copy()
 if len(zz)<4:return np.nan,0,0
 x0=zz[x]-zz.groupby(group)[x].transform('mean');y0=zz[y]-zz.groupby(group)[y].transform('mean');w=1/zz.groupby(group)[x].transform('size');den=np.sum(w*x0*x0)
 return (float(np.sum(w*x0*y0)/den) if den>1e-10 else np.nan,len(zz),zz[group].nunique())
out=[]
for (mode,panel,cohort),z in D.groupby(['mode','panel','cohort']):
 for m in ['uniform_space','uniform_resource','generic','mass','joint','oracle_external_diet']:
  if not z[m].notna().all():continue
  for group in ['forest','bat_key']:
   beta,n,ng=contrast(z,m,'upper_share',group)
   loo=[contrast(z[z.forest.ne(f)],m,'upper_share',group)[0] for f in z.forest.unique()];loo=[x for x in loo if np.isfinite(x)]
   out.append(dict(mode=mode,panel=panel,cohort=cohort,model=m,contrast=group,n=len(z),forests=z.forest.nunique(),species=z.bat_key.nunique(),contrast_n=n,contrast_groups=ng,beta=beta,loo_min=min(loo,default=np.nan),loo_max=max(loo,default=np.nan),mse=np.mean((z[m]-z.upper_share)**2)))
S=pd.DataFrame(out);save(S,'oracle_external_diet_scores.csv')
# Matched resource source sensitivity, NOT comparisons on differing cohorts.
rows=[]
for (mode,cohort),z in M.groupby(['mode','cohort']):
 for comparator in ['named_counts','presence_union_5km']:
  a=z[z.panel.eq('presence_union_15km')].drop(columns='panel');b=z[z.panel.eq(comparator)].drop(columns='panel')
  q=a.merge(b,on=['forest','bat_key'],suffixes=('_15km','_alt'),validate='one_to_one')
  for m in ['uniform_resource','generic','mass','joint']:
   qq=q.dropna(subset=[m+'_15km',m+'_alt'])
   if len(qq)==0:continue
   for panel,suffix in [('presence_union_15km','_15km'),(comparator,'_alt')]:
    for group in ['forest','bat_key']:
     beta,n,ng=contrast(qq,m+suffix,'upper_share_15km',group)
     rows.append(dict(mode=mode,cohort=cohort,comparison=comparator,panel=panel,model=m,contrast=group,n=len(qq),forests=qq.forest.nunique(),species=qq.bat_key.nunique(),contrast_n=n,contrast_groups=ng,beta=beta,mse=np.mean((qq[m+suffix]-qq.upper_share_15km)**2)))
save(pd.DataFrame(rows),'matched_resource_scale_sensitivity.csv')
# exact sampled net intervals, same observation rows
N=read('fruit_native_intervals.csv.gz')
N=N.merge(M[['mode','panel','cohort','forest','bat_key','upper_share']],on=['mode','panel','cohort','forest','bat_key'],validate='many_to_one')
rows=[]
for keys,z in N.groupby(['mode','panel','cohort','model']):
 for group in ['forest','bat_key']:
  be,n,ng=contrast(z,'native_predicted_upper','upper_share',group)
  rows.append(dict(**dict(zip(['mode','panel','cohort','model'],keys)),contrast=group,n=len(z),forests=z.forest.nunique(),species=z.bat_key.nunique(),contrast_n=n,contrast_groups=ng,beta=be,mse=np.mean((z.native_predicted_upper-z.upper_share)**2)))
save(pd.DataFrame(rows),'native_interval_scores.csv')
print(S.query("panel=='presence_union_15km' and cohort=='joint' and model in ['uniform_resource','joint','oracle_external_diet']").to_string(index=False))
# Post-fit oracle controls: exact common rows across resource supports, genus deletion, climate-similar dyads.
cross=[];influence=[];pairs=[]
for (mode,cohort),z in D.groupby(['mode','cohort']):
 for alt in ['named_counts','presence_union_5km']:
  a=z[z.panel.eq('presence_union_15km')];b=z[z.panel.eq(alt)]
  q=a.merge(b,on=['forest','bat_key'],suffixes=('_primary','_alt'),validate='one_to_one')
  for mod in ['uniform_resource','joint','oracle_external_diet']:
   if not q[mod+'_primary'].notna().all():continue
   for suffix,panel in [('_primary','presence_union_15km'),('_alt',alt)]:
    for group in ['forest','bat_key']:
     beta,n,ng=contrast(q,mod+suffix,'upper_share_primary',group)
     cross.append(dict(mode=mode,cohort=cohort,comparison=alt,panel=panel,model=mod,contrast=group,n=len(q),forests=q.forest.nunique(),species=q.bat_key.nunique(),contrast_n=n,groups=ng,beta=beta))
 for panel,q in z.groupby('panel'):
  for g in q.genus.unique():
   t=q[q.genus.ne(g)]
   for mod in ['joint','oracle_external_diet']:
    if not t[mod].notna().all():continue
    beta,n,ng=contrast(t,mod,'upper_share','forest')
    influence.append(dict(mode=mode,cohort=cohort,panel=panel,excluded_genus=g,model=mod,beta=beta,contrast_n=n,forests=ng))
  for f,a in q.groupby('forest'):
   for j in range(len(a)):
    for k in range(j+1,len(a)):
     x,y=a.iloc[j],a.iloc[k]
     if abs(x.climate_score-y.climate_score)>.1:continue
     pairs.append(dict(mode=mode,cohort=cohort,panel=panel,forest=f,bat_a=x.bat_key,bat_b=y.bat_key,climate_gap=abs(x.climate_score-y.climate_score),observed_gap=y.upper_share-x.upper_share,joint_gap=y['joint']-x['joint'],oracle_gap=y.oracle_external_diet-x.oracle_external_diet))
save(pd.DataFrame(cross),'oracle_matched_scale.csv');save(pd.DataFrame(influence),'oracle_genus_influence.csv');save(pd.DataFrame(pairs),'oracle_similar_climate_pairs.csv.gz')
