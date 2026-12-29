from pathlib import Path
import pandas as pd,numpy as np,itertools
from scipy.stats import spearmanr
def sib(a,b):return Path('../'+a) if Path('../'+a).exists() else Path('../'+b)
BASE=sib('global_functional_niche_atlas_v1','global_macro');VERT=sib('global_observed_niche_bridge_v1','global_vertical')
OUT=Path('outputs')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
for x,c in [('mass','mass_g'),('DIII','digit3_mm'),('DV','digit5_mm'),('peak','peak_frequency_khz'),('bandwidth','call_bandwidth_khz'),('duration','call_duration_ms'),('AR','aspect_ratio'),('WL','wing_loading_N_m2')]:
 m[x]=np.log(m[c].where(m[c].gt(0)))
clim=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
m.loc[~m.climate_primary,clim]=np.nan
m['guild']=np.select([m.diet_primary&m.diet_invertebrate_pct.ge(70),m.diet_primary&m.diet_fruit_pct.ge(70),m.diet_primary&m.diet_nectar_pct.ge(70)],['insect','fruit','nectar'],default='other')
fd=Path('../../database/tables/food_links.csv.gz') if Path('../../database/tables/food_links.csv.gz').exists() else BASE/'inputs/food_links.csv.gz'
fg=Path('../../database/tables/foraging.csv.gz') if Path('../../database/tables/foraging.csv.gz').exists() else BASE/'inputs/foraging.csv.gz'
f=pd.read_csv(fd,low_memory=False);v=pd.read_csv(VERT/'outputs/vertical_profiles.csv.gz').query('n>=5')
a=f[f.source.eq('doi:10.6084/m9.figshare.23587260')&f.food_kind.isin(['insect','arachnid'])&f.accepted_key.isin(m.index)&f['count'].isin([1,2])].copy()
a['order']=a.food.str.split('.').str[0]
a=a.groupby(['accepted_key','order'])['count'].max().reset_index()
a.to_csv(OUT/'afrobat_order_affinities.csv',index=False)
h=pd.read_csv(fg)
h=h[h.source.str.contains('AfroBaT',na=False)&h.attribute.str.startswith('foraging_habitat:')&h.accepted_key.isin(m.index)].copy()
h['code']=pd.to_numeric(h.value,errors='coerce')
h=h[h.code.isin([1,2])].copy()
h['habitat']=h.attribute.str.split(': ').str[1]
hab=h.groupby(['accepted_key','habitat']).code.max().unstack()
typ=hab.eq(2)
# one documented typical habitat among open/clutter/edge, do not recode all missing as zero.
exclusive=typ.sum(axis=1).eq(1)
open_vs_clutter=pd.Series(np.where(typ.Open&exclusive,1.,np.where(typ.Clutter&exclusive,0.,np.nan)),index=typ.index,name='open_vs_clutter')
m=m.join(open_vs_clutter)
# observed vertical data coverage (not coded habitat surrogate)
C=[];rows=[];direction=[];domain=[];Q=[]
def z(x):
 return (x-x.mean())/x.std(ddof=0).replace(0,np.nan)
def fit(X,Y):
 r=np.linalg.matrix_rank(X)
 E=Y-X@np.linalg.lstsq(X,Y,rcond=None)[0];return float(np.sum(E**2)),r
def model(u,Y,trait,climate=True,family=False):
 # same exact rows, rank and residual df gate; never extrapolate unit LPM share
 Z=z(u[trait]).to_numpy();M=z(u[['mass']]).to_numpy()
 if not np.isfinite(Z).all() or not np.isfinite(M).all():return None
 X0=np.column_stack([np.ones(len(u)),M,pd.get_dummies(u.family,drop_first=True,dtype=float).to_numpy() if family else np.empty((len(u),0))])
 C0=z(u[clim]).to_numpy() if climate else np.empty((len(u),0))
 if not np.isfinite(C0).all():return None
 X=np.column_stack([X0,C0,Z])
 e0,r0=fit(np.column_stack([X0,C0]),Y);e,r=fit(X,Y)
 if r!=X.shape[1] or len(u)-r<5 or e0<1e-10:return None
 B=np.linalg.lstsq(X,Y,rcond=None)[0]
 R={'rank':r,'condition':np.linalg.cond(X),'partial_R2':1-e/e0,'adjusted_partial_R2':1-(e/(len(u)-r))/(e0/(len(u)-r0))}
 for block,remove in {'DIII':['DIII'],'DV':['DV'],'peak':['peak'],'digits':['DIII','DV']}.items():
  ix=[i for i,c in enumerate(trait) if c not in remove];Xr=np.column_stack([X0,C0,Z[:,ix]])
  if len(ix)==len(trait):continue
  er,rr=fit(Xr,Y);R['partial_'+block]=1-e/er if er>1e-10 else np.nan
 return R,B[-len(trait):]
traits={'peak':['peak'],'digits':['DIII','DV'],'digits_peak':['DIII','DV','peak'],'wings':['AR','WL'],'acoustics':['peak','bandwidth','duration']}
for typname,b in [('all_positive',a),('typical_only',a[a['count'].eq(2)])]:
 P=pd.crosstab(b.accepted_key,b.order);P=P.loc[P.sum(axis=1)>=2];P=P.div(P.sum(axis=1),axis=0)
 for k,rr in P.iterrows():
  for o in rr.index[rr.gt(0)]:Q.append(dict(gate=typname,bat=k,order=o,incidence_share=rr[o]))
 for guild in ['all','insect']:
  ids=P.index if guild=='all' else P.index.intersection(m.index[m.guild.eq(guild)])
  u=m.loc[ids].copy()
  for t,ts in traits.items():
   for fam in [False,True]:
    w=u.dropna(subset=['mass']+clim+ts).copy()
    if fam:w=w[w.family.map(w.family.value_counts())>=2]
    meta=dict(gate=typname,guild=guild,trait=t,family=fam,species=len(w),families=w.family.nunique(),vertical_capture=w.index.isin(v[v.method.eq('capture')].bat).sum(),vertical_acoustic=w.index.isin(v[v.method.eq('acoustic')].bat).sum())
    # rich diet composition vs climate/trait blocks
    if len(w)<12:
     rows.append(dict(meta,status='insufficient_overlap'));continue
    Y=np.sqrt(P.loc[w.index].to_numpy());ans=model(w,Y,ts,climate=True,family=fam)
    if ans is None:rows.append(dict(meta,status='rank_or_df_failure'));continue
    R,B=ans;rows.append(dict(meta,status='exploratory',**R))
    for j,o in enumerate(P.columns):
     if P.loc[w.index,o].gt(0).sum()>=5 and P.loc[w.index,o].eq(0).sum()>=5:
      for i,tc in enumerate(ts):direction.append(dict(meta,order=o,trait_name=tc,coefficient=B[i,j]))
    # climate outcome: same species rows; do not condition on its own response.
    YC=z(w[clim]).to_numpy()
    # same cases, baseline mass+family only, climate/food compared with same trait adjustment
    for response,Y0 in [('climate',YC),('diet',Y)]:
     r0=model(w,Y0,ts,climate=False,family=fam)
     if r0:domain.append(dict(meta,domain=response,**r0[0]))
 for gt in ['all','insect']:
  idx=P.index if gt=='all' else P.index.intersection(m.index[m.guild.eq('insect')])
  g=m.loc[idx];C.append(dict(gate=typname,guild=gt,species=len(g),climate=g.climate_primary.sum(),digits=(g.DIII.notna()&g.DV.notna()).sum(),peak=g.peak.notna().sum(),open_clutter=g.open_vs_clutter.notna().sum(),capture=g.index.isin(v[v.method.eq('capture')].bat).sum(),acoustic=g.index.isin(v[v.method.eq('acoustic')].bat).sum()))
 # habitat model (exclusive typical habitat, no forced absent); food PCs fixed across exact diet profiles
 X=np.sqrt(P.to_numpy());X=X-X.mean(0);u0,s,vt=np.linalg.svd(X,full_matrices=False);scores=pd.DataFrame(u0[:,:3]*s[:3],index=P.index,columns=['foodPC1','foodPC2','foodPC3'])
 for guild in ['all','insect']:
  w=m.join(scores,how='inner');w=w[w.guild.eq(guild)] if guild!='all' else w
  for t,ts in traits.items():
   for fam in [False,True]:
    cols=['mass']+clim+ts+['open_vs_clutter']+list(scores.columns);g=w.dropna(subset=cols).copy()
    if fam:g=g[g.family.map(g.family.value_counts())>=2]
    meta=dict(gate=typname,guild=guild,trait=t,family=fam,species=len(g),open=int(g.open_vs_clutter.eq(1).sum()),clutter=int(g.open_vs_clutter.eq(0).sum()))
    if len(g)<12 or min(meta['open'],meta['clutter'])<4:
     domain.append(dict(meta,domain='coded_habitat_given_food',status='insufficient_overlap'));continue
    Y=g[['open_vs_clutter']].to_numpy();ans=model(g,Y,ts+list(scores.columns),climate=True,family=fam)
    if ans is None:domain.append(dict(meta,domain='coded_habitat_given_food',status='rank_or_df_failure'));continue
    # partial independence given food: refit compare trait block vs food block on exact same design
    M=np.column_stack([np.ones(len(g)),z(g[['mass']]),z(g[clim]),pd.get_dummies(g.family,drop_first=True,dtype=float) if fam else np.empty((len(g),0))])
    T=z(g[ts]).to_numpy();F=z(g[list(scores.columns)]).to_numpy();ef,_=fit(np.column_stack([M,T,F]),Y);et,_=fit(np.column_stack([M,T]),Y);ee,_=fit(np.column_stack([M,F]),Y);rr=dict(meta,domain='coded_habitat_given_food',status='exploratory',trait_given_food_R2=1-ef/ee if ee>0 else np.nan,food_given_trait_R2=1-ef/et if et>0 else np.nan)
    for tc,beta in zip(ts,ans[1][:len(ts),0]):rr['beta_'+tc]=beta
    domain.append(rr)
pd.DataFrame(C).to_csv(OUT/'afrobat_overlap.csv',index=False)
pd.DataFrame(Q).to_csv(OUT/'afrobat_order_profiles.csv',index=False)
pd.DataFrame(rows).to_csv(OUT/'afrobat_trait_food_models.csv',index=False)
pd.DataFrame(direction).to_csv(OUT/'afrobat_order_coefficients.csv',index=False)
pd.DataFrame(domain).to_csv(OUT/'afrobat_domains.csv',index=False)
# Flower/fruit tree architecture paired within species and same original source study
Pp=pd.read_csv(OUT/'plant_study_profiles.csv')
q=Pp.query("dataset=='neobat_original' and gate=='primary' and metric=='tree'").pivot(index=['bat','study'],columns='channel',values='mean').dropna().reset_index()
q['flower_minus_fruit']=q.flower-q.fruit;q.to_csv(OUT/'paired_plant_architecture.csv',index=False)
# guild specific resource panel fits: (i) species trait/resource, (ii) height overlap, no small fits below gate
pp=pd.read_csv(OUT/'plant_profiles.csv');ip=pd.read_csv(OUT/'insect_profiles.csv')
S=[]
for table,by in [(pp,['dataset','channel','metric','gate']),(ip,['version','dataset','scope','gate'])]:
 for keys,g in table.groupby(by):
  label='|'.join(map(str,keys));u=m.join(g.set_index('bat')[['mean','breadth','studies']],how='inner')
  for min_study in [1,2]:
   x=u[u.studies>=min_study]
   for tg,ts in traits.items():
    for fam in [False,True]:
     w=x.dropna(subset=['mass']+clim+ts).copy()
     if fam:w=w[w.family.map(w.family.value_counts())>=2]
     meta=dict(panel=label,min_study=min_study,trait=tg,family=fam,n=len(w),families=w.family.nunique(),capture=w.index.isin(v[v.method.eq('capture')].bat).sum(),acoustic=w.index.isin(v[v.method.eq('acoustic')].bat).sum())
     for y in ['mean','breadth']:
      if len(w)<12:S.append(dict(meta,response=y,status='insufficient_overlap'));continue
      z0=w[[y]].to_numpy()
      ans=model(w,z0,ts,climate=True,family=fam)
      if ans is None:S.append(dict(meta,response=y,status='rank_or_df_failure'));continue
      R,B=ans;rec=dict(meta,response=y,status='exploratory',**R)
      for t,beta in zip(ts,B[:,0]):rec['beta_'+t]=beta
      S.append(rec)
pd.DataFrame(S).to_csv(OUT/'resource_macro_models.csv',index=False)
# companion matrix retains no imputed data, separates all source profiles and observed height from coded habitat
pm=m[['name','family','realm','guild','climate_primary','bio1_mean','bio4_mean','bio12_mean','bio15_mean','digit3_mm','digit5_mm','peak_frequency_khz','open_vs_clutter']].copy()
for typname,b in [('all_positive',a),('typical_only',a[a['count'].eq(2)])]:
 P=pd.crosstab(b.accepted_key,b.order);P=P.loc[P.sum(axis=1)>=2];P=P.div(P.sum(axis=1),axis=0);P.columns=['afrobat_'+typname+'_'+x for x in P.columns]
 pm=pm.join(P)
for table,by in [(pp,['dataset','channel','metric','gate']),(ip,['version','dataset','scope','gate'])]:
 for k,g in table.groupby(by):
  if k[-1]!='primary':continue
  pr='|'.join(k);t=g.set_index('bat')[['mean','breadth','studies']].add_prefix(pr+'|')
  pm=pm.join(t)
for method,h in v.groupby('method'):
 n=h.groupby('bat').landscape_id.nunique().rename(method+'_forest_n');pm=pm.join(n)
pm.to_csv(OUT/'extended_resource_matrix.csv.gz',compression={'method':'gzip','mtime':0})
print('AFROBAT overlap\n',pd.DataFrame(C).to_string(index=False))
print('AFROBAT models\n',pd.DataFrame(rows).query("status=='exploratory'")[['gate','guild','trait','family','species','partial_R2','adjusted_partial_R2']].to_string(index=False))
print('HABITAT\n',pd.DataFrame(domain).query("domain=='coded_habitat_given_food' and status=='exploratory'").to_string(index=False))
print('PLANT PAIRS',len(q),q.bat.nunique(),q.study.nunique(),q.flower_minus_fruit.mean())
print('RESOURCE MODELS',pd.DataFrame(S).query("status=='exploratory' and min_study==1")[['panel','trait','family','n','response','partial_R2','adjusted_partial_R2']].to_string(index=False))
