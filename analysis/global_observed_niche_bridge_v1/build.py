import pandas as pd,numpy as np,itertools,re
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
FINE=Path('../global_fine_trophic_niche_v1') if Path('../global_fine_trophic_niche_v1').exists() else Path('../global_fine')
RES=Path('../global_resource_niche_v1') if Path('../global_resource_niche_v1').exists() else Path('../global_resource')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
D=pd.read_csv('inputs/layer_records.csv.gz',low_memory=False)
D=D[D.accepted_key.isin(m.index)&D.primary_representation.eq(1)].copy()
# Primary tier A, exclude overlapping 2012 Madre Selva panels (pooled cohort only).
d=D[D.tier.eq('A')&D.method.isin(['capture','acoustic'])&~D.source_id.eq('A:Madre_Selva_2012')].copy()
keys=['landscape_id','source_id','panel','station','period','method','accepted_key']
for k in keys:d[k]=d[k].fillna('')
audit=[]; rows=[]
for k,g in d.groupby(keys):
 # one unambiguous original name and one layer record per layer; no alias conflation
 valid=g['count'].notna().all() and g.effort.notna().all() and g.effort.gt(0).all() and g['count'].ge(0).all()
 reason='ok'
 if len(g)!=2 or set(g.layer_rank)!={0,1}:reason='incomplete_or_duplicate_layer'
 elif g.concept_key.nunique()!=1 or g.name_original.nunique()!=1:reason='ambiguous_taxonomy'
 elif not valid:reason='count_or_effort_unknown'
 elif g['count'].sum()<=0:reason='zero_total'
 if reason!='ok':
  audit.append(dict(zip(keys,k),reason=reason));continue
 g=g.sort_values('layer_rank');cnt=g['count'].to_numpy(float);ef=g.effort.to_numpy(float)
 rate=cnt/ef
 rows.append(dict(zip(keys,k),n=cnt.sum(),lower=cnt[0],upper=cnt[1],effort_lower=ef[0],effort_upper=ef[1],upper_share=rate[1]/rate.sum(),raw_share=cnt[1]/cnt.sum(),log_rate_ratio=np.log((cnt[1]+.5)/ef[1])-np.log((cnt[0]+.5)/ef[0]),effort_unequal=not np.isclose(ef[0],ef[1])))
v=pd.DataFrame(rows);v['bat']=v.accepted_key
v['unit']=v[['landscape_id','source_id','panel','station','period','method']].agg('|'.join,axis=1)
v.to_csv('outputs/vertical_profiles.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(audit).to_csv('outputs/vertical_exclusions.csv',index=False)
# resource family / order profiles: existing corrected #175 two-study condition.
p=pd.read_csv(FINE/'outputs/profiles.csv.gz')
p=p[p.dataset.eq('batbase')].copy()
p['food_panel']=p.domain+'_'+p.resolution
# for fruit focused use original positive Fricke family taxa (source gate #176); no GloBI zeros
r=pd.read_csv(RES/'inputs/fricke_net.long0.tsv',sep='\t',low_memory=False)
r=r[r['animal.order'].eq('Chiroptera')&r.value.gt(0)&r.fleshy.eq('f')].copy()
name_map=dict(zip(m.name.str.lower(),m.index))
N=Path('../../database/tables/species_names.csv.gz') if Path('../../database/tables/species_names.csv.gz').exists() else BASE/'inputs/species_names.csv.gz'
n=pd.read_csv(N).dropna(subset=['name_in_source','accepted_key']);n=n[n.accepted_key.isin(m.index)].assign(low=lambda x:x.name_in_source.str.lower().str.strip())
for nm,g in n.groupby('low'):
 if g.accepted_key.nunique()==1 and nm not in name_map:name_map[nm]=g.accepted_key.iloc[0]
r['accepted_key']=r['animal.accepted.species'].str.lower().str.strip().map(name_map)
r=r[r.accepted_key.notna()&r['plant.family'].str.fullmatch(r'[A-Z][a-z]+aceae',na=False)].drop_duplicates(['accepted_key','study.id','plant.family'])
z=r.groupby('accepted_key').agg(study=('study.id','nunique'),labels=('plant.family','nunique'));eligible=z[(z.study>=2)&(z.labels>=2)].index
q=pd.crosstab([r.accepted_key,r['study.id']],r['plant.family']);q=q.div(q.sum(axis=1),axis=0).groupby(level=0).mean();q=q.loc[q.index.intersection(eligible)].stack().rename('study_equal_weight_share').reset_index().rename(columns={'plant.family':'prey_label'});q=q[q.study_equal_weight_share.gt(0)];q['dataset']='fricke_positive';q['domain']='plant';q['resolution']='prey_family';q['food_panel']='plant_fricke_positive_family';p=pd.concat([p,q],ignore_index=True)
# fixed, unsupervised Hellinger composition axes; PCs on exact same-source complete profile panel. Record variance.
A=[];L=[]
for food,g in p.groupby('food_panel'):
 a=g.pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0)
 X=np.sqrt(a.to_numpy());X=X-X.mean(0);u,s,vt=np.linalg.svd(X,full_matrices=False)
 for i in range(min(5,len(s))):L.append(dict(food_panel=food,axis=i+1,explained=s[i]**2/(s*s).sum()))
 for k,score in zip(a.index,u[:,:3]*s[:3]):A.append(dict(food_panel=food,bat=k,food_PC1=score[0],food_PC2=score[1],food_PC3=score[2]))
pd.DataFrame(A).to_csv('outputs/food_axes.csv',index=False)
pd.DataFrame(L).to_csv('outputs/food_axes_variance.csv',index=False)
p.to_pickle('inputs/food_profiles.pkl')
resource=pd.read_csv(RES/'outputs/species_resource_profiles.csv.gz').query("gate=='primary' and metric in ['log_length_mm','log_fruit_width_mm','tree_or_palm']").copy()
palm=pd.read_csv(RES/'outputs/palm_conditioned_profiles.csv');palm['dataset']='aziz_palm';palm['domain']='plant';palm['gate']='primary'
# bit coverage join; old-world palm separate
resource=pd.concat([resource,palm],ignore_index=True,sort=False)
# method-specific coverage, separately report species no cross-forest detection
cov=[]
for threshold in [1,5,10]:
 for meth,g0 in v.groupby('method'):
  g=g0[g0.n>=threshold];ix=pd.Index(g.bat.unique());f=m.loc[ix]; 
  for k,mask in [('all',pd.Series(True,index=f.index)),('joint_climate_diet',f.complete_climate_diet),('digits',f.digit3_mm.notna()&f.digit5_mm.notna()),('peak',f.peak_frequency_khz.notna()),('digits_peak',f.digit3_mm.notna()&f.digit5_mm.notna()&f.peak_frequency_khz.notna())]:
   h=g[g.bat.isin(f[mask].index)];cov.append(dict(threshold=threshold,method=meth,panel=k,rows=len(h),forests=h.landscape_id.nunique(),species=h.bat.nunique(),multiple_forests=int((h.groupby('bat').landscape_id.nunique()>=2).sum()),joint=int(m.loc[h.bat.unique()].complete_climate_diet.sum())))
  for panel,j in p.groupby('food_panel'):
   h=g[g.bat.isin(j.accepted_key)]; ids=h.bat.unique(); f=m.loc[ids]
   cov.append(dict(threshold=threshold,method=meth,panel=panel,rows=len(h),forests=h.landscape_id.nunique(),species=h.bat.nunique(),multiple_forests=int((h.groupby('bat').landscape_id.nunique()>=2).sum()),joint=f.complete_climate_diet.sum(),digits=(f.digit3_mm.notna()&f.digit5_mm.notna()).sum(),peak=f.peak_frequency_khz.notna().sum(),all_traits=(f.digit3_mm.notna()&f.digit5_mm.notna()&f.peak_frequency_khz.notna()).sum()))
  for (ds,metric),j in resource.groupby(['dataset','metric']):
   h=g[g.bat.isin(j.bat)];ids=h.bat.unique();f=m.loc[ids]
   cov.append(dict(threshold=threshold,method=meth,panel=ds+':'+metric,rows=len(h),forests=h.landscape_id.nunique(),species=h.bat.nunique(),multiple_forests=int((h.groupby('bat').landscape_id.nunique()>=2).sum()),joint=f.complete_climate_diet.sum(),digits=(f.digit3_mm.notna()&f.digit5_mm.notna()).sum(),peak=f.peak_frequency_khz.notna().sum(),all_traits=(f.digit3_mm.notna()&f.digit5_mm.notna()&f.peak_frequency_khz.notna()).sum()))
c=pd.DataFrame(cov);c.to_csv('outputs/coverage.csv',index=False)
print(c[(c.threshold==5)&(c.species>0)].to_string(index=False))
print('strict vertical cohort',v.groupby('method').agg(rows=('bat','size'),bats=('bat','nunique'),forests=('landscape_id','nunique')).to_string())
# source-level provenance inventory includes supplementary records not used for primary fit.
raw=pd.read_csv('inputs/layer_records.csv.gz',low_memory=False)
s=raw.groupby(['tier','landscape_id','source_id','method','origin_table'],dropna=False).agg(rows=('record_id','size'),species=('accepted_key','nunique'),effort=('effort','count'),sites=('station','nunique'),npanels=('panel','nunique'),periods=('period','nunique'),ranks=('layer_rank','nunique'),height=('height_lo_m','count')).reset_index()
notes=pd.read_csv('inputs/sources.csv.gz')[['source_id','effort_status','note']].drop_duplicates('source_id')
s.merge(notes,on='source_id',how='left',validate='many_to_one').to_csv('outputs/source_inventory.csv',index=False)
