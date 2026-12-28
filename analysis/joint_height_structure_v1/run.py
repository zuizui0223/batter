"""Lägern public-source extension. Species and acoustic guilds are separate.
Run with the pinned upstream CSV as argv[1]; no inferred zeros or digit values.
"""
import hashlib, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
R=Path(__file__).resolve().parents[2]
O=Path(__file__).resolve().parent
D=R/'database/extensions/joint_height_structure_v1'
source=Path(sys.argv[1])
sha=hashlib.sha256(source.read_bytes()).hexdigest()
x=pd.read_csv(source)
b=x[x.group.isin(['Ppipi','MRE','SRE','LRE'])].copy()
assert len(b)==2112 and b.plot_id.nunique()==33
assert not b.duplicated(['group','plot_id','year','bin_date','layer']).any()
assert b[['n_active','total_bins','PAI_leafoff','plant_cover','prey_n']].notna().all().all()
assert (b.n_active.ge(0)&b.total_bins.gt(0)).all()
b['exceeds_effort']=b.n_active.gt(b.total_bins)
b[b.exceeds_effort][['group','plot_id','year','bin_date','layer','n_active','total_bins']].to_csv(O/'high_activity_rows.csv',index=False)
assert b.groupby(['group','plot_id','year','bin_date']).layer.nunique().eq(2).all()
assert b.groupby(['group','plot_id','year','bin_date']).total_bins.nunique().eq(1).all()
assert b.groupby(['group','plot_id','year','layer']).size().eq(4).all()
keys=['plot_id','year','layer']
vars=['PAI_leafoff','plant_cover','CH_m','CH_sd','forest_type']
assert b.groupby(keys)[vars].nunique().eq(1).all().all()
s=b.groupby(keys,as_index=False)[vars].first()
s.insert(0,'landscape_id','Laegern')
s['source_doi']='10.1016/j.baae.2026.151882'
s.to_csv(D/'structure_plot_year_layer.csv',index=False)
assert b.groupby(['group']+keys).prey_n.nunique().eq(1).all()
z=b.groupby(['group']+keys,as_index=False).agg(activity_index_sum=('n_active','sum'),effort_bins=('total_bins','sum'),observed_dates=('bin_date','nunique'),multi_individual_index_nights=('exceeds_effort','sum'),group_specific_prey_n=('prey_n','first'))
z.insert(0,'landscape_id','Laegern');z['source_doi']='10.1016/j.baae.2026.151882';z['source_group']=z.group
z['method']='acoustic';z['metric']='published_n_active_per_total_bins';z['accepted_key']=np.where(z.group.eq('Ppipi'),'pipistrellus_pipistrellus','')
z['taxon_resolution']=np.where(z.group.eq('Ppipi'),'species','acoustic_guild')
z['height_m']=np.where(z.layer.eq('understorey'),1.,np.nan)
z['height_note']=np.where(z.layer.eq('canopy'),'canopy centre; study mean 19.6 m, SD 7.6 m; individual heights unavailable','1 m')
assert len(z)==528 and len(s)==132
z[z.taxon_resolution.eq('species')].drop(columns='group').to_csv(D/'species_plot_year_layer.csv',index=False)
z[z.taxon_resolution.eq('acoustic_guild')].drop(columns='group').to_csv(D/'guild_plot_year_layer.csv',index=False)
# Equal effort within observed pairs. Aggregate years before plot-level contrasts.
p=z.groupby(['group','plot_id','layer'],as_index=False).agg(activity_index_sum=('activity_index_sum','sum'),effort_bins=('effort_bins','sum'))
p['rate']=p.activity_index_sum/p.effort_bins
a=p.pivot(index=['group','plot_id'],columns='layer',values='rate').reset_index()
a['canopy_minus_understorey']=a.canopy-a.understorey
a['canopy_share']=a.canopy/(a.canopy+a.understorey).replace(0,np.nan)
v=s.groupby(['plot_id','layer'])[['PAI_leafoff','plant_cover']].mean().unstack()
v.columns=['_'.join(c) for c in v.columns]
a=a.join(v,on='plot_id')
a.to_csv(O/'plot_contrasts.csv',index=False)
rng=np.random.default_rng(20261228);out=[]
for scope,data in [('all_source',a),('exclude_high_activity_plot',a[~a.plot_id.isin(b.loc[b.exceeds_effort,'plot_id'])])]:
 for k,g in data.groupby('group'):
    y=g.canopy_minus_understorey.to_numpy(); boot=y[rng.integers(len(y),size=(9999,len(y)))].mean(axis=1)
    row=dict(scope=scope,group=k,plots=len(g),species_level=k=='Ppipi',mean_rate_difference=y.mean(),lo=np.quantile(boot,.025),hi=np.quantile(boot,.975),median_share=g.canopy_share.median())
    for layer in ['canopy','understorey']:
        for var in ['PAI_leafoff','plant_cover']:
            c=var+'_'+layer
            row['rho_'+c]=spearmanr(g[layer],g[c]).statistic
    out.append(row)
pd.DataFrame(out).to_csv(O/'descriptive.csv',index=False)
# Same-forest multi-species trait contrast cannot be estimated with one identified species.
old=pd.read_csv(R/'analysis/paired_vertical_horizontal_niche_v1/paired_endpoints.csv')
F=['d3rel','d5rel','fa_direct','mass','peak','band']
eligible=old[old.n.ge(10)&old.ng.ge(5)&(old.active.isna()|old.active.ge(3))].dropna(subset=F+['vertical','horizontal','guild']).copy()
eligible['block']=eligible.forest+'|'+eligible.guild
eligible=eligible[eligible.groupby('block').key.transform('nunique').ge(2)]
audit=pd.DataFrame([dict(cohort='previous_direct_opening',forests=eligible.forest.nunique(),species=eligible.key.nunique(),rows=len(eligible),fit=False,reason='fewer than three forests'),dict(cohort='Laegern_new_density_proxy',forests=1,species=1,rows=132,fit=False,reason='one identified species; no within-forest trait contrast; PAI/cover not measured flight-space openness')])
audit.to_csv(O/'coverage.csv',index=False)
(O/'source_sha256.txt').write_text(sha+'  mammal_actv_sel.csv\n')
print(audit.to_string(index=False));print(pd.DataFrame(out).to_string(index=False))
