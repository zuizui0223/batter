"""Forest31 common-support ecological bridge. Source cohorts are not pooled as independent samples."""
import argparse, sqlite3, json, hashlib
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--db',type=Path,required=True);p.add_argument('--inputs',type=Path,default=P/'inputs');p.add_argument('--out',type=Path,default=P/'outputs');p.add_argument('--bootstrap',type=int,default=600);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
c=sqlite3.connect(a.db)
def read(t):return pd.read_sql_query('select * from "'+t+'"',c)
def save(d,n):d.to_csv(a.out/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def norm(s):return str(s).strip().lower().replace(' ','_') if pd.notna(s) else None
master=read('species_master');keys=set(master.bat_key)
sites=read('src_canonical_sites');layer=read('src_canonical_layer_records');v=read('vertical_binary');diet=read('src_canonical_food_links');links=read('src_fruit_links_178');prey=read('src_prey_profiles_174');atlas=read('src_atlas173_species')
forests=sorted(layer[layer.tier=='A'].landscape_id.dropna().unique());assert len(forests)==31
frame=sites[sites.site_id.isin(forests)][['site_id','country','region','lat','lon','coordinate_note']].rename(columns={'site_id':'forest'})
assert len(frame)==31
# Forest scope fixed. The original matched rows and any excluded/auxiliary rows remain distinguishable.
v=v[v.landscape_id.isin(forests)&v.n.ge(5)].copy().rename(columns={'landscape_id':'forest'})
assert v.forest.nunique()==30 and set(forests)-set(v.forest)=={'Tolima'}
# Existing global sound measurement is canonical; new source-specific measurements only fill missing.
ac=pd.read_csv(a.inputs/'acoustic_source_profiles.csv');ac['bat_key']=ac.original_name.map(norm);ac['exact_mdd']=ac.bat_key.isin(keys)
ac['admission']=np.where(ac.source_n.notna()&ac.exact_mdd,'published_numeric_measurement','regional_report_or_unresolved')
# Prioritized direct source protocol: measured numeric, prefer BDFFP peer-reviewed over alternative source for same missing species.
ac['priority']=ac.source.map({'doi:10.1007/s13364-020-00503-0':0,'doi:10.1371/journal.pone.0238261.s002':1,'doi:10.5061/dryad.95x69p8g9':2}).fillna(3)
ac=ac.sort_values(['priority','source','bat_key']);save(ac,'acoustic_source_profiles_keyed.csv')
direct=ac[(ac.admission=='published_numeric_measurement')&ac.peak_khz.gt(0)].drop_duplicates('bat_key')
reg=ac[(ac.admission=='regional_report_or_unresolved')&ac.exact_mdd&ac.peak_khz.gt(0)].drop_duplicates('bat_key')
master=master.merge(direct[['bat_key','peak_khz','source','duration_ms','bandwidth_khz']].rename(columns={'peak_khz':'new_peak','source':'new_peak_source','duration_ms':'new_duration','bandwidth_khz':'new_bandwidth'}),on='bat_key',how='left',validate='one_to_one')
master=master.merge(reg[['bat_key','peak_khz']].rename(columns={'peak_khz':'regional_peak'}),on='bat_key',how='left',validate='one_to_one')
master['peak_updated']=master.peak_frequency_khz.fillna(master.new_peak)
master['peak_contextual']=master.peak_updated.fillna(master.regional_peak)
master['peak_filled']=master.peak_frequency_khz.isna()&master.new_peak.notna()
master['peak_evidence']=np.where(master.peak_frequency_khz.notna(),'canonical',np.where(master.new_peak.notna(),master.new_peak_source,'unavailable'))
master=master.merge(atlas[['bat_key','call_duration_ms','call_bandwidth_khz','forearm_mm','wing_loading_N_m2','aspect_ratio']],on='bat_key',how='left',validate='one_to_one')
# Separate source-specific trait fills for duration and bandwidth. Do not bundle source estimates as a single acoustic record.
for col,new in [('call_duration_ms','new_duration'),('call_bandwidth_khz','new_bandwidth')]:master[col+'_updated']=master[col].fillna(master[new])
# Global functional food axes: equal study/locality within source, no abundance claim from links.
# Plant maximum growth stature is *not* fruit height. Exclude local study label/prior forest source.
links=links[links.bat_key.notna()&links.plant_height_m.gt(0)].copy()
links['plant_key']=links.plant.map(norm)
# Exclude known local named/source records; remaining other-site records need not be fully independent at forest scale.
localtokens=['itaya','salto morato','salto_morato','moraes weber','rios-blanco','tavares 2007','nouragues','paracou','bdffp']
s=links[['study','locality']].fillna('').agg(' '.join,axis=1).str.lower()
links=links[~s.apply(lambda x:any(k in x for k in localtokens))]
links['log_height']=np.log(links.plant_height_m);links['log_width']=np.log(links.fruit_width_mm.where(links.fruit_width_mm.gt(0)))
# one taxon per species-study context; source duplicate links not independent
unit=links.groupby(['bat_key','source','unit','plant_key'],dropna=False)[['log_height','log_width']].mean().reset_index()
u=unit.groupby(['bat_key','source','unit']).agg(plant_height=('log_height','mean'),plant_width=('log_width','mean'),height_taxa=('log_height','count'),width_taxa=('log_width','count')).reset_index()
u.loc[u.height_taxa.lt(2),'plant_height']=np.nan;u.loc[u.width_taxa.lt(2),'plant_width']=np.nan
# Collapse equally over studies within datasets, then equally over dataset estimates (not number of records).
f=u.groupby(['bat_key','source'])[['plant_height','plant_width']].mean().reset_index()
globalfruit=f.groupby('bat_key')[['plant_height','plant_width']].mean().reset_index()
globalfruit['plant_units']=u.groupby('bat_key').plant_height.count().reindex(globalfruit.bat_key).to_numpy()
# Same published prey size index in BatPest alone, require >=3 matched prey and >=50% coverage. Source links are detections, not intake.
z=prey[(prey.source=='BatPest')&(prey.endpoint=='size')&prey.value.notna()&prey.coverage.ge(.5)&prey.matched.ge(3)]
insect=z.groupby(['bat_key','unit']).value.mean().groupby('bat_key').mean().rename('prey_size_index').reset_index()
master=master.merge(globalfruit,on='bat_key',how='left',validate='one_to_one').merge(insect,on='bat_key',how='left',validate='one_to_one')
# Coarse taxonomic food axes PR177, exact source metric and link count retained; contrast PC1 is descriptive.
master['plant_food_pc1']=master.plant_prey_family_food_PC1;master['insect_food_pc1']=master.arthropod_order_food_PC1
# Separate laryngeal analysis, not all Pteropodidae have no sound (Rousettus uses tongue clicks).
master['laryngeal_group']=~master.family.eq('Pteropodidae')
for x,orig in [('ln_mass','mass_g'),('ln_d3','digit3_mm'),('ln_d5','digit5_mm'),('ln_peak','peak_updated'),('ln_peak_old','peak_frequency_khz'),('ln_peak_contextual','peak_contextual')]:
 master[x]=np.log(master[orig].where(master[orig].gt(0)))
master['ln_dratio']=master.ln_d3-master.ln_d5
master['ln_precip']=np.log(master.bio12_mean.where(master.bio12_mean.gt(0)))
# Global nutritional guild from fixed PR177 labels; no reassignment of 'other'.
# Explicit nearby vs named forest diet. No inference of same year; matching strings are audited.
locmap={'Itaya, Peru':'Rio_Itaya','Parque Estadual do Rio Doce':'RioDoce','Salto Morato':'SaltoMorato'}
local=diet[diet.locality.isin(locmap)].copy();local['forest']=local.locality.map(locmap);local['match_class']='named_forest_period_unverified'
# Two spatial candidates, not automatically admitted as same forest.
for forest,study in [('Guacharacal','Rios-Blanco 2015'),('Morro_do_Elefante','Moraes Weber 2011')]:
 r=frame[frame.forest.eq(forest)].iloc[0];z=diet[diet.study.eq(study)&diet.lat.notna()&diet.lon.notna()].copy()
 x=pd.to_numeric(z.lat,errors='coerce');y=pd.to_numeric(z.lon,errors='coerce')
 dist=6371*2*np.arcsin(np.sqrt(np.sin(np.deg2rad(x-r.lat)/2)**2+np.cos(np.deg2rad(x))*np.cos(np.deg2rad(r.lat))*np.sin(np.deg2rad(y-r.lon)/2)**2))
 z=z[dist.le(5)].copy();z['forest']=forest;z['match_class']='near_reference_5km_not_same_plot';local=pd.concat([local,z],ignore_index=True)
# New local fruit-genus network digitized from Barbosa (2018) Figure 3;
# checked against all six animal and eight plant degrees in the thesis.
cb=pd.read_csv(a.inputs/'carlos_botelho_fruit_genus_links.csv')
assert len(cb)==18 and cb.bat_key.nunique()==6 and cb.food.nunique()==8
cb['source_row']=range(1,len(cb)+1);cb['match_class']='named_forest_period_unverified'
cb['count']=np.nan;cb['layer']=None;cb['food_kind']='plant, fruit; genus-level binary record';cb['bat_key']=cb.bat_key.where(cb.bat_key.isin(keys))
local=pd.concat([local,cb],ignore_index=True,sort=False)
local['plant_key']=local.food.map(norm)
# Use exact plant name lookup only; genus-only links cannot receive species mean stature.
plant=links.groupby('plant_key').plant_height_m.median()
local['host_stature_m']=local.plant_key.map(plant)
local.loc[local.forest.eq('Carlos_Botelho'),'host_stature_m']=np.nan
save(local[['forest','match_class','source_row','bat_key','source','study','locality','food','food_kind','count','layer','host_stature_m']],'local_diet_evidence.csv.gz')
lh=local[local.match_class.eq('named_forest_period_unverified')&local.bat_key.notna()&local.host_stature_m.gt(0)].drop_duplicates(['forest','bat_key','plant_key']).copy()
lh['log_host_stature']=np.log(lh.host_stature_m)
loc=lh.groupby(['forest','bat_key']).agg(local_plant_height=('log_host_stature','mean'),local_height_taxa=('plant_key','nunique')).reset_index()
loc.loc[loc.local_height_taxa.lt(2),'local_plant_height']=np.nan
save(loc,'local_diet_stature.csv')
# Resource census and plant host availability as independent evidence types, not substitute raw prey.
resource=read('src_canonical_resources')
r=resource[resource.site.isin(forests)].copy();assert set(r.site)=={'Apennines'}
# Explicit source and paired plot, matched layer count. Not nighttime consumed prey.
ap=read('apennines_resource');assert ap.Plot.nunique()==20
# Actual height-sampled standing stem data Nouragues & second forest Paracou plot. Genus match to documented food.
# Calculate share of inventoried stems in species' globally documented plant genera, not fruit yield.
host=diet[diet.food_kind.str.startswith('plant',na=False)&diet.bat_key.notna()].copy()
host['plant_genus']=host.food.astype('string').str.strip().str.replace('_',' ').str.split().str[0].str.lower()
host=host[host.plant_genus.str.fullmatch('[a-z]{3,}',na=False)&~host.plant_genus.isin(['unknown','unidentified','plant','fruit','seed','pollen'])]
hostsets=host.groupby('bat_key').plant_genus.agg(set).to_dict()
# Local genus documentation compared to nonlocal/global listed genera; this is coverage/recurrence, not dietary selection.
lg=local[local.match_class.eq('named_forest_period_unverified')&local.bat_key.notna()].copy()
lg['g']=lg.food.astype('string').str.strip().str.replace('_',' ').str.split().str[0].str.lower()
lg=lg[lg.g.str.fullmatch('[a-z]{3,}',na=False)&~lg.g.isin(['unknown','unidentified','plant','fruit','seed','pollen','cucurbitaceae'])]
# Remove all named-forest diet sources from global list; avoids reusing these exact source links.
outside=host[~host.locality.isin(locmap)]
outside_sets=outside.groupby('bat_key').plant_genus.agg(set).to_dict()
rr=[]
for (forest,bat),zz in lg.groupby(['forest','bat_key']):
 u=set(zz.g);w=outside_sets.get(bat,set())
 if w:rr.append(dict(forest=forest,bat_key=bat,local_listed_genera=len(u),external_listed_genera=len(w),shared=len(u&w),local_recall=len(u&w)/len(u),jaccard=len(u&w)/len(u|w),qualification='documented links, not intake or availability; external source can include unidentified geography'))
save(pd.DataFrame(rr),'local_vs_external_food_genera.csv')
avail=[]
for forest in ['Nouragues','Paracou']:
 t=pd.read_csv(a.inputs/(forest.lower()+'_standing_stems.csv'))
 for bat in v.loc[v.forest.eq(forest),'bat_key'].unique():
  g=hostsets.get(bat,set());known=t.plant_genus.notna()&~t.plant_genus.str.lower().isin(['indet','unknown','unidentified'])
  avail.append(dict(forest=forest,bat_key=bat,host_genera=len(g),known_stems=int(t.loc[known,'standing_stems'].sum()),matched_stems=int(t.loc[known&t.plant_genus.isin(g),'standing_stems'].sum()) if g else np.nan,qualification='standing stems in source plot, not fruit availability or height; no co-period measurement'))
avail=pd.DataFrame(avail);save(avail,'host_standing_stem_context.csv')
g=pd.read_csv(a.inputs/'gedi_profiles.csv')
g5=g[g.support.eq('5km')&g.eligible].copy();g2=g[g.support.eq('2km')&g.eligible].copy()
# p4/5 above 20m; contextual structural metric, not actual opening volume.
for z in [g5,g2]:z['upper_pavd_share']=(z.p4+z.p5)/z[['p0','p1','p2','p3','p4','p5']].sum(axis=1)
# Forest×method×species: equal-weight existing panel profiles, no multiplying dietary rows.
d=v.groupby(['forest','method','bat_key']).agg(upper_share=('upper_share','mean'),log_rate_ratio=('log_rate_ratio','mean'),panels=('unit','nunique'),n=('n','sum')).reset_index()
d=d.merge(master,on='bat_key',validate='many_to_one').merge(frame[['forest','country','region']],on='forest',validate='many_to_one')
d=d.merge(g5[['forest','rh99','pgap','upper_pavd_share','shots']].rename(columns={'shots':'gedi_shots'}),on='forest',how='left',validate='many_to_one').merge(loc[['forest','bat_key','local_plant_height','local_height_taxa']],on=['forest','bat_key'],how='left',validate='many_to_one')
# Scope-preserving coverage accounting
frame['raw_tierA_rows']=frame.forest.map(layer[layer.tier.eq('A')].groupby('landscape_id').size()).fillna(0).astype(int)
frame['raw_species']=frame.forest.map(layer[layer.tier.eq('A')].groupby('landscape_id').bat_key.nunique()).fillna(0).astype(int)
frame['eligible_species']=frame.forest.map(d.groupby('forest').bat_key.nunique()).fillna(0).astype(int)
frame['eligible_rows']=frame.forest.map(d.groupby('forest').size()).fillna(0).astype(int)
for name,col in [('primary_climate','climate_primary'),('peak_old','peak_frequency_khz'),('peak_updated','peak_updated'),('full_digits','digit3_mm'),('global_plant_height','plant_height'),('global_insect_size','prey_size_index'),('plant_food_pc','plant_food_pc1'),('insect_food_pc','insect_food_pc1')]:
 mask=d[col].notna()
 if name=='primary_climate':mask=d[col].eq(True)
 if name=='full_digits':mask=mask&d.digit5_mm.notna()
 frame[name+'_species']=frame.forest.map(d[mask].groupby('forest').bat_key.nunique()).fillna(0).astype(int)
frame['gedi_old_5km']=frame.forest.isin(g5[g5.source.str.startswith('PR167')].forest)
frame['gedi_5km']=frame.forest.isin(g5.forest);frame['gedi_2km']=frame.forest.isin(g2.forest)
frame['named_diet_rows']=frame.forest.map(local[local.match_class.eq('named_forest_period_unverified')].groupby('forest').size()).fillna(0).astype(int)
frame['nearby_diet_rows']=frame.forest.map(local[local.match_class.str.startswith('near')].groupby('forest').size()).fillna(0).astype(int)
frame['paired_layer_resource']=frame.forest.eq('Apennines')
frame['direct_plot_structure']=frame.forest.eq('Apennines')
frame['seedfall_quantity_nonheight']=frame.forest.eq('Nouragues')
frame['standing_stem_proxy']=frame.forest.isin(['Nouragues','Paracou'])
frame['all_local_resource_diet_structure_acoustic_same_period']=False
save(frame,'forest31_coverage.csv')
keep=['bat_key','name','family','genus','guild','laryngeal_group','climate_primary','peak_frequency_khz','peak_updated','peak_contextual','peak_filled','peak_evidence','call_duration_ms','call_duration_ms_updated','call_bandwidth_khz','call_bandwidth_khz_updated','digit3_mm','digit5_mm','ln_mass','ln_d3','ln_d5','ln_dratio','ln_peak','ln_peak_old','ln_peak_contextual','bio1_mean','ln_precip','plant_height','plant_width','plant_units','prey_size_index','plant_food_pc1','insect_food_pc1']
save(master[keep],'global_functional_species.csv.gz')
keep2=['forest','method','bat_key','country','region','upper_share','log_rate_ratio','panels','n','rh99','pgap','upper_pavd_share','gedi_shots','local_plant_height','local_height_taxa']+keep[1:]
save(d[keep2],'forest_species_bridge.csv.gz')

# Macroecology, not predictive score. Fit on identical rows for each nested comparison;
# forest fixed effects (within forest×method), balanced weights; crossed forest/genus bootstrap.
rng=np.random.default_rng(73131);models=[];coef=[];groups=[];model_members=[];influence=[]
def within(z,cols,group,weights):
 x=z[cols].to_numpy(float);code,levels=pd.factorize(z[group],sort=True)
 y=x.copy()
 for i in range(len(levels)):
  m=code==i;w=weights[m]
  if w.sum()>0:y[m]=x[m]-np.average(x[m],axis=0,weights=w)
 return y
def fit(z,y,x,group,clust,tag,domain,support,standardize):
 # standardized on unique species, avoiding repeated species weights in scaling.
 z=z.dropna(subset=[y,*x,group,clust,'bat_key']).copy()
 z=z[z.groupby(group)[group].transform('size')>=2].copy()
 if len(z):z=z.reset_index(drop=True)
 n=len(z);nf=z[group].nunique();ns=z.bat_key.nunique();ng=z[clust].nunique()
 for _,r in z[['bat_key',group,clust]].drop_duplicates().iterrows():model_members.append({'model':tag,'domain':domain,'support':support,'bat_key':r.bat_key,'group':r[group],'cluster':r[clust]})
 if n<=len(x)+5 or nf<4 or ns<8 or ng<4:
  models.append(dict(model=tag,domain=domain,support=support,n=n,groups=nf,species=ns,clusters=ng,status='insufficient_support'));return
 q=z.drop_duplicates('bat_key')
 for col in standardize:
  sd=q[col].std(ddof=0)
  if not np.isfinite(sd) or sd<=0:models.append(dict(model=tag,domain=domain,support=support,n=n,groups=nf,species=ns,clusters=ng,status='zero_variation_'+col));return
  z[col]=(z[col]-q[col].mean())/sd
 # forest-level variables lack within-group main effects; their interaction modulates species effect.
 if 'interact_food_structure' in x:
  z['interact_food_structure']=z['food_axis']*((z['struct']-z['struct'].mean())/z['struct'].std(ddof=0))
 w=1/z.groupby(group)[group].transform('size').to_numpy(float)
 arr=within(z,[y,*x],group,w);Y=arr[:,0];X=arr[:,1:]
 # Recompute fixed-effect centering for each crossed resample/deletion.
 codes,names=pd.factorize(z[group],sort=True)
 raw=z[[y,*x]].to_numpy(float)
 def reg(wt):
  sums=np.bincount(codes,weights=wt,minlength=len(names))
  means=np.column_stack([np.bincount(codes,weights=wt*raw[:,k],minlength=len(names))/np.maximum(sums,1e-300) for k in range(raw.shape[1])])
  centered=raw-means[codes]
  Y=centered[:,0];X=centered[:,1:]
  ok=wt>0
  if ok.sum()<=len(x)+2:return None
  A=X[ok]*np.sqrt(wt[ok,None]);b=Y[ok]*np.sqrt(wt[ok])
  if np.linalg.matrix_rank(A)<len(x):return None
  return np.linalg.lstsq(A,b,rcond=None)[0]
 beta=reg(w)
 if beta is None:models.append(dict(model=tag,domain=domain,support=support,n=n,groups=nf,species=ns,clusters=ng,status='rank_deficient'));return
 yss=np.sum(w*Y**2);sse=np.sum(w*(Y-X@beta)**2)
 u,inv=np.unique(z[group],return_inverse=True);j,jinv=np.unique(z[clust],return_inverse=True)
 boot=[]
 for _ in range(a.bootstrap):
  wa=np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u))[inv]
  wb=np.ones(len(z)) if group==clust else np.bincount(rng.integers(0,len(j),len(j)),minlength=len(j))[jinv]
  b=reg(w*wa*wb)
  if b is not None:boot.append(b)
 B=np.array(boot)
 condition=np.linalg.cond(X*np.sqrt(w[:,None]))
 models.append(dict(model=tag,domain=domain,support=support,n=n,groups=nf,species=ns,clusters=ng,status='fit',within_r2=1-sse/yss if yss>0 else np.nan,condition=condition,boot_success=len(B)))
 for i,col in enumerate(x):
  lo,hi=np.quantile(B[:,i],[.025,.975]) if len(B)>=100 else (np.nan,np.nan)
  coef.append(dict(model=tag,domain=domain,support=support,term=col,beta=beta[i],lo=lo,hi=hi))
 # Unadjusted within-group direction as descriptive recurrence; not pooled p-values.
 if 'food_axis' in x:
  idx=x.index('food_axis')
  for kind,col in [('forest_or_genus',group),('genus',clust)]:
   for kk in z[col].unique():
    b=reg(w*(z[col].ne(kk).to_numpy()))
    if b is not None:influence.append(dict(model=tag,domain=domain,excluded_type=kind,excluded=kk,food_beta=b[idx]))
  for k,h in z.groupby(group):
   if len(h)>=3 and h.food_axis.nunique()>=2 and h[y].nunique()>=2:
    groups.append(dict(model=tag,domain=domain,support=support,group=k,n=len(h),spearman=spearmanr(h.food_axis,h[y]).statistic))
# Global independent association: exclude every n>=5 focal species to assess traits-to-food association outside vertical cohort.
focal=set(d.bat_key)
domains=[('fruit_stature','fruit','plant_height'),('fruit_width','fruit','plant_width'),('insect_size','insect','prey_size_index'),('fruit_taxon_PC1','fruit','plant_food_pc1'),('insect_taxon_PC1','insect','insect_food_pc1')]
base=['ln_mass','ln_d3','ln_d5','ln_peak']
climate=['bio1_mean','ln_precip']
for domain,guild,food in domains:
 # Global analysis within genus (not a phylogenetic model).
 z=master[master.guild.eq(guild)&master.laryngeal_group&~master.bat_key.isin(focal)].copy()
 z['food_axis']=z[food];z=z[z[base+['food_axis']].notna().all(axis=1)]
 fit(z,'food_axis',base,'genus','genus',domain+'_global_nonfocal',domain,'global_nonfocal_species_within_genus',base)
 # Reduced global models distinguish scarcity of the measured wing+sound cohort
 # from a biological absence of association. All-species and out-of-frame analyses are separate.
 if domain in ('fruit_stature','fruit_width','insect_taxon_PC1'):
  reduced=['ln_mass','ln_dratio']+(['ln_peak'] if guild=='insect' else [])
  for scope in ('all','nonfocal'):
   zz=master[master.guild.eq(guild)&master.laryngeal_group].copy()
   if scope=='nonfocal':zz=zz[~zz.bat_key.isin(focal)]
   zz['food_axis']=zz[food];zz=zz.dropna(subset=reduced+['food_axis'])
   fit(zz,'food_axis',reduced,'genus','genus',domain+'_global_reduced_'+scope,domain,'global_species_within_genus',reduced)
 for method in ['capture','acoustic']:
  q=d[d.guild.eq(guild)&d.method.eq(method)&d.laryngeal_group].copy();q['food_axis']=q[food]
  # Core fixed cohort: complete direct digits, acoustics, climate and food.
  q=q[q.climate_primary.eq(True)].dropna(subset=base+climate+['food_axis'])
  x=base+climate+['food_axis'];tag=f'{domain}_{method}'
  fit(q,'upper_share',base+climate,'forest','genus',tag+'_trait_climate',domain,'same_rows',base+climate)
  fit(q,'upper_share',x,'forest','genus',tag+'_trait_climate_food',domain,'same_rows',x)
  # Collinearity sensitivity: reduce wing lengths to measured ratio, keep size and frequency.
  reduced=['ln_mass','ln_dratio','ln_peak']+climate+['food_axis']
  fit(q,'upper_share',reduced,'forest','genus',tag+'_ratio_climate_food',domain,'same_rows',reduced)
  # More inclusive same-row food+climate association (without claiming independent trait effects)
  q2=d[d.guild.eq(guild)&d.method.eq(method)&d.climate_primary.eq(True)].copy();q2['food_axis']=q2[food]
  q2=q2.dropna(subset=['ln_mass']+climate+['food_axis'])
  fit(q2,'upper_share',['ln_mass']+climate,'forest','genus',tag+'_broad_climate',domain,'broad_same_rows',['ln_mass']+climate)
  fit(q2,'upper_share',['ln_mass']+climate+['food_axis'],'forest','genus',tag+'_broad_food',domain,'broad_same_rows',['ln_mass']+climate+['food_axis'])
  # Structure interaction on exactly the same rows, not an across-forest main effect.
  q3=q2.dropna(subset=['upper_pavd_share']).copy();q3['struct']=q3.upper_pavd_share;q3['interact_food_structure']=q3.food_axis*q3.struct
  fit(q3,'upper_share',['ln_mass']+climate+['food_axis'],'forest','genus',tag+'_gedi_additive',domain,'gedi_5km_same_rows',['ln_mass']+climate+['food_axis'])
  fit(q3,'upper_share',['ln_mass']+climate+['food_axis','interact_food_structure'],'forest','genus',tag+'_gedi_interaction',domain,'gedi_5km_same_rows',['ln_mass']+climate+['food_axis'])
# Independent morphological differentiation within same forest/method, acoustic vs wing, with two structure supports.
for guild in ['fruit','insect','other']:
 for method in ['capture','acoustic']:
  q=d[d.guild.eq(guild)&d.method.eq(method)&d.laryngeal_group].dropna(subset=base+['upper_pavd_share']).copy()
  # Relative placement DIII and DV as separate log lengths, log peak and mass.
  fit(q,'upper_share',base,'forest','genus',f'{guild}_{method}_full_traits_GEDI','traits','gedi_5km_complete',base)
# Direct same-row separation of fruit stature and width, including the opposite axis as a control.
q=d[d.method.eq('capture')&d.guild.eq('fruit')&d.climate_primary.eq(True)].copy()
q['food_axis']=q.plant_height;q['other_food_axis']=q.plant_width
q=q.dropna(subset=['ln_mass']+climate+['food_axis','other_food_axis'])
fit(q,'upper_share',['ln_mass']+climate+['food_axis','other_food_axis'],'forest','genus','fruit_capture_stature_and_width','fruit_stature','both_functional_axes',['ln_mass']+climate+['food_axis','other_food_axis'])
# Two-km GEDI sensitivity on same fruit stature cohort. Independent support check.
for support,zg in [('2km',g2)]:
 q=d[d.method.eq('capture')&d.guild.eq('fruit')&d.climate_primary.eq(True)].copy()
 q=q.drop(columns=['upper_pavd_share']).merge(zg[['forest','upper_pavd_share']],on='forest',how='inner',validate='many_to_one')
 q['food_axis']=q.plant_height;q=q.dropna(subset=['ln_mass']+climate+['food_axis','upper_pavd_share']);q['struct']=q.upper_pavd_share;q['interact_food_structure']=q.food_axis*q.struct
 fit(q,'upper_share',['ln_mass']+climate+['food_axis'],'forest','genus','fruit_stature_capture_gedi2_additive','fruit_stature','gedi_2km_same_rows',['ln_mass']+climate+['food_axis'])
 fit(q,'upper_share',['ln_mass']+climate+['food_axis','interact_food_structure'],'forest','genus','fruit_stature_capture_gedi2_interaction','fruit_stature','gedi_2km_same_rows',['ln_mass']+climate+['food_axis'])
# Strict local named diet stature support only; source periods unknown.
q=d[d.method.eq('capture')&d.local_plant_height.notna()].copy();q['food_axis']=q.local_plant_height
fit(q,'upper_share',['ln_mass','food_axis'],'forest','genus','local_diet_named_stature','local_stature','period_unverified',['ln_mass','food_axis'])
assert len(set(x['model'] for x in models))==len(models)
save(pd.DataFrame(models),'model_support.csv');save(pd.DataFrame(coef),'model_coefficients.csv');save(pd.DataFrame(groups),'forest_direction.csv');save(pd.DataFrame(model_members),'model_membership.csv.gz');save(pd.DataFrame(influence),'leave_group_influence.csv')
# Append analysis evidence into standalone SQLite extension, without changing original integrated DB.
ext=a.out/'Forest31_bridge.sqlite'
if ext.exists():ext.unlink()
cc=sqlite3.connect(ext)
for file in sorted(a.out.glob('*.csv*')):
 df=pd.read_csv(file,low_memory=False);df.to_sql(file.name.split('.csv')[0],cc,index=False,if_exists='fail')
for file in sorted(a.inputs.glob('*.csv')):
 df=pd.read_csv(file,low_memory=False);df.to_sql('source_'+file.stem,cc,index=False,if_exists='fail')
assert cc.execute('pragma integrity_check').fetchone()[0]=='ok';cc.close()
# Coverage report (species counts do not sum over forests)
sp=d.drop_duplicates('bat_key');result={'fixed_forests':len(frame),'strict_vertical_forests':d.forest.nunique(),'eligible_species':sp.bat_key.nunique(),'eligible_forest_method_species':len(d),'gedi_old':int(frame.gedi_old_5km.sum()),'gedi_new':int(frame.gedi_5km.sum()),'gedi_2km':int(frame.gedi_2km.sum()),'peak_before':int(sp.peak_frequency_khz.notna().sum()),'peak_after_numeric':int(sp.peak_updated.notna().sum()),'peak_after_context':int(sp.peak_contextual.notna().sum()),'duration_before':int(sp.call_duration_ms.notna().sum()),'duration_after':int(sp.call_duration_ms_updated.notna().sum()),'bandwidth_before':int(sp.call_bandwidth_khz.notna().sum()),'bandwidth_after':int(sp.call_bandwidth_khz_updated.notna().sum()),'named_diet_forests':int(frame.named_diet_rows.gt(0).sum()),'nearby_diet_forests':int(frame.nearby_diet_rows.gt(0).sum()),'paired_resource_forests':int(frame.paired_layer_resource.sum()),'local_stature_pairs':int(d.local_plant_height.notna().sum()),'plant_height_species':int(sp.plant_height.notna().sum()),'prey_size_species':int(sp.prey_size_index.notna().sum()),'fit_models':sum(x['status']=='fit' for x in models),'attempted_models':len(models),'integrity':'ok'}
(a.out/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
