"""Regional measured niches: no inferred missing digits, no pooled observation as independent site."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
import json, re
from scipy.spatial.distance import euclidean
I=Path('inputs'); O=Path('outputs'); O.mkdir(exist_ok=True)
BASE=Path('../global_functional_niche_atlas_v1'); BASE=BASE if BASE.exists() else Path('../global_macro')
VERT=Path('../global_observed_niche_bridge_v1'); VERT=VERT if VERT.exists() else Path('../global_vertical')
M=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz',low_memory=False).set_index('accepted_key')
def save(df,name):df.to_csv(O/(name+'.csv'),index=False,float_format='%.8g')
def key(s):return s.lower().replace(' ','_')
def hell(a,b):return euclidean(np.sqrt(a),np.sqrt(b))/np.sqrt(2)
# Original sample-level diet data: normalize unique taxa within each sample, then equally weight samples.
md=pd.read_csv(I/'montana_metadata_bats.csv').set_index('Sample_ID')
otu=pd.read_csv(I/'montana_otu_table.csv').set_index('ASV')
tax=pd.read_csv(I/'montana_tax_table.csv').set_index('ASV')
ids=pd.read_csv(I/'montana_sample_list.csv').Sample_ID
assert set(ids)==set(md.Sample_ID_2) and set(md.index)==set(otu.columns) and set(otu.index)==set(tax.index)
assert md.index.is_unique and otu.index.is_unique and tax.index.is_unique
codes={'EPFU':'eptesicus_fuscus','LANO':'lasionycteris_noctivagans','LACI':'lasiurus_cinereus','MYEV':'myotis_evotis','MYLU':'myotis_lucifugus','MYTH':'myotis_thysanodes','MYVO':'myotis_volans'}
# MDD names differ for hoary bat: verify exact mapping explicitly.
codes['LACI']='aeorestes_cinereus' if 'aeorestes_cinereus' in M.index else 'lasiurus_cinereus'
md['species']=md.Bat_Species.map(codes)
assert md.species.isin(M.index).all(),md.loc[~md.species.isin(M.index),'species']
md['region']=np.select([md.Longitude.lt(-113.5),md.Longitude.lt(-111.5)],['Western','Central'],default='Eastern')
hubs={'Western':(-113.9810,46.71516),'Central':(-112.4467,46.43764),'Eastern':(-110.8537,46.84127)}
lon0,lat0=np.array([hubs[r] for r in md.region]).T
lat=np.radians(md.Latitude.to_numpy()); lat0=np.radians(lat0)
dlat=lat-lat0; dlon=np.radians(md.Longitude.to_numpy()-lon0)
md['hub_km']=6378.137*2*np.arcsin(np.sqrt(np.sin(dlat/2)**2+np.cos(lat)*np.cos(lat0)*np.sin(dlon/2)**2))
md['author_geo_gate']=md.hub_km.le(5)&~md.Sample_ID_2.isin(['EPFU53','MYTH07'])
md['author_depth_gate']=otu.sum(axis=0).reindex(md.index).ge(100)
md['primary']=md.author_geo_gate&md.author_depth_gate
md['study']='Montana';md['site']=md.Site2;md['season']=md.Season;md['year']=md.Year.astype(str)
md['unit']=md.index;md['genus']=md.species.map(M.genus)
save(md.reset_index()[['Sample_ID','species','region','site','season','year','hub_km','author_geo_gate','author_depth_gate','primary']],'montana_sample_gate')
p=pd.read_csv(I/'Plecotus.csv',sep=';')
p=p[p.Dataset.eq('PooledStool')].copy() # replicas are sensitivity, not independent
p['species']='plecotus_'+p.Bat_species
p['study']='Geneva_Plecotus';p['region']='Geneva_region';p['site']=p.Colony;p['season']=p.Season;p['year']='study_period';p['unit']=p.Sample_name
p['genus']='Plecotus'
assert p.groupby('unit')[['species','site','season']].nunique().max().max()==1
pm=p[['unit','study','region','site','season','year','species','genus']].drop_duplicates().set_index('unit',drop=False)
meta=pd.concat([md[md.primary][['unit','study','region','site','season','year','species','genus']],pm])
rows=[]; meta_cols=['study','region','site','season','year','species','genus','unit']
for rank in ['Order','Family']:
 # Equal weight unique prey taxon incidence within individual/stool pool; not abundance or prey availability.
 mt=otu.loc[tax.Phylum.eq('Arthropoda')].gt(0).T.loc[md.index[md.primary]]
 labels=tax.loc[mt.columns,rank]; valid=labels.notna()&~labels.astype(str).str.lower().isin(['unassigned','unknown','na',''])
 mt=mt.loc[:,valid].T.groupby(labels[valid]).max().T.astype(float)
 mt=mt.div(mt.sum(axis=1).replace(0,np.nan),axis=0).dropna()
 pp=p[p.Diet.eq('Yes') & p[rank].notna() & ~p[rank].astype(str).str.lower().isin(['unknown','unassigned','na',''])]
 pt=pd.crosstab(pp.unit,pp[rank]).gt(0).astype(float);pt=pt.div(pt.sum(axis=1),axis=0)
 for mat,mm in [(mt,md),(pt,pm)]:
  d=mat.rename_axis('unit').reset_index().melt('unit',var_name='taxon',value_name='share')
  d=d[d.share.gt(0)].merge(mm[meta_cols].reset_index(drop=True),on='unit',validate='many_to_one')
  d['rank']=rank;rows.append(d)
L=pd.concat(rows,ignore_index=True);save(L,'diet_sample_incidence')
# One profile per species x region/site x matched season/year; no same colony claim for Plecotus.
C=[]; profiles=[]; contrasts=[]; coverage=[]; partition=[]
for (study,rank),d in L.groupby(['study','rank']):
 wide=d.pivot_table(index=meta_cols,columns='taxon',values='share',aggfunc='sum',fill_value=0)
 assert np.allclose(wide.sum(axis=1),1)
 for grain in ['region','site']:
  for temporal in ['matched','pooled']:
   spatial=grain; block=['study',spatial]+(['season','year'] if temporal=='matched' else []) 
   groups=block+['genus','species']
   gr=wide.groupby(level=groups); counts=gr.size(); prof=gr.mean()
   # profiles are equal samples; precise local comparisons require >=3 independent sample pools/species.
   for min_n in [3,5]:
    ok=counts.ge(min_n)
    for gi,sub in prof[ok].groupby(level=block+['genus']):
     for a,b in combinations(sub.index,2):
      aa=a[-1];bb=b[-1]
      if aa==bb:continue
      rec=dict(zip(block+['genus'],gi)); rec.update(rank=rank,grain=grain,temporal=temporal,min_n=min_n,
            species_a=aa,species_b=bb,n_a=int(counts[a]),n_b=int(counts[b]),distance=hell(prof.loc[a],prof.loc[b]))
      for c in ['digit3_mm','digit5_mm','peak_frequency_khz','mass_g']:
       rec[c+'_a']=M.loc[aa,c]; rec[c+'_b']=M.loc[bb,c]
      C.append(rec)
    # Compare genuinely same taxon regional/temporal turnover across different regions, same season/year, where both have >=3 samples.
    if grain=='region':
     for gi,sub in prof[ok].groupby(level=['study','genus','species']+(['season','year'] if temporal=='matched' else [])):
      for a,b in combinations(sub.index,2):
       if a[1]==b[1]: continue
       rec={'study':study,'rank':rank,'temporal':temporal,'min_n':min_n,'species':a[-1],'region_a':a[1],'region_b':b[1],'n_a':counts[a],'n_b':counts[b],'distance':hell(prof.loc[a],prof.loc[b])}
       if temporal=='matched':rec.update(season=a[2],year=a[3])
       contrasts.append(rec)
   if grain=='region' and temporal=='matched':
    for idx,row in prof.iterrows():
     for taxon,v in row.items():
      if v>0:profiles.append(dict(zip(groups,idx),rank=rank,taxon=taxon,share=v,n=counts[idx]))
 # Sample-level variation partition among congeneric taxa, conditioned on region x season x year.
 # Descriptive only: no sample-label significance, repeated samples/colonies and uneven n.
 for genus,g in wide.groupby(level='genus'):
  if g.index.get_level_values('species').nunique()<2: continue
  ix=g.index.to_frame(index=False)
  ix['block']=ix.region+'|'+ix.season+'|'+ix.year
  # keep blocks with >=2 species having >=3 samples each
  n=ix.groupby(['block','species']).size()
  good=n[n>=3].reset_index()[['block','species']]
  good=good[good.block.isin(good.block.value_counts()[lambda s:s>=2].index)]
  keep=pd.MultiIndex.from_frame(ix[['block','species']]).isin(pd.MultiIndex.from_frame(good))
  if not keep.any():continue
  x=ix[keep].reset_index(drop=True); y=np.sqrt(g.to_numpy()[keep])
  # equal block and species cell weight; sample count does not inflate weight.
  cc=x.groupby(['block','species']).unit.transform('size')
  bc=x.groupby('block').species.transform('nunique')
  w=1/np.sqrt(cc*bc)
  def mat(cols):
   return np.column_stack([np.ones(len(x))]+[pd.get_dummies(x[c],dtype=float).to_numpy() for c in cols])
  def rss(cols):
   A=mat(cols)*w.to_numpy()[:,None];Y=y*w.to_numpy()[:,None]
   return float(np.sum((Y-A@np.linalg.lstsq(A,Y,rcond=None)[0])**2)),int(np.linalg.matrix_rank(A))
  r0,k0=rss([]);rb,kb=rss(['block']);rs,ks=rss(['species']);rf,kf=rss(['block','species'])
  partition.append(dict(study=study,rank=rank,genus=genus,samples=len(x),species=x.species.nunique(),blocks=x.block.nunique(),
   full_rank=kf,species_given_block=(rb-rf)/rb if rb>0 else np.nan,block_given_species=(rs-rf)/rs if rs>0 else np.nan,
   shared_fraction=(r0-rb-rs+rf)/r0 if r0>0 else np.nan,full_explained=(r0-rf)/r0 if r0>0 else np.nan))
C=pd.DataFrame(C);save(C,'diet_local_congeneric_pairs');save(pd.DataFrame(contrasts),'diet_same_species_region_turnover');save(pd.DataFrame(profiles),'diet_region_season_profiles');save(pd.DataFrame(partition),'diet_variation_partition')
# exact directly measured Plecotus digits from local German sample (different locality from Geneva!).
# Table S1 checked against supplemental PDF; no individual-level pseudoreplication.
wing=pd.DataFrame([['plecotus_auritus',51,65.48,.98,53.60,1.30,40.66,8.97],['plecotus_austriacus',26,68.48,2.23,52.68,1.26,42.10,9.49]],columns=['species','n_adults','digit3_mm','digit3_sd','digit5_mm','digit5_sd','forearm_mm','mass_g'])
wing['study']='Germany_Plecotus_2013_2015';wing['method']='caliper_species_mean';wing['source_doi']='10.3390/ani11123460'
for c in ['digit3_mm','digit5_mm','forearm_mm','mass_g']:
 wing['global_'+c]=wing.species.map(M[c])
save(wing,'wing_local_plecotus')
# German co-region morphometry and directly observed diet summary (not same individuals).
# Same species pair replicated in Geneva; different diet methods, so compare only direction.
germ=pd.DataFrame([
 ['plecotus_auritus','Spring',2.86,43,430,5,544.54],
 ['plecotus_auritus','Autumn',2.82,43,430,5,544.54],
 ['plecotus_austriacus','Spring',1.70,24,240,5,2828.30],
 ['plecotus_austriacus','Autumn',2.10,24,240,5,2828.30]],
 columns=['species','season','levins_reported','fecal_pools_all_seasons','pellets_all_seasons','radio_tracked_females','activity_area_ha_mean'])
germ['study']='Germany_Plecotus_2013_2015'
gp=pd.DataFrame(profiles);gp=gp[gp.study.eq('Geneva_Plecotus')&gp['rank'].eq('Order')]
bread=gp.groupby(['species','season']).share.apply(lambda v:1/(v*v).sum()).rename('geneva_effective_orders_incidence').reset_index()
germ=germ.merge(bread,on=['species','season'],validate='one_to_one').merge(wing[['species','digit3_mm','digit5_mm','global_digit3_mm','global_digit5_mm']],on='species',validate='many_to_one')
save(germ,'plecotus_replicated_diet_wing')
# Nyctalus individual measured photographic digit sums. Repeated tag observations averaged per tag.
ny=pd.read_csv(I/'noctule_s1.csv',sep='\t'); both=ny.dropna(subset=['Digit3','Digit5']).copy()
assert np.allclose(both.Digit3,both[['MC3','PP3','MP3','DP3']].sum(axis=1),atol=1e-5)
assert np.allclose(both.Digit5,both[['MC5','PP5','DP5']].sum(axis=1),atol=1e-5)
nyout=both.groupby('PIT_tag').agg(digit3_mm=('Digit3','mean'),digit5_mm=('Digit5','mean'),forearm_mm=('forearm.length.calipers','mean'),mass_g=('mass.of.bat','mean'),source_rows=('Digit3','size')).reset_index()
nyout['species']='nyctalus_noctula';save(nyout,'wing_local_nyctalus')
ca=pd.read_csv(I/'Carollia.txt',sep='\t')
ca['digit5_mm']=ca[['DgVMt','DgVPh1','DgVPh2']].sum(axis=1,min_count=3)
ca['digit3_phalanges_only_mm']=ca[['DgIIIPh1','DgIIIPh2','DgIIIPh3']].sum(axis=1,min_count=3)
ca['species']='carollia_perspicillata'
save(ca[['ID','species','Sex','ForL','digit5_mm','digit3_phalanges_only_mm']],'wing_local_carollia')
# PLOS measured search subtype sII only; repeated pulses -> each tagged individual weighted once.
a=pd.read_csv(I/'molossus_s6.csv');a=a[a.Type.eq('search')&a.Subtype.eq('sII')].copy()
a['species']='molossus_'+a.Species
ac=a.groupby(['species','Transponder']).agg(n_pulses=('Species','size'),start_khz=('Start Frequency','median'),end_khz=('End Frequency','median'),bandwidth_khz=('Bandwidth','median')).reset_index()
save(ac,'acoustic_local_molossus_individual')
# Do not reinterpret duration owing to inconsistent decimal scaling; do not relabel end as peak.
save(ac.groupby('species').agg(individuals=('Transponder','size'),pulses=('n_pulses','sum'),start_khz=('start_khz','mean'),end_khz=('end_khz','mean'),bandwidth_khz=('bandwidth_khz','mean')).reset_index(),'acoustic_local_molossus_species')
# Vertical: prior effort-gated version vs published paired hourly bins. Repeat of same forest, not independent.
b=pd.read_csv(I/'nouragues_bats.csv');mp={'corbre':'cormura_brevirostris','myorip':'myotis_riparius','perkap':'peropteryx_kappleri','permac':'peropteryx_macrotis','sacbil':'saccopteryx_bilineata','saclep':'saccopteryx_leptura'}
b=b[b.Bat.isin(mp)].copy();b['species']=b.Bat.map(mp);b['date']=pd.to_datetime(b.Date).dt.strftime('%Y-%m-%d');b=b.rename(columns={'Tower':'station','HOUR':'hour'})
assert not b.duplicated(['station','date','hour','species','Canopy']).any()
pp=b.pivot(index=['station','date','hour','species'],columns='Canopy',values='Number').dropna().reset_index().rename(columns={'below':'lower_passes','above':'upper_passes'})
prior=pd.read_csv(VERT/'inputs/layer_hourly.csv.gz');prior=prior[prior.landscape.eq('Nouragues')]
j=pp.merge(prior[['station','date','hour','species','lower_passes','upper_passes']],on=['station','date','hour','species'],suffixes=('_published','_prior'),how='outer',indicator=True)
save(j,'vertical_nouragues_hour_alignment')
allv=[]
for frame,dat in [('published_paired_hour_sensitivity',pp),('existing_effort_gate',prior)]:
 for (station,date,species),g in dat.groupby(['station','date','species']):
  low=g.lower_passes.sum();up=g.upper_passes.sum()
  allv.append(dict(frame=frame,station=station,date=date,species=species,paired_hours=len(g),lower_passes=low,upper_passes=up,upper_share=up/(low+up) if low+up else np.nan))
V=pd.DataFrame(allv);save(V,'vertical_nouragues_tower_date')
VP=[]
for (frame,station,date),g in V.groupby(['frame','station','date']):
 for genus in ['Peropteryx','Saccopteryx']:
  gg=g[g.species.map(M.genus).eq(genus)].sort_values('species')
  if len(gg)!=2:continue
  x,y=gg.iloc[0],gg.iloc[1]
  if min(x.lower_passes+x.upper_passes,y.lower_passes+y.upper_passes)<10:continue
  VP.append(dict(frame=frame,station=station,date=date,genus=genus,species_a=x.species,species_b=y.species,upper_share_a=x.upper_share,upper_share_b=y.upper_share,delta_upper_share=y.upper_share-x.upper_share))
save(pd.DataFrame(VP),'vertical_nouragues_matched_pairs')
# Matrix of truly observed new domains, distinguishing same-region from cross-source inherited traits.
Z=L[['study','region','species']].drop_duplicates().assign(local_diet=True)
for s,r,sp,cols in [('Germany_Plecotus_2013_2015','Germany_study_region',wing.species,['local_DIII','local_DV','local_diet']),('Nyctalus_study','Noctule_study_region',['nyctalus_noctula'],['local_DIII','local_DV']),('Carollia_study','Brazil_study_region',['carollia_perspicillata'],['local_DV']),('Panama_Molossus','Gamboa',ac.species.unique(),['local_search_acoustic']),('Nouragues','Nouragues',V.species.unique(),['local_vertical'])]:
 t=pd.DataFrame({'study':s,'region':r,'species':sp});t[cols]=True;Z=pd.concat([Z,t],ignore_index=True)
for c in ['local_diet','local_DIII','local_DV','local_search_acoustic','local_vertical']:
 Z[c]=Z.get(c,False).eq(True)
for c in ['digit3_mm','digit5_mm','peak_frequency_khz','mass_g']:
 Z['inherited_'+c]=Z.species.map(M[c])
Z['local_all_four']=Z[['local_diet','local_DIII','local_DV','local_search_acoustic','local_vertical']].all(axis=1)
save(Z,'regional_evidence_matrix')
print('diet',L.groupby(['study','rank']).agg(n=('unit','nunique'),species=('species','nunique'),taxa=('taxon','nunique')).to_string())
print('gate',md.primary.sum(),'Plecotus pooled',pm.shape[0])
print('pairs',C.groupby(['study','rank','grain','temporal','min_n']).distance.agg(['count','mean']).to_string())
print('partition',pd.DataFrame(partition).to_string(index=False))
print('same-species regional',pd.DataFrame(contrasts).to_string(index=False))
print('wing',len(nyout),len(ca),wing.to_string(index=False))
print('vertical',j._merge.value_counts().to_dict(),pd.DataFrame(VP).groupby(['frame','genus']).delta_upper_share.agg(['count','mean','min','max']).to_string())
print('matrix',Z.shape,Z.local_all_four.sum())
