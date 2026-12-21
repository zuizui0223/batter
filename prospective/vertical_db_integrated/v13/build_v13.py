"""Global exact-name trait evidence and regional occurrence coverage; not a vertical validation."""
import argparse,hashlib,json,pathlib,re,shutil,sqlite3,urllib.request,urllib.parse
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');p.add_argument('raw');p.add_argument('--fixture',action='store_true');a=p.parse_args()
base,out,raw=map(pathlib.Path,(a.base,a.output,a.raw));assert base.resolve()!=out.resolve();raw.mkdir(parents=True,exist_ok=True)
root='https://raw.githubusercontent.com/babetke/synurbat/e0db872bfe527c1955ea128a5e1993741051c896/'
sources={'iucn.csv':('raw/IUCN data merge to zoonotic.csv','c31762f9d4cbd16a4543fd8412c577871b0df922213da86e0f15588b55df43ab'),'references.csv':('raw/Bat References Spreadsheet.csv','285ec863d090b9b9d1d4ae155f42314e6fe074f137df02c8d454cd543e71e3cf')}
for k,(path,digest) in sources.items():
 f=raw/k
 if not f.exists():
  with urllib.request.urlopen(root+urllib.parse.quote(path),timeout=90) as r:f.write_bytes(r.read())
 assert hashlib.sha256(f.read_bytes()).hexdigest()==digest,k
shutil.copy2(base,out); b=sqlite3.connect(base);c=sqlite3.connect(out)
def q(sql):return pd.read_sql_query(sql,c)
def put(t,d):d.to_sql(t,c,index=False,if_exists='fail')
def norm(x):
 if pd.isna(x):return None
 s=str(x).strip().lower().replace('_',' ')
 return s.replace(' ','_') if re.fullmatch('[a-z]+ [a-z]+',s) else None
m=q('select id,mdd_key,family,genus,extinct from int_mdd_chiroptera_species_v11');m=m[m.extinct.eq(0)].copy();assert len(m)==1476 and m.id.is_unique
cur=q('select concept_key,current_key,alert from int_species_current');blocked=set(cur.loc[cur.alert.notna(),'concept_key'])|set(cur.loc[cur.alert.notna(),'current_key'])
ids=m.set_index('mdd_key').id.to_dict()
def exact(d,key='name_key'):
 d=d.copy();d['name_key']=d[key].map(norm);d['mdd_id']=d.name_key.map(ids).where(~d.name_key.isin(blocked));return d
def concept(d):
 d=d.merge(cur,on='concept_key',how='left',validate='m:1');d['name_key']=d.current_key.fillna(d.concept_key).map(norm);d['mdd_id']=d.name_key.map(ids).where(~d.name_key.isin(blocked)&~d.concept_key.isin(blocked));return d
def unique(d):
 d=d[d.mdd_id.notna()].copy();return d[~d.mdd_id.duplicated(keep=False)]
s=pd.read_csv(raw/'iucn.csv',low_memory=False);r=pd.read_csv(raw/'references.csv',low_memory=False);assert len(s)==len(r)==1287 and s.species.is_unique and r.species.is_unique
assert s.set_index('species').Synurbic.sort_index().equals(r.set_index('species').Synurbic.sort_index())
# Only analysis-relevant fields; virus variables and unrelated projected fields not reproduced.
s=s[['species','tip','fam','MSW3_sciName_matched','Synurbic','Complete','adult_mass_g','adult_forearm_length_mm','foraging_stratum','trophic_level','biogeographical_realm','habitat_breadth_n','upper_elevation_m','lower_elevation_m','category','population_trend']].merge(r[['species','Type of anth roosting structure','Reference 1','Reference 2','Reference 3','Year(s) of Pub','Comments']],on='species',validate='1:1')
s=exact(s,'species');s['source_scope']='Betke et al 2024 compiled traits and anthropogenic roost use, not local occurrence or measured height';put('int_bulk_synurbat_traits_v13',s)
# All exact species, source-specific evidence retained; no family/genus guild imputation, no taxonomic collision promotion.
reg=m.rename(columns={'id':'mdd_id'}).drop(columns='extinct')
def attach(d,cols,prefix):
 global reg
 z=unique(d)[['mdd_id']+cols].rename(columns={k:prefix+k for k in cols});reg=reg.merge(z,on='mdd_id',how='left',validate='1:1')
g=concept(q('select concept_key,guild_v8,status_v8 from int_guild_concept_v8'))
g['guild_v8']=g.guild_v8.where(~g.status_v8.isin(['genus_consensus_only','unresolved','conflict']) & g.guild_v8.ne('unknown'))
attach(g,['guild_v8','status_v8'],'curated_')
w=concept(q('select concept_key,aspect_ratio,wing_loading_N_m2,digit3_mm,digit5_mm,forearm_mm,mass_g from int_trait_wide_v3'))
for k in ['aspect_ratio','wing_loading_N_m2','digit3_mm','digit5_mm','forearm_mm','mass_g']:w[k]=w[k].where(w[k]>0)
w['digit3_over_digit5']=w.digit3_mm/w.digit5_mm
attach(w,['aspect_ratio','wing_loading_N_m2','digit3_over_digit5','forearm_mm','mass_g'],'archive_')
# AfroBaT pre-imputation typical mode (2), all mode fields required, allow secondary mode (1) but not multiple typical modes.
modes=['Flycatching','Gleaning','Hawking','Trawling','Hovering','Perching']
af=exact(q('select name_key,'+','.join(modes)+' from int_bulk_afrobat_feeding_strategy_v10'))
af['typical_mode']=af[modes].apply(lambda x:x.index[x.eq(2)][0] if x.notna().all() and x.eq(2).sum()==1 else None,axis=1)
attach(af,modes+['typical_mode'],'afrobat_')
food=['Insectivorous','Frugivorous','Nectarivorous','Carnivorous']
aft=exact(q('select name_key,'+','.join(food)+' from int_bulk_afrobat_trophic_guild_v10'))
aft['typical_food']=aft[food].apply(lambda x:x.index[x.eq(2)][0] if x.notna().all() and x.eq(2).sum()==1 else None,axis=1)
attach(aft,food+['typical_food'],'afrobat_')
el=exact(q('select * from int_bulk_elton_diet_mass_v10'))
groups={'invertebrate':['Diet-Inv'],'vertebrate':['Diet-Vend','Diet-Vect','Diet-Vfish','Diet-Vunk','Diet-Scav'],'fruit':['Diet-Fruit'],'nectar':['Diet-Nect'],'other_plant':['Diet-Seed','Diet-PlantO']}
for k,v in groups.items():el[k]=el[v].sum(axis=1,min_count=len(v))
gc=list(groups)
def dominant(x):
 return x.index[x.eq(x.max())][0] if x.notna().all() and abs(x.sum()-100)<1e-6 and x.max()>=50 and x.eq(x.max()).sum()==1 else None
el['dominant_ABC']=el[gc].apply(dominant,axis=1).where(el['Diet-Certainty'].eq('ABC'))
attach(el,['dominant_ABC','Diet-Certainty']+gc,'elton_')
ph=exact(q('select name_key,[Diet.Plant],[Diet.Vertebrate],[Diet.Invertebrate],[Diet.Method],[Mass.g],[Mass.Method] from int_bulk_phylacine_traits_v11'))
ph['dominant_reported']=ph[['Diet.Plant','Diet.Vertebrate','Diet.Invertebrate']].apply(dominant,axis=1).where(ph['Diet.Method'].eq('Reported 000 Species'))
attach(ph,['dominant_reported','Diet.Method','Mass.g','Mass.Method'],'phylacine_')
attach(s,['Synurbic','adult_mass_g','adult_forearm_length_mm','foraging_stratum','trophic_level','biogeographical_realm'],'synurbat_')
# Keep diet and source-specific behavior separate. No conversion of aerial/arboreal source category into forest height.
reg['has_mode_candidate']=(reg.curated_guild_v8.isin(['aerial','animal_glean','flutter','trawl'])|reg.afrobat_typical_mode.notna()).astype(int)
reg['has_behavior_or_curated_guild']=(reg.curated_guild_v8.notna()|reg.afrobat_typical_mode.notna()).astype(int)
reg['has_diet_candidate']=(reg.afrobat_typical_food.notna()|reg.elton_dominant_ABC.notna()|reg.phylacine_dominant_reported.notna()).astype(int)
reg['has_any_guild_or_diet']=((reg.has_behavior_or_curated_guild==1)|(reg.has_diet_candidate==1)).astype(int)
reg['has_archive_wing_trait']=(reg.archive_aspect_ratio.notna()|reg.archive_wing_loading_N_m2.notna()|reg.archive_digit3_over_digit5.notna()).astype(int)
reg['has_digit_ratio']=reg.archive_digit3_over_digit5.notna().astype(int)
reg['has_synurbat_stratum']=reg.synurbat_foraging_stratum.notna().astype(int)
reg['has_synurbat_roost']=reg.synurbat_Synurbic.notna().astype(int)
reg['scope']='exact MDD source evidence; candidate traits not a measured vertical profile; correlated source databases'
put('int_global_functional_registry_v13',reg)
pool=q('select id as mdd_id,mdd_key,country from int_mdd_country_species_pool_v11')
flags=['has_mode_candidate','has_behavior_or_curated_guild','has_diet_candidate','has_any_guild_or_diet','has_archive_wing_trait','has_digit_ratio','has_synurbat_stratum','has_synurbat_roost']
coverage=pool.merge(reg[['mdd_id']+flags],on='mdd_id',validate='m:1').groupby('country').agg(species=('mdd_id','nunique'),**{f:(f,'sum') for f in flags}).reset_index()
coverage['source_label_question_mark']=coverage.country.str.contains(r'\?',regex=True).astype(int)
put('int_global_functional_country_coverage_v13',coverage)
# Optional regional GBIF candidate coverage, with no new paired forest or local validation claim.
exists=lambda n:c.execute('select 1 from sqlite_master where name=?',(n,)).fetchone() is not None
regional=None;forest_rows=[]
if exists('int_bulk_gbif_regional_candidate_v12'):
 o=q('select gbifID,mdd_id,countryCode,decimalLatitude,decimalLongitude,coordinateUncertaintyInMeters from int_bulk_gbif_regional_candidate_v12')
 o=o.merge(reg[['mdd_id']+flags],on='mdd_id',validate='m:1')
 z=o.drop_duplicates(['countryCode','mdd_id'])
 regional=z.groupby('countryCode').agg(species=('mdd_id','nunique'),**{f:(f,'sum') for f in flags}).reset_index()
 put('int_regional_gbif_functional_coverage_v13',regional)
 # All approximate known landscape reference points: screen distance plus reported positional uncertainty.
 land=q('select landscape_id,lat,lon,country,region,coordinate_note from int_landscape').dropna(subset=['lat','lon'])
 frame='int_default_frame_v9' if exists('int_default_frame_v9') else 'int_default_frame_v3'
 obs=concept(q(f"select distinct landscape_id,concept_key from {frame} where tier='A'"))
 for x in land.itertuples():
  lat=np.deg2rad(o.decimalLatitude);lon=np.deg2rad(o.decimalLongitude)
  v=np.sin((lat-np.deg2rad(x.lat))/2)**2+np.cos(lat)*np.cos(np.deg2rad(x.lat))*np.sin((lon-np.deg2rad(x.lon))/2)**2
  dist=6371*2*np.arcsin(np.sqrt(np.clip(v,0,1)))+o.coordinateUncertaintyInMeters/1000
  observed=set(obs.loc[obs.landscape_id.eq(x.landscape_id),'mdd_id'].dropna())
  for radius in [50,100,200]:
   near=o.loc[dist.le(radius)].drop_duplicates('mdd_id')
   forest_rows.append(dict(landscape_id=x.landscape_id,country=x.country,coordinate_note=x.coordinate_note,radius_km=radius,source_species=len(near),observed_tierA_exact_species=len(observed),observed_species_in_nearby_pool=len(observed&set(near.mdd_id)),**{f:int(near[f].sum()) for f in flags},scope='approximate reference-point proximity only; not forest survey or independent validation'))
 put('int_gbif_landscape_proximity_screen_v13',pd.DataFrame(forest_rows))
manifest=pd.DataFrame([dict(source=k,url=root+urllib.parse.quote(v[0]),sha256=v[1],doi='10.1016/j.isci.2024.110369',note='Betke et al 2024; pinned raw file') for k,v in sources.items()])
put('int_bulk_synurbat_source_v13',manifest)
for obj,sql in b.execute("select name,sql from sqlite_master where sql is not null"):
 assert c.execute('select sql from sqlite_master where name=?',(obj,)).fetchone()[0]==sql,obj
if not a.fixture:
 assert exists('int_default_frame_v9')
 assert c.execute('select count(*),count(distinct landscape_id) from int_default_frame_v9').fetchone()==(3491,50)
 assert c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
assert c.execute('pragma integrity_check').fetchone()[0]=='ok';c.commit()
result=dict(fixture=a.fixture,extant_mdd=len(reg),synurbat_raw=len(s),synurbat_exact_rows=int(s.mdd_id.notna().sum()),synurbat_exact_unique=len(unique(s)),registry_counts={f:int(reg[f].sum()) for f in flags},curated_guild=int(reg.curated_guild_v8.notna().sum()),afrobat_typical_mode=int(reg.afrobat_typical_mode.notna().sum()),elton_ABC_dominant=int(reg.elton_dominant_ABC.notna().sum()),phylacine_reported_dominant=int(reg.phylacine_dominant_reported.notna().sum()),country_or_territory_source_labels=len(coverage),question_mark_labels=int(coverage.source_label_question_mark.sum()),regional_gbif_join=regional is not None,regional_candidate_species=int(o.mdd_id.nunique()) if regional is not None else None,regional_candidate_species_flags={f:int(o.drop_duplicates('mdd_id')[f].sum()) for f in flags} if regional is not None else None,proximity_rows=len(forest_rows),new_tierA_forests=0)
(out.parent/'result_v13.json').write_text(json.dumps(result,indent=2)+'\n');coverage.to_csv(out.parent/'country_functional_coverage_v13.csv',index=False)
if regional is not None:regional.to_csv(out.parent/'regional_functional_coverage_v13.csv',index=False);pd.DataFrame(forest_rows).to_csv(out.parent/'landscape_proximity_v13.csv',index=False)
print(json.dumps(result,indent=2))
