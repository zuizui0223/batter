"""Append source-specific bulk layers; never use occurrences, pooled counts or coarse traits as paired vertical observations."""
import argparse,base64,csv,gzip,hashlib,io,json,pathlib,re,shutil,sqlite3,urllib.request,zipfile,time
import pandas as pd
P=pathlib.Path(__file__).resolve().parent
pa=argparse.ArgumentParser();pa.add_argument('base');pa.add_argument('output');pa.add_argument('raw');pa.add_argument('--local-fixture',action='store_true');a=pa.parse_args()
base,out,raw=map(pathlib.Path,[a.base,a.output,a.raw]);raw.mkdir(parents=True,exist_ok=True)
assert base.resolve()!=out.resolve()
shutil.copy2(base,out)
b=sqlite3.connect(base);c=sqlite3.connect(out)
def query(sql):return pd.read_sql_query(sql,c)
def digest(x):return hashlib.sha256(x).hexdigest()
def put(t,d):
 assert len(d.columns)==len(set(x.lower() for x in d.columns)),t
 d.to_sql(t,c,index=False,if_exists='fail')
 return len(d)
registry=query('select * from int_species_current')
assert len(registry)==334
if not a.local_fixture:
 baseline=query('select * from int_default_frame_v9')
 assert len(baseline)==3491 and baseline.landscape_id.nunique()==50 and baseline[baseline.tier.eq('A')].landscape_id.nunique()==31
manifest=json.loads((P/'snapshot_manifest.json').read_text());dl=json.loads((P/'downloads.json').read_text())
def decode(k):
 m=manifest[k];z=base64.b64decode(''.join((P/'snapshots'/f).read_text() for f in m['parts']),validate=True)
 assert digest(z)==m['sha256'];return z
def get(k):
 d=dl[k];f=raw/k
 if not f.exists():
  for i in range(3):
   try:
    with urllib.request.urlopen(d['url'],timeout=90) as r:f.write_bytes(r.read())
    break
   except Exception:
    if i==2:raise
    time.sleep(2**i)
 z=f.read_bytes();assert digest(z)==d['sha256'],k;return z
def read(k):return pd.read_csv(io.BytesIO(get(k)),encoding='latin1',low_memory=False)
def key(x):
 if pd.isna(x):return None
 s=re.sub(r'[._]',' ',str(x)).strip().lower();t=s.split()
 return '_'.join(t) if len(t)==2 and re.fullmatch('[a-z]+',t[0]) and re.fullmatch('[a-z]+',t[1]) and t[1] not in ('sp','spp','cf','aff','indet','unknown') else None
af=read('africa.csv');assert len(af)==17285 and af[['Genus','Species']].drop_duplicates().shape[0]==266
af['source_row']=range(1,len(af)+1);af['source_taxon']=af.Genus+' '+af.Species;af['name_key']=af.source_taxon.map(key)
af['record_class']='vouchered_occurrence_not_capture_abundance'
put('int_bulk_africa_occurrence_v10',af)
# Double-quoted CSV wrapper is documented by observed physical file format. Decode once; no heuristic row edits.
z=get('atlantic_Capture.csv').decode('latin1');wrapped=list(csv.reader(io.StringIO(z)));assert all(len(x)==1 for x in wrapped)
at=pd.read_csv(io.StringIO('\n'.join(x[0] for x in wrapped)),low_memory=False)
assert len(at)==21320 and at.ID.nunique()==205 and at.Species.nunique()==104 and not at.duplicated(['ID','Species']).any()
assert at.Capture_number.ge(0).all()
at['name_key']=at.Species.map(key)
strata={'U':'understory ground nets','UC':'pooled canopy to understory','BC':'below canopy','C':'canopy'}
at['sampling_scope']=at.Strata_sampling.map(strata).fillna('unknown')
at['paired_eligible']=0;at['zero_interpretation']='source matrix zero; not standardized absence across taxonomic scope'
put('int_bulk_atlantic_capture_v10',at)
s=read('atlantic_Study_site.csv');r=read('atlantic_Reference.csv')
assert s.ID.is_unique and r.ID.is_unique and set(at.ID)==set(s.ID)
assert set(at.ID)-set(r.ID)=={"bat1205"} and set(r.ID)-set(at.ID)=={"bat2105"}
put("int_bulk_atlantic_reference_alert_v10",pd.DataFrame([{"capture_id":"bat1205","reference_id":"bat2105","status":"possible source typo; not automatically joined"}]))
put('int_bulk_atlantic_site_v10',s);put('int_bulk_atlantic_reference_v10',r)
# The newer compilation is a parallel representation, not added to 2017 capture counts.
xlsx=pd.ExcelFile(io.BytesIO(get('atlantic_2020_comp.xlsx')))
for i, sheet in enumerate(xlsx.sheet_names):
 d=pd.read_excel(xlsx,sheet_name=sheet,header=None);d.columns=['col_'+str(j) for j in d.columns];d=d.astype(object).where(d.notna(),None)
 put('int_bulk_atlantic2020_sheet_'+str(i)+'_v10',d)
asia=pd.read_csv(io.BytesIO(gzip.decompress(decode('asia_occurrence'))),low_memory=False)
am=pd.read_csv(P/'asia_dataset_manifest.csv')
assert len(asia)==manifest['asia_occurrence']['rows'] and asia.key.is_unique
assert asia.groupby('datasetKey').size().to_dict()==am.dropna(subset=['retrieved_count']).set_index('dataset_key').retrieved_count.astype(int).to_dict()
asia['name_key']=asia.species.map(key);asia['record_class']='publisher_occurrence_not_capture_abundance'
put('int_bulk_seasia_occurrence_v10',asia);put('int_bulk_seasia_dataset_v10',am)
el=pd.read_csv(io.BytesIO(gzip.decompress(decode('elton_bats'))),low_memory=False);assert len(el)==1116
el['name_key']=el.Scientific.map(key)
put('int_bulk_elton_diet_mass_v10',el)
afro={}
with zipfile.ZipFile(io.BytesIO(decode('afrobat_zip'))) as zz:
 for f in sorted(zz.namelist()):
  if not f.lower().endswith('.csv'):continue
  stem=pathlib.Path(f).stem.lower().replace('afrobat_','');d=pd.read_csv(io.BytesIO(zz.read(f)),encoding='latin1',low_memory=False)
  d['name_key']=d.SpeciesEpithet.map(key);afro[stem]=d
  put('int_bulk_afrobat_'+stem+'_v10',d)
assert len(afro)==11 and len(afro['feeding_strategy'])==320
# Provenance bridge is exact string only, not a new taxonomic resolution or new guild assignment.
frames=[]
for name,df in [('africa',af),('atlantic',at),('seasia',asia),('elton',el),('afrobat',afro['feeding_strategy'])]:
 g=df.dropna(subset=['name_key']).groupby('name_key').size().rename('source_rows').reset_index();g['dataset']=name;frames.append(g)
bridge=pd.concat(frames,ignore_index=True)
reg=registry[['concept_key','current_key','alert']].dropna(subset=['concept_key']).copy()
assert reg.concept_key.is_unique
bridge=bridge.merge(reg,left_on='name_key',right_on='concept_key',how='left',validate='m:1')
bridge['match_status']='unmatched_name';bridge.loc[bridge.current_key.notna(),'match_status']='exact_v9_concept_key'
bridge.loc[bridge.alert.notna(),'match_status']='blocked_v9_taxonomic_alert'
bridge.loc[bridge.alert.notna(),'current_key']=None
put('int_bulk_species_bridge_v10',bridge)
# Join only exact, unblocked source labels. Preserve separate known/unknown and multiple behaviors.
# Any new genus/family or diet-only imputation is excluded from the main guild.
g=query('select * from int_guild_concept_v8')
assert len(g)==312
afo=afro['feeding_strategy'][['name_key','Code','Flycatching','Gleaning','Hawking','Trawling','Hovering','Perching']].merge(afro['trophic_guild'][['Code','Insectivorous','Frugivorous','Nectarivorous','Carnivorous']],on='Code',validate='1:1')
afo=afo[afo.name_key.notna() & ~afo.name_key.duplicated(keep=False)]
elig=reg[reg.alert.isna()][['concept_key','current_key']]
overlay=g[['concept_key','guild_v8','status_v8']].merge(elig,on='concept_key',how='left',validate='1:1')
overlay=overlay.merge(afo,left_on='current_key',right_on='name_key',how='left',validate='m:1')
overlay['scope']='source evidence only; existing guild unchanged'
put('int_bulk_guild_overlay_v10',overlay)
# Explicit data-source manifest; v9 catalog remains untouched.
records=[
 ('africa','10.1038/s41597-024-04170-7','occurrence','int_bulk_africa_occurrence_v10',len(af),'No abundance or vertical inference'),
 ('atlantic','10.1002/ecy.2007','site taxon count','int_bulk_atlantic_capture_v10',len(at),'Stratum is study scope not paired layer counts; older and 2020 workbook not summed'),
 ('seasia','https://www.gbif.org/publisher/768e0109-68c6-4611-b8be-df2ae01aa470','occurrence','int_bulk_seasia_occurrence_v10',len(asia),'CC BY-NC 4.0; snapshot project; no abundance inference'),
 ('afrobat','10.6084/m9.figshare.23587260.v1','pre-imputation trait','int_bulk_afrobat_feeding_strategy_v10',len(afro['feeding_strategy']),'All 11 native tables; no imputed data'),
 ('elton','10.1890/13-1917.1','diet and mass','int_bulk_elton_diet_mass_v10',len(el),'Diet not equivalent to foraging mode; height variables excluded')]
records[2]=tuple('https://www.gbif.org/publisher/768e0109-68c6-4611-b8be-df2ae01aa470' if i==1 else v for i,v in enumerate(records[2]))
put('int_bulk_source_manifest_v10',pd.DataFrame(records,columns=['dataset','citation','record_unit','table_name','rows','scope']))
c.commit()
old_tables=[x[0] for x in b.execute("select name from sqlite_master where type='table'")]
for t in old_tables:
 assert b.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall(),t
old_views=[x[0] for x in b.execute("select name from sqlite_master where type='view'")]
for t in old_views:
 assert b.execute(f'SELECT * FROM "{t}"').fetchall()==c.execute(f'SELECT * FROM "{t}"').fetchall(),t
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
new_tables=[x[0] for x in c.execute("select name from sqlite_master where type='table'") if x[0] not in old_tables]
counts={t:c.execute(f'SELECT COUNT(*) FROM "{t}"').fetchone()[0] for t in new_tables}
res={'local_fixture':a.local_fixture,'african_occurrences':len(af),'african_species':266,'african_countries':int(af.Country.nunique()),'asian_occurrences':len(asia),'asian_datasets':int(am.retrieved_count.notna().sum()),'asian_exact_species_labels':int(asia.name_key.nunique()),'atlantic_cells':len(at),'atlantic_positive_cells':int(at.Capture_number.gt(0).sum()),'atlantic_reported_captures':int(at.Capture_number.sum()),'atlantic_sites':int(at.ID.nunique()),'atlantic_species_labels':int(at.Species.nunique()),'atlantic_strata_site_counts':at.groupby('Strata_sampling').ID.nunique().to_dict(),'afrobat_species':320,'afrobat_tables':len(afro),'elton_bat_rows':len(el),'bulk_name_keys':int(bridge.name_key.nunique()),'bulk_keys_exact_v9':int(bridge.loc[bridge.match_status.eq('exact_v9_concept_key'),'current_key'].nunique()),'unresolved_guilds_with_afrobat_exact_modes':int((overlay.guild_v8.eq('unknown')&overlay.Code.notna()).sum()),'existing_tables_unchanged':len(old_tables),'existing_views_unchanged':len(old_views),'new_paired_forests':0,'new_tables':counts}
(out.parent/'result_v10.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
