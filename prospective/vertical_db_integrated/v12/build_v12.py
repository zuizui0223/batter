"""Add GBIF regional occurrence archive; never promote it to paired vertical observations."""
import argparse,hashlib,json,pathlib,re,shutil,sqlite3,zipfile
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');p.add_argument('raw');p.add_argument('--sample',action='store_true');p.add_argument('--api-snapshot',action='store_true');a=p.parse_args()
base,out,raw=map(pathlib.Path,(a.base,a.output,a.raw));assert base.resolve()!=out.resolve()
receipt=json.loads((raw/'receipt.json').read_text())
assert (receipt['status']=='API_SAMPLE' if a.sample else receipt['status']=='API_SNAPSHOT' if a.api_snapshot else receipt['status']=='SUCCEEDED' and receipt['doi'])
z=raw/'occurrence.zip'
with zipfile.ZipFile(z) as f:
    files=[x for x in f.namelist() if x.endswith('.csv') and '/' not in x];assert len(files)==1,files
    with f.open(files[0]) as stream:
        d=pd.read_csv(stream,sep='\t',dtype=str,keep_default_na=False,low_memory=False)
cols='gbifID datasetKey occurrenceID species speciesKey scientificName taxonRank family genus countryCode decimalLatitude decimalLongitude coordinateUncertaintyInMeters eventDate year month day basisOfRecord occurrenceStatus individualCount license issue'.split()
assert set(cols)<=set(d),set(cols)-set(d)
d=d[cols].copy();assert len(d)==int(receipt['totalRecords']) and d.gbifID.str.fullmatch(r'\d+').all() and d.gbifID.is_unique
for k in ['decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters','year','month','day','individualCount']:
    d[k]=pd.to_numeric(d[k],errors='coerce')
assert d.occurrenceStatus.isin(['PRESENT','DETECTED']).all()
assert d.decimalLatitude.between(-90,90).all() and d.decimalLongitude.between(-180,180).all()
def name(x):
    x=re.sub(r'[._]',' ',str(x)).strip().lower()
    return '_'.join(x.split()) if re.fullmatch(r'[a-z]+ [a-z]+',x) else None
shutil.copy2(base,out)
b=sqlite3.connect(base);c=sqlite3.connect(out)
def q(s):return pd.read_sql_query(s,c)
m=q('select mdd_key,id,extinct from int_mdd_chiroptera_species_v11')
reg=q('select current_key,concept_key,alert from int_species_current')
blocked=set(reg.loc[reg.alert.notna(),'concept_key'])|set(reg.loc[reg.alert.notna(),'current_key'])
m=m[m.extinct.eq(0)];ids=m.set_index('mdd_key').id.to_dict()
d['name_key']=d.species.map(name)
d['mdd_id']=d.name_key.map(ids).where(~d.name_key.isin(blocked))
d['taxon_status']='unresolved_or_nonextant'
d.loc[d.mdd_id.notna(),'taxon_status']='exact_extant_mdd'
d.loc[d.name_key.isin(blocked),'taxon_status']='blocked_existing_taxon_alert'
old=set()
for t in ['int_bulk_seasia_occurrence_v10','int_bulk_batmapph_occurrence_v11']:
    old.update(str(x) for x in q(f'select key from {t}').key)
d['duplicate_existing_gbif_id']=d.gbifID.isin(old).astype(int)
# Same name / 0.01-degree cell / year is a possible duplicate, not proof.
def fingerprint(t,n,lat,lon,y):
    x=t[[n,lat,lon,y]].copy();x.columns=['n','lat','lon','y']
    x=x.dropna();return set(zip(x.n,(x.lat*100).round().astype(int),(x.lon*100).round().astype(int),x.y.astype(int)))
af=q('select name_key,Latitude,Longitude,Year from int_bulk_africa_occurrence_v10')
afkeys=fingerprint(af,'name_key','Latitude','Longitude','Year')
d['africa_possible_duplicate']=0
ok=d.name_key.notna() & d.year.notna()
d.loc[ok,'africa_possible_duplicate']=[int(x in afkeys) for x in zip(d.loc[ok,'name_key'],(d.loc[ok,'decimalLatitude']*100).round().astype(int),(d.loc[ok,'decimalLongitude']*100).round().astype(int),d.loc[ok,'year'].astype(int))]
d['precision_status']='unknown'
d.loc[d.coordinateUncertaintyInMeters.gt(10000),'precision_status']='reported_gt_10km'
d.loc[d.coordinateUncertaintyInMeters.gt(0)&d.coordinateUncertaintyInMeters.le(10000),'precision_status']='reported_le_10km'
d['scope']='horizontal occurrence only; no standardized effort, abundance or vertical stratum'
d['download_doi']=receipt.get('doi')
d['candidate_strict']=(d.mdd_id.notna() & d.duplicate_existing_gbif_id.eq(0) & d.africa_possible_duplicate.eq(0) & d.precision_status.eq('reported_le_10km') & d.license.ne('') & d.countryCode.ne('') & d.taxonRank.isin(['SPECIES','SUBSPECIES','VARIETY','FORM'])).astype(int)
d.to_sql('int_bulk_gbif_regional_occurrence_v12',c,index=False,if_exists='fail')
c.execute('create unique index gbif_v12_id on int_bulk_gbif_regional_occurrence_v12(gbifID)')
c.execute('create view int_bulk_gbif_regional_candidate_v12 as select * from int_bulk_gbif_regional_occurrence_v12 where candidate_strict=1')
coverage=d.groupby('countryCode',dropna=False).agg(records=('gbifID','size'),datasets=('datasetKey','nunique'),species_exact=('mdd_id','nunique'),old_gbif_id=('duplicate_existing_gbif_id','sum'),possible_africa_overlap=('africa_possible_duplicate','sum'),strict_candidates=('candidate_strict','sum')).reset_index()
coverage.to_sql('int_bulk_gbif_regional_coverage_v12',c,index=False,if_exists='fail')
digest=hashlib.sha256(z.read_bytes()).hexdigest()
pd.DataFrame([{'download_key':receipt.get('key'),'doi':receipt.get('doi'),'status':receipt['status'],'archive_sha256':digest,'receipt_json':json.dumps(receipt),'scope':'Africa and Asia GBIF occurrence; candidate-only'}]).to_sql('int_bulk_gbif_regional_source_v12',c,index=False,if_exists='fail')
# Verify original DB object definitions and vertical frame counts remain unchanged.
for obj,sql in b.execute("select name,sql from sqlite_master where sql is not null"):
    assert c.execute('select sql from sqlite_master where name=?',(obj,)).fetchone()[0]==sql,obj
frame='int_default_frame_v9'
if b.execute('select 1 from sqlite_master where name=?',(frame,)).fetchone():
    old_frame=b.execute('select count(*),count(distinct landscape_id) from '+frame).fetchone();new_frame=c.execute('select count(*),count(distinct landscape_id) from '+frame).fetchone();assert old_frame==new_frame
else:
    assert a.sample, 'canonical vertical frame missing';new_frame=(None,None)
if not a.sample:assert new_frame==(3491,50) and c.execute("select count(distinct landscape_id) from "+frame+" where tier='A'").fetchone()[0]==31
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
c.commit()
result=dict(sample=a.sample,api_snapshot=a.api_snapshot,doi=receipt.get('doi'),download_key=receipt.get('key'),archive_sha256=digest,rows=len(d),datasets=d.datasetKey.nunique(),countries=d.countryCode.nunique(),exact_mdd_species=d.mdd_id.nunique(),exact_mdd_rows=int(d.mdd_id.notna().sum()),existing_gbif_duplicates=int(d.duplicate_existing_gbif_id.sum()),possible_africa_duplicates=int(d.africa_possible_duplicate.sum()),strict_candidate_rows=int(d.candidate_strict.sum()),strict_candidate_species=d.loc[d.candidate_strict.eq(1),'mdd_id'].nunique(),precision=d.precision_status.value_counts().to_dict(),vertical_frame_rows=new_frame[0],vertical_landscapes=new_frame[1],new_paired_forests=0)
(out.parent/'result_v12.json').write_text(json.dumps(result,indent=2)+'\n')
coverage.to_csv(out.parent/'gbif_country_coverage_v12.csv',index=False)
print(json.dumps(result,indent=2))
