from pathlib import Path
import pandas as pd,numpy as np,requests,zipfile,json,time,concurrent.futures,hashlib,sys,gzip
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).parent
RAW=ROOT.parent/'artifacts/macro_resource_sdm_v1'
RAW.mkdir(parents=True,exist_ok=True)
CACHE=RAW/'gbif';CACHE.mkdir(exist_ok=True)
p=pd.read_csv(ROOT/'database/tables/occurrences.csv.gz',low_memory=False)
d=p[(p.dataset=='GBIF, Europe')&p.year.between(2010,2025)&p.lon.between(-12,32,inclusive='left')&p.lat.between(34,72,inclusive='left')&(p.uncertainty_m.fillna(0)<=50000)].copy()
d['x']=(np.floor(d.lon/2)*2).astype(int);d['y']=(np.floor(d.lat/2)*2).astype(int)
g=d.groupby(['x','y']).size().rename('bat_records').reset_index();g=g[g.bat_records>=10].sort_values(['y','x']).reset_index(drop=True)
g['cell']=g.x.astype(str)+'_'+g.y.astype(str)
d=d.merge(g,on=['x','y'])
g.to_csv(OUT/'cells.csv',index=False)
d.groupby(['cell','accepted_key']).size().rename('records').reset_index().to_csv(OUT/'bat_cell_records.csv',index=False)
m=pd.read_csv(ROOT/'analysis/prey_functional_traits_v1/matched_prey_audit.csv.gz')
m=m[(m.trait_source=='logghe')&~m.order_conflict.astype(bool)].copy()
logghe=ROOT.parent/'artifacts/prey_traits_v1/logghe_dwca.zip'
if not logghe.exists():
 logghe.parent.mkdir(parents=True,exist_ok=True)
 r=requests.get('https://ipt.biodiversity.be/archive.do?r=arthropod-trait-dataset',timeout=120);r.raise_for_status();logghe.write_bytes(r.content)
assert hashlib.file_digest(open(logghe,'rb'),'sha256').hexdigest()=='ffc505f8f642925a3323ce28228178d36a1e9d4aab24b55298d674a1d9f8873d', 'Logghe source changed; audit before replay'
with zipfile.ZipFile(logghe) as z:
 t=pd.read_csv(z.open('taxon.txt'),sep='\t')
t['prey']=t.scientificName.str.extract(r'^([A-Z][a-z-]+ [a-z][a-z-]+)')[0].str.lower()
t=t[t.prey.isin(m.prey)].drop_duplicates('prey',keep=False)
traits=m[['prey','order','size_center','forest_center','dispersal_center']].drop_duplicates('prey')
t=t[['prey','taxonID','scientificName']].merge(traits,on='prey',validate='one_to_one')
assert t.taxonID.is_unique and len(t)>100
t.to_csv(OUT/'prey_candidates.csv',index=False)
m=m.merge(t[['prey','taxonID']],on='prey');m[['accepted_key','study','country','prey','taxonID','order']].drop_duplicates().to_csv(OUT/'diet_links.csv',index=False)
keys=sorted(map(int,t.taxonID))
base=[('limit',0),('facet','speciesKey'),('facetLimit',300),('year','2010,2025'),('hasCoordinate','true'),('hasGeospatialIssue','false'),('occurrenceStatus','PRESENT')]+[('taxonKey',k) for k in keys]
def query(row):
 x,y,cell=int(row.x),int(row.y),row.cell
 # open boundary is immaterial for GBIF counts except exact boundary locations, audit this limitation
 geom=f'POLYGON(({x} {y},{x+2} {y},{x+2} {y+2},{x} {y+2},{x} {y}))'
 params=base+[('geometry',geom)]
 signature=hashlib.sha256(json.dumps(params).encode()).hexdigest()
 fn=CACHE/f'{cell}.json'
 if fn.exists():
  j=json.loads(fn.read_text())
  if j.get('signature')==signature and j.get('ok'):return j
 for attempt in range(3):
  try:
   r=requests.get('https://api.gbif.org/v1/occurrence/search',params=params,timeout=45,headers={'User-Agent':'BatVertical academic macroecology reproducibility analysis'})
   r.raise_for_status(); api=r.json()
   assert len(api['facets'])==1 and api['facets'][0]['field']=='SPECIES_KEY'
   counts={int(f['name']):int(f['count']) for f in api['facets'][0]['counts']}
   assert not (set(counts)-set(keys)), ('unexpected speciesKey',set(counts)-set(keys))
   # taxonKey may contain descendants but accepted species facets must account for all records
   assert sum(counts.values())==api['count'], ('facet mismatch',sum(counts.values()),api['count'])
   j={'ok':True,'cell':cell,'signature':signature,'retrieved_utc':datetime.now(timezone.utc).isoformat(),'url':r.url,'total':api['count'],'counts':counts}
   fn.write_text(json.dumps(j));time.sleep(.2);return j
  except Exception as e:
   error=str(e)[:500];time.sleep(1.5*(attempt+1))
 return {'ok':False,'cell':cell,'error':error,'signature':signature}
def climate():
 url='https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip'
 fn=RAW/'wc2.1_10m_bio.zip'
 if not fn.exists():
  with requests.get(url,timeout=120,stream=True) as r:
   r.raise_for_status()
   with open(str(fn)+'.part','wb') as f:
    for b in r.iter_content(1024*1024):f.write(b)
  Path(str(fn)+'.part').rename(fn)
 with zipfile.ZipFile(fn) as z:
  import rasterio
  from rasterio.io import MemoryFile
  from rasterio.windows import from_bounds
  for bio in [1,4,5,6,12,15]:
   with MemoryFile(z.read(f'wc2.1_10m_bio_{bio}.tif')) as mf,mf.open() as ds:
    vals=[]
    for r in g.itertuples():
     a=ds.read(1,window=from_bounds(r.x,r.y,r.x+2,r.y+2,ds.transform).round_offsets().round_lengths(),masked=True)
     vals.append(float(a.mean()) if a.count() else np.nan)
    g[f'bio{bio}']=vals
 g.to_csv(OUT/'climate_cells.csv',index=False)
 (OUT/'climate_receipt.json').write_text(json.dumps({'url':url,'sha256':hashlib.file_digest(open(fn,'rb'),'sha256').hexdigest(),'normals':'1970-2000','resolution':'10 arcmin','variables':[1,4,5,6,12,15]},indent=2))
 print('climate complete',len(g),flush=True)
if __name__=='__main__':
 print('cells',len(g),'records',len(d),'species',d.accepted_key.nunique(),'prey',len(t),flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
  cf=ex.submit(climate)
  # single initial gate: no batch unless API schema and taxon keys reconcile
  first=query(next(g.itertuples()))
  print('first', {k:v for k,v in first.items() if k not in ['url','counts']},flush=True)
  if not first['ok']:sys.exit('GBIF initial query failed')
  futures={ex.submit(query,row):row.cell for row in list(g.itertuples())[1:]}
  result=[first]
  for f in concurrent.futures.as_completed(futures):
   result.append(f.result())
   if len(result)%10==0:print('GBIF',len(result),'ok',sum(j['ok'] for j in result),flush=True)
  cf.result()
 result=sorted(result,key=lambda j:j['cell'])
 with gzip.GzipFile(filename=str(OUT/'gbif_cell_receipts.jsonl.gz'),mode='wb',mtime=0) as f:
  for j in result:f.write((json.dumps(j,sort_keys=True)+'\n').encode())
 good=[j for j in result if j['ok']]
 rows=[{'cell':j['cell'],'taxonID':k,'records':j['counts'].get(str(k),j['counts'].get(k,0))} for j in good for k in keys]
 pd.DataFrame(rows).to_csv(OUT/'prey_cell_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 print('complete',len(good),'successful cells; summed cell occurrence counts',sum(j['total'] for j in good),flush=True)
