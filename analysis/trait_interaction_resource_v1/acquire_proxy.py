"""Paired live GBIF queries; subtract Nocturna exactly to avoid source overlap."""
from pathlib import Path
import urllib.parse,urllib.request,hashlib,json,time,concurrent.futures,gzip
from datetime import datetime,timezone
import pandas as pd
P=Path(__file__).parent;ROOT=P.parents[1];V2=P.parent/'macro_resource_sdm_v2'
C=ROOT.parent/'artifacts/interaction_v1/gbif';C.mkdir(parents=True,exist_ok=True)
keys=sorted(pd.read_csv(V2/'prey_candidates.csv').query("order=='Lepidoptera'").taxonID.astype(int).tolist())
assert len(keys)==100
cells=pd.read_csv(P/'catch_cells.csv').query('eligible==True').cell.tolist()
dataset='8fd3f044-b7f5-4ff0-9d78-9b1881f4942f'
base=[('limit',0),('facet','speciesKey'),('facetLimit',200),('year','2010,2019'),('country','FI'),('hasCoordinate','true'),('hasGeospatialIssue','false'),('occurrenceStatus','PRESENT')]+[('taxonKey',k) for k in keys]
def get(cell,source):
 x,y=map(int,cell.split('_'));g=f'POLYGON(({x} {y},{x+1} {y},{x+1} {y+1},{x} {y+1},{x} {y}))'
 params=base+[('geometry',g)]+([('datasetKey',dataset)] if source else [])
 url='https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(params)
 sig=hashlib.sha256(url.encode()).hexdigest();f=C/f'{cell}_{source}.json'
 if f.exists():
  j=json.loads(f.read_text())
  if j.get('signature')==sig and j.get('ok'):return j
 for i in range(3):
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'BatVertical academic standardized catch comparison'}),timeout=45) as r:j=json.load(r)
   counts={int(k['name']):int(k['count']) for k in j['facets'][0]['counts']}
   assert j['facets'][0]['field']=='SPECIES_KEY' and not(set(counts)-set(keys));assert sum(counts.values())==j['count']
   out={'ok':True,'cell':cell,'source_only':source,'signature':sig,'url':url,'retrieved_utc':datetime.now(timezone.utc).isoformat(),'total':j['count'],'counts':counts}
   f.write_text(json.dumps(out));time.sleep(.25);return out
  except Exception as e:err=str(e)[:500];time.sleep(1.5*(i+1))
 return {'ok':False,'cell':cell,'source_only':source,'signature':sig,'error':err}
rs=[]
if __name__=='__main__':
 # First gate before parallel retrieval.
 for src in [False,True]:
  r=get(cells[0],src);print({k:v for k,v in r.items() if k not in ['counts','url']},flush=True);rs.append(r)
 if not all(r['ok'] for r in rs):raise SystemExit('initial query failed')
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
  fs=[ex.submit(get,c,s) for c in cells[1:] for s in [False,True]]
  for f in concurrent.futures.as_completed(fs):
   rs.append(f.result())
   if len(rs)%10==0:print('queries',len(rs),'success',sum(x['ok'] for x in rs),flush=True)
 out=[]
 with gzip.GzipFile(P/'proxy_query_receipts.jsonl.gz',mode='wb',mtime=0) as f:
  for r in sorted(rs,key=lambda x:(x['cell'],x['source_only'])):f.write((json.dumps(r,sort_keys=True)+'\n').encode())
 jj={(r['cell'],r['source_only']):r for r in rs if r['ok']};excluded=[]
 for c in cells:
  if (c,False) not in jj or (c,True) not in jj:excluded.append([c,'failed_query']);continue
  a=jj[c,False]['counts'];b=jj[c,True]['counts'];g=lambda d,k:d.get(str(k),d.get(k,0))
  if any(g(b,k)>g(a,k) for k in keys):excluded.append([c,'source_gt_total']);continue
  for k in keys:out.append([c,k,g(a,k),g(b,k),g(a,k)-g(b,k)])
 pd.DataFrame(out,columns=['cell','taxonID','total_records','nocturna_records','independent_records']).to_csv(P/'proxy_cell_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 pd.DataFrame(excluded,columns=['cell','reason']).to_csv(P/'proxy_exclusions.csv',index=False)
 print('complete',len(out)//len(keys),'cells,',len(excluded),'excluded',flush=True)
