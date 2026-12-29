from pathlib import Path
from datetime import datetime,timezone
import urllib.request,urllib.parse,json,concurrent.futures,time
import pandas as pd
P=Path(__file__).parent;V=P.parent/'macro_resource_sdm_v2'
keys=sorted(pd.read_csv(V/'prey_candidates.csv').taxonID.astype(int).tolist())
countries={'Finland':'FI','France':'FR','Germany':'DE','Italy':'IT','Latvia':'LV','Portugal':'PT','Spain':'ES','Sweden':'SE','UK':'GB'}
def get(c,code):
 params=[('limit',0),('facet','speciesKey'),('facetLimit',200),('year','2010,2019'),('country',code),('hasCoordinate','true'),('hasGeospatialIssue','false'),('occurrenceStatus','PRESENT')]+[('taxonKey',k) for k in keys]
 url='https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(params)
 for i in range(3):
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'BatVertical academic regional resource comparison'}),timeout=45) as r:j=json.load(r)
   counts={int(k['name']):int(k['count']) for k in j['facets'][0]['counts']}
   assert j['facets'][0]['field']=='SPECIES_KEY' and not(set(counts)-set(keys)) and sum(counts.values())==j['count']
   return {'country':c,'code':code,'url':url,'counts':counts,'total':j['count'],'retrieved_utc':datetime.now(timezone.utc).isoformat()}
  except Exception as e:err=str(e);time.sleep(i+1)
 raise RuntimeError((c,err))
with concurrent.futures.ThreadPoolExecutor(4) as pool:
 rs=list(pool.map(lambda x:get(*x),countries.items()))
(P/'country_receipts.json').write_text(json.dumps(rs,separators=(',',':')))
out=[]
for r in rs:
 print(r['country'],r['total'],len(r['counts']),flush=True)
 for k in keys:out.append([r['country'],k,r['counts'].get(k,0)])
pd.DataFrame(out,columns=['country','taxonID','records']).to_csv(P/'country_counts.csv',index=False)
