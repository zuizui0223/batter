from pathlib import Path
import urllib.request,urllib.parse,json,pandas as pd,concurrent.futures
P=Path(__file__).parent
k=pd.read_csv(P.parent/'macro_resource_sdm_v2/prey_candidates.csv').query("order=='Lepidoptera'").taxonID.tolist()
p=[('limit',0),('facet','datasetKey'),('facetLimit',30),('year','2010,2019'),('country','FI'),('hasCoordinate','true'),('hasGeospatialIssue','false'),('occurrenceStatus','PRESENT')]+[('taxonKey',int(x)) for x in k]
url='https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(p)
with urllib.request.urlopen(url,timeout=45) as r:j=json.load(r)
def get(x):
 try:
  with urllib.request.urlopen('https://api.gbif.org/v1/dataset/'+x['name'],timeout=20) as r:s=json.load(r)
  return {'datasetKey':x['name'],'records':x['count'],'title':s.get('title'),'doi':s.get('doi'),'license':s.get('license')}
 except Exception as e:return {'datasetKey':x['name'],'records':x['count'],'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:out=list(ex.map(get,j['facets'][0]['counts'][:15]))
pd.DataFrame(out).to_csv(P/'proxy_dataset_audit.csv',index=False)
