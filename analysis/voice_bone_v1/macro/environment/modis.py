import pandas as pd,numpy as np,urllib.request,json,concurrent.futures,time
from pathlib import Path
def fetch(pair):
 s,product=pair
 band='Npp_500m' if product=='MOD17A3HGF' else 'Percent_Tree_Cover'
 fn=Path(s.f+'.'+product+'.json')
 for r in range(2):
  host=['modis.ornl.gov','modisrest.ornl.gov'][r]
  url=f'https://{host}/rst/api/v1/{product}/subset?latitude={s.lat:.6f}&longitude={s.lon:.6f}&startDate=A2010001&endDate=A2019365&kmAboveBelow=2&kmLeftRight=2&band={band}'
  try:
   if not fn.exists():
    v=json.load(urllib.request.urlopen(urllib.request.Request(url,headers={'Accept':'application/json'}),timeout=70))
    assert v.get('subset')
    fn.write_text(json.dumps(v))
   v=json.loads(fn.read_text())
   x=np.array([a['data'] for a in v['subset']],float)
   years=np.array([int(a['calendar_date'][:4]) for a in v['subset']])
   assert len(years)==10 and (years==np.arange(2010,2020)).all()
   valid=((x>=-30000)&(x<=32700)) if product=='MOD17A3HGF' else ((x>=0)&(x<=100))
   ok=valid.all(0)
   if ok.sum()==0:raise ValueError('zero valid cells')
   z=x[:,ok].mean(1)*float(v.get('scale') or 1)
   print(s.f,product,z.mean(),flush=True)
   return [s.f,product,ok.sum(),len(ok),z.mean(),z[:3].mean()-z[-3:].mean(),*z,v['header']]
  except Exception as err:print(s.f,product,str(err),flush=True)
jobs=[(s,p) for p in ['MOD17A3HGF','MOD44B'] for s in pd.read_csv('locations.csv').itertuples()]
with concurrent.futures.ThreadPoolExecutor(6) as pool:results=list(pool.map(fetch,jobs))
pd.DataFrame([a for a in results if a],columns='f product valid cells mean loss'.split()+list(range(2010,2020))+['url']).to_csv('modis.csv',index=False)
