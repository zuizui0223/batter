import pandas as pd,numpy as np,urllib.request,json,concurrent.futures,time
from pathlib import Path
def fetch(s):
 fn=Path(s.f+'.power.json')
 url=f'https://power.larc.nasa.gov/api/temporal/climatology/point?parameters=T2M,PRECTOTCORR&community=AG&longitude={s.lon:.5f}&latitude={s.lat:.5f}&format=JSON'
 for r in range(3):
  try:
   if not fn.exists():
    v=json.load(urllib.request.urlopen(url,timeout=45));fn.write_text(json.dumps(v))
   v=json.loads(fn.read_text())
   a=v['properties']['parameter'];m=a['PRECTOTCORR'];rain=[val for key,val in m.items() if key!='ANN']
   assert min(rain)>=0 and len(rain)==12
   return [s.f,a['T2M']['ANN'],m['ANN'],np.std(rain)/np.mean(rain),v['header']['range'],url]
  except Exception as err:print(s.f,str(err),flush=True);time.sleep(1+r)
with concurrent.futures.ThreadPoolExecutor(4) as pool:results=list(pool.map(fetch,pd.read_csv('locations.csv').itertuples()))
pd.DataFrame([a for a in results if a],columns='f temperature rain rainCV period url'.split()).to_csv('power.csv',index=False)
