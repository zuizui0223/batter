import datetime as dt,concurrent.futures,subprocess,pathlib,sys
import numpy as np
from numcodecs import Blosc
base='https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3/'
cache=pathlib.Path('cache');cache.mkdir(exist_ok=True)
vs=['2m_temperature','2m_dewpoint_temperature','surface_pressure']
def get(task):
 y,m,h,var=task
 j=(dt.date(y,m,15)-dt.date(1900,1,1)).days*24+h
 p=cache/(var+str(j))
 if p.exists():return
 for i in range(2):
  try:
   raw=subprocess.check_output(['curl','-fsSL','--max-time','40',base+var+'/'+str(j)+'.0.0'],stderr=subprocess.DEVNULL)
   x=np.frombuffer(Blosc().decode(raw),'<f4').reshape(721,1440)
   if np.isfinite(x).all():p.write_bytes(raw);return
  except Exception:pass
 print('failed',task,flush=True)
if __name__=='__main__':
 for y in map(int,sys.argv[1:]):
  with concurrent.futures.ThreadPoolExecutor(8) as ex:list(ex.map(get,[(y,m,h,v) for m in range(1,13) for h in [0,6,12,18] for v in vs]))
  print('done',y,flush=True)
