"""Public GFZ GEDIDB V003 L2B footprints, no credentials; candidate sites only."""
import os,urllib.parse,sys,concurrent.futures as cf
from pathlib import Path
import tiledb as t,numpy as np,pandas as pd
p=urllib.parse.urlparse(os.getenv("HTTPS_PROXY",""))
conf={"vfs.s3.proxy_host":p.hostname,"vfs.s3.proxy_port":str(p.port),"vfs.s3.proxy_scheme":p.scheme} if p.hostname else {}
if os.getenv("SSL_CERT_FILE"):conf["ssl.ca_file"]=conf["vfs.s3.ca_file"]=os.environ["SSL_CERT_FILE"]
t.default_ctx({**conf,'vfs.min_batch_size':'131072','vfs.min_batch_gap':'0','vfs.s3.endpoint_override':'https://s3.gfz.de','vfs.s3.use_virtual_addressing':'false','vfs.s3.no_sign_request':'true','vfs.s3.connect_max_tries':'2','sm.compute_concurrency_level':'4','sm.io_concurrency_level':'8'})
O=Path(__file__).resolve().parent
fields=['shot_number','l2b_quality_flag_rel3','sensitivity','pgap_theta','pai','rh_99']+['pavd_z_'+str(i) for i in range(1,8)]
with t.open('s3://dog-ext--gedidb--gedi-l2-l4-v003/array_uri') as a:
 def get(s):
  path=O/(s.forest+'.csv.gz')
  if path.exists():return
  dlat=3.3/111.2;dlon=dlat/np.cos(np.deg2rad(s.lat))
  print('start',s.forest,flush=True)
  d=pd.DataFrame(a.query(attrs=fields).multi_index[s.lat-dlat:s.lat+dlat,s.lon-dlon:s.lon+dlon,:])
  print(s.forest,len(d),flush=True)
  tmp=path.with_suffix('.tmp')
  d.to_csv(tmp,index=False,compression={'method':'gzip','mtime':0})
  tmp.replace(path)
 with cf.ThreadPoolExecutor(3) as ex:
  futs=[ex.submit(get,s) for s in pd.read_csv(O/'candidates.csv').merge(pd.read_csv(O/'snapshot.csv')).itertuples()]
  for f in cf.as_completed(futs):
   if f.exception():print(str(f.exception())[:160],flush=True)
