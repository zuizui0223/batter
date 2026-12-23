import tiledb as t,numpy as np
import os,urllib.parse
p=urllib.parse.urlparse(os.getenv("HTTPS_PROXY",""))
conf={"vfs.s3.proxy_host":p.hostname,"vfs.s3.proxy_port":str(p.port),"vfs.s3.proxy_scheme":p.scheme} if p.hostname else {}
if os.getenv("SSL_CERT_FILE"):conf["ssl.ca_file"]=conf["vfs.s3.ca_file"]=os.environ["SSL_CERT_FILE"]
t.default_ctx({**conf,'vfs.min_batch_size':'131072','vfs.min_batch_gap':'0','vfs.s3.endpoint_override':'https://s3.gfz.de','vfs.s3.use_virtual_addressing':'false','vfs.s3.no_sign_request':'true','vfs.s3.connect_max_tries':'2','sm.compute_concurrency_level':'6','sm.io_concurrency_level':'12'})
a=t.open('s3://dog-ext--gedidb--gedi-l2-l4-v003/array_uri')
import pandas as pd,concurrent.futures as cf
fields=['shot_number','l2b_quality_flag_rel3','sensitivity','pgap_theta','pai','rh_99']+['pavd_z_'+str(i) for i in range(7,8)]
def get(s):
 path=s.forest+'.csv.gz'
 if os.path.exists(path):return
 x,y=s.lat,s.lon
 print('start',s.forest,flush=True)
 data=a.query(attrs=fields).multi_index[x-.056:x+.056,y-.061:y+.061,:]
 df=pd.DataFrame(data)
 print(s.forest,len(df),df.columns.tolist(),flush=True)
 df.to_csv(path,index=False)
with cf.ThreadPoolExecutor(4) as ex:
 list(ex.map(get,pd.read_csv('sites.csv').itertuples()))
