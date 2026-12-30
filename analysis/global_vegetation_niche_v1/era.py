import datetime as dt,concurrent.futures,subprocess,pathlib
url='https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3/'
def get(x):
 p=pathlib.Path('era')/x.replace('/','_')
 if not p.exists():subprocess.call(['curl','-fsSL','--retry','2','--max-time','60',url+x,'-o',str(p)])
fs=['time/.zattrs','latitude/0','longitude/0','time/.zarray']
for v in ['leaf_area_index_high_vegetation','leaf_area_index_low_vegetation','high_vegetation_cover','low_vegetation_cover','land_sea_mask']:
 fs.append(v+'/.zattrs')
 for m in range(1,13 if v.startswith('leaf') else 2):
  fs.append(v+'/'+str((dt.date(2020,m,15)-dt.date(1900,1,1)).days*24)+'.0.0')
with concurrent.futures.ThreadPoolExecutor(5) as ex:list(ex.map(get,fs))
