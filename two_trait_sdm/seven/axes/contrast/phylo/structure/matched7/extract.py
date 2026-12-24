import pandas as pd,numpy as np,sys
from pathlib import Path
a=pd.read_csv('shots.csv.gz')
rows=[]
for s in pd.read_csv('sites.csv').itertuples():
 h=a[a.f==s.forest].merge(pd.read_csv(Path(sys.argv[1])/(s.forest+'.csv.gz')).drop_duplicates('shot_number'),on='shot_number',validate='one_to_one')
 x=(h.longitude-s.lon)*np.cos(np.deg2rad(s.lat))*111.2;y=(h.latitude-s.lat)*111.2
 h['block']=pd.factorize(pd.MultiIndex.from_arrays([np.floor(x*2),np.floor(y*2)]))[0]
 for n in [6,7]:
  p=h[['pavd_z_'+str(i) for i in range(1,7)]+(['d30'] if n==7 else [])].values
  h['gap'+str(n)]=(np.minimum(np.maximum.accumulate(p,1),np.maximum.accumulate(p[:,::-1],1)[:,::-1])-p).max(1)/p.max(1)
 rows.append(h[['f','shot_number','gap6','gap7','block']])
b=pd.concat(rows)
assert len(b)==len(a)==18453
assert np.allclose(b.groupby('f')[['gap6','gap7']].mean(),pd.read_csv('profiles.csv').query("scenario=='primary'").set_index('f').sort_index()[['gap6','gap7']])
b.to_csv('troughs.csv.gz',index=False,compression={'method':'gzip','mtime':0})
