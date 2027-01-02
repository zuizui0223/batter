"""Pass BatAtlas05_repro.zip as argv[1]. Store aggregate inputs only."""
from scipy.stats import wasserstein_distance
import sys,zipfile,hashlib,io
import pandas as pd,numpy as np
with zipfile.ZipFile(sys.argv[1]) as z:
 data=z.read('footprints.csv.gz')
 assert hashlib.sha256(data).hexdigest()=='ddbdb8e39f41435878d298ac2f5ef5a7fd5b7eac17d0ae692c9b23dff31ec1b3'
 d=pd.read_csv(io.BytesIO(data),compression='gzip',dtype={'shot':str})
 b=pd.read_csv(z.open('held.csv'),usecols=['forest','method','bat','guild','upper_share','mass','voice_low','short','ratio'])
 P=pd.read_csv(z.open('phy.csv'),index_col=0)
assert len(d)==d.shot.nunique()==15588 and set(d.forest)==set(b.forest)
assert not b.duplicated(['forest','method','bat']).any() and b.upper_share.between(0,1).all()
b['duration_ms']=np.exp(-b.short)/.1715
b['overlap']=343*b.duration_ms/2000
assert np.allclose(b.overlap,np.exp(-b.short))
b.drop(columns='short').to_csv('bats.csv',index=False)
P.to_csv('phy.csv')
rows=[]
for f,h in d.groupby('forest'):
 a=h.filter(regex='^pavd_z_[1-6]$').to_numpy().reshape(-1,2,3)
 assert np.isfinite(a).all() and (a>=0).all()
 rec=dict(forest=f,shots=len(h),days=h.date.nunique())
 def save(k,x):
  rec["wd_"+k]=wasserstein_distance(x[:,0],x[:,1])
  lo,hi=x.mean(0); rec[k+'_lo']=lo;rec[k+'_hi']=hi;rec[k]=hi-lo
 save('density',a.mean(2))
 for c in [.05,.1,.15]:
  l=a<c;r=np.zeros(l.shape[:2]);mx=r.copy()
  for j in range(3):
   r=(r+1)*l[:,:,j];mx=np.maximum(mx,r)
  tag=str(round(c*100))
  save('run'+tag,5*mx)
  save('open'+tag,l.mean(2))
  # Exact conditional expectation after permuting three bins. Only k=2 can fragment.
  k=l.sum(2);save('order'+tag,5*(mx-k+(k==2)/3))
 rows.append(rec)
pd.DataFrame(rows).to_csv('profiles.csv',index=False)
