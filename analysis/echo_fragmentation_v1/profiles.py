import numpy as np,pandas as pd,sys,hashlib,itertools
from pathlib import Path
def runs(x):
 r=m=np.zeros(len(x),int)
 for col in x.T:
  r=(r+1)*col;m=np.maximum(r,m)
 return 5*m
def stats(q,cut):
 n=q.shape[1]
 x=q<cut
 pats=np.array(list(itertools.product([0,1],repeat=n)))
 count=pats.sum(1);lens=runs(pats)
 null=np.array([lens[count==j].mean() for j in range(n+1)])
 L=runs(x);k=x.sum(1)
 return dict(barrier=np.maximum(0,q[:,1:-1]-np.maximum(q[:,:-2],q[:,2:])).mean(1),run=L,amount=k*5,frag=null[k]-L,split=(L<5*k)*1.,step=np.abs(np.diff(q,axis=1)).mean(1),sd=q.std(1),density=q.mean(1))
assert list(runs(np.array([[1,0,1],[0,1,1],[0,0,0]])))==[5,10,0]
out=[]
for s in pd.read_csv('../echo_layers_v1/candidates.csv').itertuples():
 f=Path(sys.argv[1] if len(sys.argv)>1 else '.')/(s.forest+'.csv.gz')
 sha=hashlib.sha256(f.read_bytes()).hexdigest()
 d=pd.read_csv(f,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 p=d[['pavd_z_'+str(i) for i in range(1,8)]]
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 ok=(d.l2b_quality_flag_rel3==1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&p.notna().all(axis=1)&p.ge(0).all(axis=1)&(p.sum(axis=1)>0)&(dist<=5)
 for label,h,n,cut in [('main',3,3,.05),('ten',3,3,.10),('fifteen',3,3,.15),('near',3,3,.05),('days',3,3,.05),('hq',3,3,.05),('overlap',1,3,.05),('wide',3,4,.05),('mid',2,3,.05)]:
  k=ok&(d.rh_99>=5*(h+n))
  if label=='near':k &= dist<=2
  if label=='hq':k &= d.sensitivity>=.95
  a=p.loc[k].to_numpy(float)
  lo=stats(a[:,:n],cut);hi=stats(a[:,h:h+n],cut)
  m=pd.DataFrame({**{'lo_'+j:lo[j] for j in lo},**{'hi_'+j:hi[j] for j in hi}})
  g=m.groupby(d.loc[k,'time'].values).mean()
  mu=(g if label=='days' else m).mean()
  out.append(dict(forest=s.forest,label=label,shots=len(m),days=len(g),valid=len(m)>=30 and len(g)>=2,**mu.to_dict(),**{j:mu['hi_'+j]-mu['lo_'+j] for j in lo},sha256=sha))
pd.DataFrame(out).to_csv('profiles.csv',index=False)
