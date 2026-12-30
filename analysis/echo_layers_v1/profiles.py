import numpy as np,pandas as pd,sys,hashlib
from pathlib import Path
out=[]
for s in pd.read_csv('candidates.csv').itertuples():
 f=Path(sys.argv[1] if len(sys.argv)>1 else '.')/(s.forest+'.csv.gz')
 sha=hashlib.sha256(f.read_bytes()).hexdigest()
 d=pd.read_csv(f,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 p=d[['pavd_z_'+str(i) for i in range(1,8)]]
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 ok=(d.l2b_quality_flag_rel3==1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&p.notna().all(axis=1)&p.ge(0).all(axis=1)&(p.sum(axis=1)>0)&(dist<=5)
 for label,l,h in [('main',0,3),('near',0,3),('hq',0,3),('days',0,3),('mid',0,2),('high',0,4),('raised',1,3),('low',0,1),('same10',0,2),('same15',0,3),('same20',0,4)]:
  k=ok&(d.rh_99>=5*(h+1))
  if label.startswith('same'):k &= d.rh_99>=25
  if label=='near':k &= dist<=2
  if label=='hq':k &= d.sensitivity>=.95
  a,b=p.loc[k].iloc[:,l],p.loc[k].iloc[:,h]
  m=pd.DataFrame(dict(lower=a,upper=b,D=b-a,G=(a<.05).astype(float)-(b<.05).astype(float),G10=(a<.1).astype(float)-(b<.1).astype(float),gap=d.loc[k,'pgap_theta'],top=d.loc[k,'rh_99']))
  g=m.groupby(d.loc[k,'time']).mean()
  out.append(dict(forest=s.forest,label=label,shots=len(m),days=len(g),valid=len(m)>=30 and len(g)>=2,**(g if label=='days' else m).mean().to_dict(),sha256=sha))
pd.DataFrame(out).to_csv('profiles.csv',index=False)
