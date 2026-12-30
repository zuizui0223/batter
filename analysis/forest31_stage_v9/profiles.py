from pathlib import Path
import pandas as pd,numpy as np,hashlib
rows=[];days=[]
for s in pd.read_csv('candidates.csv').itertuples():
 path=Path(s.forest+'.csv.gz')
 if not path.exists():continue
 d=pd.read_csv(path,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 h=hashlib.sha256(path.read_bytes()).hexdigest()
 p=d[['pavd_z_'+str(i) for i in range(1,8)]]
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 ok=(d.l2b_quality_flag_rel3==1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&p.notna().all(axis=1)&p.ge(0).all(axis=1)&(p.sum(axis=1)>0)
 d['low']=p.iloc[:,:2].mean(axis=1);d['mid']=p.iloc[:,2:4].mean(axis=1);d['high']=p.iloc[:,4:].mean(axis=1)
 d['contrast']=d.high-d.low
 cols=['rh_99','pgap_theta','low','mid','high','contrast']+list(p)
 for lab,mask in [('primary',ok&(dist<=5)),('near',ok&(dist<=2)),('highQ',ok&(dist<=5)&(d.sensitivity>=.95)),('tall',ok&(dist<=5)&(d.rh_99>=20)),('day_equal',ok&(dist<=5))]:
  z=d[mask];g=z.groupby('time')[cols].mean()
  if lab=='primary':days.append(g.assign(forest=s.forest,n=z.groupby('time').size()))
  rows.append(dict(forest=s.forest,support=lab,shots=len(z),days=len(g),eligible=len(z)>=30 and len(g)>=2,**(g if lab=='day_equal' else z)[cols].mean().to_dict(),raw_hash=h))
env=pd.DataFrame(rows);env.to_csv('profiles.csv',index=False);pd.concat(days).to_csv('day.csv')
print(env.query("support=='primary'").iloc[:,:11].round(4).to_string(index=False))
