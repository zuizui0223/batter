import pandas as pd,numpy as np
from pathlib import Path
sites=pd.read_csv('gedi_profiles.csv').query("support=='5km'")
Q=pd.read_csv('comparison.csv')
rows=[]
for s in sites.itertuples():
 f=Path('raw')/(s.forest+'.csv.gz')
 if not f.exists() or s.forest not in set(Q.cluster):continue
 d=pd.read_csv(f,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 c=['pavd_z_'+str(i) for i in range(1,7)]
 p=d[c]
 ok=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(p).all(axis=1)&p.ge(0).all(axis=1)&p.sum(axis=1).gt(0)
 for radius in [5,2]:
  h=d[ok&(dist<=radius)]
  if len(h)<30 or h.time.nunique()<2:continue
  v=h[c].values
  u=v/v.sum(1)[:,None]
  valid=h.rh_99.values[:,None]>=np.arange(5,31,5)
  r=dict(f=s.forest,radius=radius,shots=len(h),days=h.time.nunique(),hetero=np.sqrt(u.var(0,ddof=1).sum()),height=h.rh_99.mean(),middle=v[:,2:4].mean())
  for cutoff in [.05,.1,.15]:
   low=(v<cutoff)&valid
   num=low.sum(1)
   lengths=np.zeros_like(v)
   for j in range(6):lengths[:,j]=low[:,j]*(1+(lengths[:,j-1] if j else 0))
   longest=lengths.max(1)
   suffix=str(round(cutoff*100))
   r['run'+suffix]=5*longest.mean()
   r['amount'+suffix]=5*num.mean()
   r['frag'+suffix]=(num>longest).mean()
   r['short'+suffix]=5*longest[num>0].mean() if num.max() else np.nan
   r['q90_'+suffix]=np.quantile(5*longest,.9)
  vv=np.where(valid,v,np.inf);ix=np.argsort(vv,axis=1);sv=np.sort(vv,axis=1);N=valid.sum(1)
  a=(N>=4)&(sv[:,1]<sv[:,2]);r["adj_n"]=a.sum()
  r["adj"]=((abs(ix[a,0]-ix[a,1])==1)*1.-2/N[a]).mean() if a.sum()>=30 else np.nan
  rows.append(r)
o=pd.DataFrame(rows)
o.to_csv('profiles.csv',index=False)
print(o.query("radius==5")[['f','shots','run10','frag10','hetero','height']].round(3))
print(o.query("radius==5").shots.sum())
