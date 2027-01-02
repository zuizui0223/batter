import pandas as pd,numpy as np,sys
from pathlib import Path
from scipy.special import entr
base=Path(sys.argv[1])
out=[]
for s in pd.read_csv(base/'gedi_profiles.csv').query("support=='5km'").itertuples():
 if not (base/'raw'/(s.forest+'.csv.gz')).exists():continue
 d=pd.read_csv(base/'raw'/(s.forest+'.csv.gz'),dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 c=['pavd_z_'+str(i) for i in range(1,7)]
 p=d[c]
 ok=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(p).all(axis=1)&p.ge(0).all(axis=1)&p.sum(axis=1).gt(0)
 for radius in [5,2]:
  h=d[ok&(dist<=radius)]
  if len(h)<30 or h.time.nunique()<2:continue
  v=h[c].values;u=v/v.sum(1)[:,None]
  alpha=entr(u).sum(1).mean();gamma=entr(u.mean(0)).sum()
  out.append(dict(cluster=s.forest,radius=radius,shots=len(h),spread=np.sqrt(u.var(0,ddof=1).sum()),centroid_sd=np.std(u@np.arange(2.5,30,5)),layers=np.exp(alpha),mosaic=np.exp(gamma-alpha),height=h.rh_99.mean(),gap=h.pgap_theta.mean(),middle=v[:,2:4].mean()))
pd.DataFrame(out).to_csv('canopy.csv',index=False)
