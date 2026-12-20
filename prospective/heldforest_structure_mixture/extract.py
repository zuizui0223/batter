import sys,zipfile,hashlib,pandas as pd,numpy as np
from pathlib import Path
p=Path(sys.argv[1]); assert hashlib.sha256(p.read_bytes()).hexdigest()=='5bafa0a044a72de271d1a52a9633111002f244bc3df88cfc44fcd5bdd9886093'
z=zipfile.ZipFile(p);rows=[]
for s in pd.read_csv(z.open('sites.csv')).itertuples():
 g=pd.read_csv(z.open(s.forest+'.csv.gz'),compression='gzip').drop_duplicates('shot_number')
 d=111.2*np.hypot(g.latitude-s.lat,(g.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 cols=['pavd_z_'+str(i) for i in range(1,7)]; v=g[cols]
 ok=(d<=5)&(g.l2b_quality_flag_rel3==1)&g.sensitivity.between(.9,1)&g.pgap_theta.between(0,1)&g.rh_99.between(5,90)&v.ge(0).all(axis=1)&(v.sum(axis=1)>0)&np.isfinite(g.pai)&(g.pai>=0)
 h=g[ok].copy()
 if len(h)<30 or h.time.nunique()<2:continue
 u=h[cols].to_numpy();u=u/u.sum(1)[:,None]
 gap=(np.minimum(np.maximum.accumulate(u,1),np.maximum.accumulate(u[:,::-1],1)[:,::-1])-u).max(1)/u.max(1)
 block=h.groupby([np.floor((h.latitude-s.lat)*222.4),np.floor((h.longitude-s.lon)*222.4*np.cos(np.deg2rad(s.lat)))])
 for tag,w in [('shot',np.ones(len(h))),('grid',1/block.shot_number.transform('size').to_numpy())]:
  w=w/w.sum();rows.append(dict(forest=s.forest,aggregation=tag,shots=len(h),days=h.time.nunique(),blocks=block.ngroups,canopy=w@h.rh_99,gap=w@gap,density=w@h.pai,pgap=w@h.pgap_theta))
pd.DataFrame(rows).to_csv(sys.argv[2],index=False)
