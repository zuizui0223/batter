from pathlib import Path
import numpy as np,pandas as pd,hashlib,sys
base=pd.read_csv('sites.csv')
zs=[]
cols=['pavd_z_'+str(i) for i in range(1,8)]
keep=set(pd.read_csv('snapshot.csv').Plot_ID)
for s in base.itertuples():
 if s.Plot_ID not in keep:continue
 file=Path(f'p{s.Plot_ID}.csv.gz')
 x=pd.read_csv(file).drop_duplicates('shot_number')
 d=np.hypot(x.latitude-s.Latitude,(x.longitude-s.Longitude)*np.cos(np.radians(s.Latitude)))*111.2
 ok=(d<=3)&(x.l2b_quality_flag_rel3==1)&x.sensitivity.between(.9,1)&x.rh_99.between(0,90)&x.pgap_theta.between(0,1)&(x[cols]>=0).all(axis=1)&(x[cols]<10).all(axis=1)
 v=x[ok].copy()
 v['mid']=v[cols[2:4]].mean(axis=1)
 v['lower']=v[cols[:2]].mean(axis=1)
 v['upper']=v[cols[4:]].mean(axis=1)
 for sel,t in [('all',v),('woody',v[(v.rh_99>=5)&(v[cols].sum(axis=1)>0)]),('tall',v[v.rh_99>=20])]:
  zs.append([s.Plot_ID,sel,len(x),len(t),t.time.nunique(),t.pgap_theta.mean(),t.lower.mean(),t.mid.mean(),t.upper.mean(),t.rh_99.mean(),hashlib.sha256(file.read_bytes()).hexdigest()])
z=pd.DataFrame(zs,columns='Plot_ID filter raw shots days gap lower mid upper height sha256'.split())
z.to_csv('profiles.csv',index=False)
print(z.groupby('filter').agg({'Plot_ID':'size','shots':'sum','raw':'sum','days':'median'}))
print(z.query('filter=="all"').merge(base).groupby('DataSource_ID').agg({'shots':'sum','Plot_ID':'size','cell':'nunique'}))
