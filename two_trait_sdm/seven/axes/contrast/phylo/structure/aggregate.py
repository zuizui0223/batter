"""Optional reconstruction from the archived footprint bundle."""
import numpy as np,pandas as pd,sys
from pathlib import Path
root=Path(sys.argv[1]);out=[]
for s in pd.read_csv(root/'sites.csv').itertuples():
 g=pd.read_csv(root/(s.forest+'.csv.gz')).drop_duplicates('shot_number')
 x=(g.longitude-s.lon)*np.cos(np.deg2rad(s.lat))*111.2;y=(g.latitude-s.lat)*111.2
 g['radius']=np.hypot(x,y)
 g['block']=list(zip(np.floor(x*2),np.floor(y*2)))
 cols=['pavd_z_'+str(i) for i in range(1,7)]
 ok=(g.l2b_quality_flag_rel3==1)&g.sensitivity.between(.9,1)&g.pgap_theta.between(0,1)&g.rh_99.between(5,90)&g[cols].ge(0).all(axis=1)&(g[cols].sum(axis=1)>0)
 for name,r,sel in [('primary',5,ok),('grid',5,ok),('near',2,ok),('tall',5,ok&(g.rh_99>=20)),('highQ',5,ok&(g.sensitivity>=.95)),('early',5,ok&(g.time<19723))]:
  h=g[sel&(g.radius<=r)]
  if len(h)<30 or h.time.nunique()<2:continue
  w=1/h.groupby('block').shot_number.transform('size').values if name=='grid' else np.ones(len(h))
  w=w/w.sum()
  p=h[cols].values;u=p/p.sum(1)[:,None]
  v=np.minimum(np.maximum.accumulate(u,1),np.maximum.accumulate(u[:,::-1],1)[:,::-1])-u
  gap=w@(v.max(1)/u.max(1))
  hetero=np.sqrt(w@((u-w@u)**2).sum(1)/(1 if name=='grid' else 1-1/len(w)))
  a=w@p;cent=a@np.arange(2.5,30,5)/a.sum()
  out.append([s.forest,name,len(h),h.time.nunique(),*a,gap,hetero,cent,w@h.pgap_theta.values,5*a.sum(),w@u[:,:2].sum(1)])
m=pd.DataFrame(out,columns='f scenario n days d0 d5 d10 d15 d20 d25 gap heterogeneity centroid pgap total_density low_share'.split())
old=pd.read_csv(root/'results/metrics.csv').rename(columns={'forest':'f'})
z=m.merge(old,on=['f','scenario'],suffixes=('','_old'))
for k in ['gap','heterogeneity','pgap','n']:assert np.allclose(z[k],z[k+'_old'])
assert m.query("scenario=='primary'").n.sum()==18453
m.to_csv('environment.csv',index=False)
print(m.groupby('scenario').n.agg(['size','sum']))

