"""Join by exact integer shot id and verify against frozen six-layer profiles."""
import numpy as np,pandas as pd,sys
from pathlib import Path
base=Path(sys.argv[1])
def trough(p):
 return (np.minimum(np.maximum.accumulate(p,1),np.maximum.accumulate(p[:,::-1],1)[:,::-1])-p).max(1)/p.max(1)
rows=[];audit=[];shots=[]
for s in pd.read_csv('sites.csv').itertuples():
 fn=s.forest+'.csv.gz'
 g=pd.read_csv(base/fn).drop_duplicates('shot_number')
 z=pd.read_csv(fn).drop_duplicates('shot_number')
 assert g.shot_number.dtype.kind in 'iu' and z.shot_number.dtype.kind in 'iu'
 x=(g.longitude-s.lon)*np.cos(np.deg2rad(s.lat))*111.2;y=(g.latitude-s.lat)*111.2
 g['radius']=np.hypot(x,y);g['block']=list(zip(np.floor(x*2),np.floor(y*2)))
 cols=['pavd_z_'+str(i) for i in range(1,7)]
 ok=(g.radius<=5)&(g.l2b_quality_flag_rel3==1)&g.sensitivity.between(.9,1)&g.pgap_theta.between(0,1)&g.rh_99.between(5,90)&g[cols].ge(0).all(axis=1)&(g[cols].sum(axis=1)>0)
 h=g[ok].copy()
 j=z.set_index('shot_number').reindex(h.shot_number)
 for c in ['latitude','longitude','time','pai','sensitivity','rh_99','pgap_theta','l2b_quality_flag_rel3']:
  assert np.allclose(j[c],h[c],rtol=0,atol=1e-6), (s.forest,c)
 h['d30']=j.pavd_z_7.values
 assert h.d30.between(0,5).all()
 shots.append(h[['shot_number','d30']].assign(f=s.forest))
 residual=h.pai-5*(h[cols].sum(axis=1)+h.d30)
 audit.append([s.forest,len(g),len(z),ok.sum(),len(h),(h.d30>0).sum(),h.d30.max(),residual.min(),residual.median()])
 for name,sel in [('primary',h),('grid',h),('near',h[h.radius<=2]),('tall',h[h.rh_99>=20]),('highQ',h[h.sensitivity>=.95]),('early',h[h.time<19723])]:
  if len(sel)<30 or sel.time.nunique()<2:continue
  w=1/sel.groupby('block').shot_number.transform('size').values if name=='grid' else np.ones(len(sel))
  w=w/w.sum()
  p=sel[cols+['d30']].values
  g6=trough(p[:,:6]);g7=trough(p)
  rows.append([s.forest,name,len(sel),*list(w@p),w@g6,w@g7,w@(g7-g6),w@(p[:,-1]>0),w@sel.pai.values])
m=pd.DataFrame(rows,columns='f scenario n d0 d5 d10 d15 d20 d25 d30 gap6 gap7 increment occupied pai'.split())
assert m.query("scenario=='primary'").n.sum()==18453
old=pd.read_csv('../environment.csv').rename(columns={'gap':'gap6'})
u=m.merge(old,on=['f','scenario'],suffixes=('','_old'),validate='one_to_one')
assert len(u)==len(m)==len(old)
for c in 'n d0 d5 d10 d15 d20 d25 gap6'.split():assert np.allclose(u[c],u[c+'_old'])
m.to_csv('profiles.csv',index=False)
pd.DataFrame(audit,columns='f archived fetched eligible matched positive max_d30 min_pai_remainder median_pai_remainder'.split()).to_csv('audit.csv',index=False)
pd.concat(shots).to_csv('shots.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print(m.query("scenario=='primary'")[['f','n','d30','gap6','gap7','occupied']])
