"""Sensitivity for effort ratio and profile collinearity."""
from predict import *
from scipy.linalg import null_space
rows=[]
for case in ['main','phyllo','omit','n10']:
 d=frame(case)
 while True:
  n=len(d)
  d=d[d.groupby('key').f.transform('nunique')>=2]
  d=d[d.groupby(['f','p']).key.transform('size')>=2]
  if len(d)==n:break
 s=d.drop_duplicates('key')
 T=((d[layer.T]-s[layer.T].mean())/s[layer.T].std()).values
 p=d[layer.P].values
 C=layer.center(p)
 E=np.c_[C,np.log(d.r.values),p.sum(1),p[:,:2].sum(1)/p.sum(1)]
 ref=E[~d.f.duplicated()]
 E=(E-ref.mean(0))/ref.std(0,ddof=1)
 n=d.total.values;r=d.r.values;u=np.round(n*d.q.values*r/(1-d.q.values+d.q.values*r))
 y=np.log((u+.5)/(n-u+.5)/r)
 w=1/np.sqrt((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*.02))
 N=pd.get_dummies(pd.DataFrame(dict(panel=d.f+'|'+d.p,s=d.key)),dtype=float).values
 Q=null_space((N*w[:,None]).T).T*w
 for k,control in enumerate(['none','effort_ratio','integral','low_fraction']):
  X=E[:,0,None]*T
  if k:X=np.column_stack([X,E[:,k,None]*T])
  b=np.linalg.lstsq(Q@X,Q@y,rcond=None)[0]
  rows.append([case,control,np.corrcoef(ref[:,0],ref[:,k])[0,1],np.linalg.cond(Q@X),*b[:2]])
v=pd.DataFrame(rows,columns='case control correlation condition_number digit_centroid band_centroid'.split())
v.to_csv(out/'controls.csv',index=False);print(v.round(3).to_string(index=False))

