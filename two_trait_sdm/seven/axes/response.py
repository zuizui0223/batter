"""Sensitivity and double-forest prediction targeted to changes in relative allocation."""
from predict import frame,out,layer
from scipy.linalg import null_space
import numpy as np,pandas as pd,itertools
def sample(d):
 while True:
  n=len(d)
  d=d[d.groupby('key').f.transform('nunique')>=2]
  d=d[d.groupby(['f','p']).key.transform('size')>=2]
  if len(d)==n:return d.copy()
def fit(a,rho,axis,exact=False):
 d=sample(a)
 sp=d.drop_duplicates('key')
 T=(d[['digit','band']]-sp[['digit','band']].mean())/sp[['digit','band']].std()
 c=d.drop_duplicates('f').C
 E=(d.C-c.mean())/c.std()
 X=T.mul(E,axis=0).values
 n=d.total.values;r=d.r.values;u=np.round(d.q.values*r*n/(1-d.q.values+d.q.values*r))
 y=np.log((u+.5)/(n-u+.5)/r)
 w=1/np.sqrt((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*max(0,rho)))
 if rho==-1:w=np.ones(len(y));y=d.q.values
 N=pd.get_dummies(pd.DataFrame(dict(key=d.key,panel=d.f+'|'+d.p)),dtype=float).values
 X=X[:,axis]
 A=np.column_stack([N,X])
 b=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0][-len(axis):]
 assert np.linalg.matrix_rank(A)==np.linalg.matrix_rank(N)+len(axis)
 if exact:
  # Wild restricted residuals by forest. Project bandwidth interaction off nuisance design.
  Z=A[:,:-1]*w[:,None];Q=null_space(Z.T).T
  R=Q.T@Q
  x=R@(X[:,-1]*w);z=R@(y*w)
  F=pd.get_dummies(d.f,dtype=float).values
  H=(x*z)@F
  signs=np.array(list(itertools.product([-1,1],repeat=len(H))))
  tail=(abs(signs@H)>=abs(H.sum())-1e-10).mean()
  return b[-1],tail
 coef=np.zeros(2);coef[axis]=b
 return coef/(sp[['digit','band']].std().values*c.std())
rows=[];sens=[]
for case in ['main','phyllo','omit','n10']:
 d=frame(case)
 d['C']=layer.center(d[layer.P].values)
 for rho in [.02,-1]:
  for col in ['f','key']:
   for key in sample(d)[col].unique():
    sens.append([case,rho,col,key,*fit(d[d[col]!=key],rho,[0,1],True)])
  sens.append([case,rho,'all','all',*fit(d,rho,[0,1],True)])
  for f,g in itertools.combinations(sorted(d.f.unique()),2):
   keep=d.f.isin([f,g])
   b=d[keep].copy()
   if len(set(b[b.f==f].key)&set(b[b.f==g].key))<2:continue
   a=d[~keep]
   for name,axis in [('band',[1]),('digit',[0]),('both',[0,1])]:
    coef=fit(a,rho,axis)
    b['pred']=b.C*(b[['digit','band']].values@coef)
    n=b.total;r=b.r;u=np.round(b.q*r*n/(1-b.q+b.q*r))
    b['value']=b.q if rho==-1 else np.log((u+.5)/(n-u+.5)/r)
    for p,v in b[b.f==f].groupby('p'):
     for o,h in b[b.f==g].groupby('p'):
      j=v.merge(h,on='key',suffixes=['1','2'])
      if len(j)<2:continue
      i,k=np.triu_indices(len(j),1)
      def shift(s):
       u=(j[s+'2']-j[s+'1']).values
       return u[i]-u[k]
      y=shift('value');est=shift('pred')
      valid=abs(y)>1e-9
      hit=np.where(abs(est)<1e-9,.5,est*y>0)
      rows.append([case,rho,f,g,p,o,name,len(y),*coef,abs(y).mean(),abs(y-est).mean(),abs(est).mean(),hit[valid].mean() if valid.any() else np.nan])
s=pd.DataFrame(sens,columns='case rho drop label band_beta sign_tail'.split())
s.to_csv(out/'influence.csv',index=False)
v=pd.DataFrame(rows,columns='case rho f g panel1 panel2 model n digit_raw band_raw observed error fitted direction'.split())
t=v.groupby(['case','rho','model','f','g']).mean(numeric_only=True)
t.to_csv(out/'contrast_edges.csv')
t=t.reset_index()
scores=[]
for k,r in t.groupby(['case','rho','model']):
 diff=r.observed-r.error
 loo=[diff[(r.f!=x)&(r.g!=x)].mean() for x in set(r.f)|set(r.g)]
 scores.append([*k,len(r),r.observed.mean(),r.error.mean(),r.fitted.mean(),r.direction.mean(),diff.mean(),min(loo),max(loo)])
pd.DataFrame(scores,columns='case rho model edges observed error fitted direction gain delete_min delete_max'.split()).to_csv(out/'response.csv',index=False)
print(s.query("drop=='all'"))
print(s.groupby(['case','rho']).band_beta.agg(['min','max']))

