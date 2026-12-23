"""Run in seven/ using python axes/contrast/contrast.py."""
import numpy as np,pandas as pd,itertools,sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()/'axes'))
from predict import frame,layer
from scipy.linalg import null_space
from functools import lru_cache
out=Path('axes/contrast')
def prep(case):
 d=frame(case).merge(pd.read_csv(out/'traits.csv'),on='key',validate='many_to_one')
 d['genus']=d.key.str.split('_').str[0]
 d['panel']=d.f+'|'+d.p
 d['narrow']=-d.band
 d['C']=layer.center(d[layer.P].values)
 d['effort']=np.log(d.r)
 d['window']=[np.mean(layer.windows.get(f,(0,10,10,35))[2:]) for f in d.f]
 d['width']=[np.diff(layer.windows.get(f,(0,10,10,35))[2:])[0] for f in d.f]
 return d
def filter_data(d,repeat):
 while True:
  n=len(d)
  if repeat:d=d[d.groupby('key').f.transform('nunique')>=2]
  d=d[d.groupby('panel').key.transform('size')>=2]
  if len(d)==n:return d.copy()
@lru_cache(None)
def signs(n):
 if n<=16:return np.array(list(itertools.product([-1.,1.],repeat=n)))
 return np.random.default_rng(2312).choice([-1.,1.],(19999,n))
def tail(x,y,groups):
 v=(x*y)@pd.get_dummies(groups,dtype=float).values
 score=abs(v.sum())
 S=signs(len(v))
 count=(abs(S@v)>=score-1e-12).sum()
 return count/len(S) if len(v)<=16 else (count+1)/(len(S)+1)
def fit(d,axis,ctrl='base',rho=.02,diag=True):
 rep=axis!='rank'
 extra={'ar':['log_ar'],'ar_peak':['log_ar','log_pf'],'mass':['log_mass'],'peak':['log_pf'],'mass_peak':['log_mass','log_pf'],'full':['log_mass','log_pf','log_ar']}.get(ctrl,[])
 if ctrl in ['ar_frame','full','ar','ar_peak']:d=d.dropna(subset=['log_ar'])
 if ctrl=='v42':d=d[d.ratio_source=='v42']
 if ctrl=='no_common':d=d[~d.key.isin(['artibeus_lituratus','carollia_perspicillata'])]
 if ctrl=='documented':d=d[~d.f.isin(['Amana','Paracou','SaltoMorato'])]
 if ctrl=='equal_effort':d=d[np.isclose(d.r,1)]
 d=filter_data(d,rep)
 fields=['digit','narrow']+extra
 sp=d.drop_duplicates('key')[fields]
 T=((d[fields]-sp.mean())/sp.std()).values
 N=pd.get_dummies(d[['panel','key'] if rep else ['panel']],dtype=float).values
 if not rep:
  y=((d.groupby('panel').q.rank()-.5)/d.groupby('panel').q.transform('size')-.5).values
  w=(d.groupby('panel').q.transform('size')*d.groupby('f').p.transform('nunique')).values**(-.5)
  X=T
 else:
  E=d.drop_duplicates('f').C
  X=T*((d.C-E.mean())/E.std()).values[:,None]
  n=d.total.values;r=d.r.values;u=np.rint(n*d.q.values*r/(1-d.q.values+d.q.values*r))
  assert np.allclose(d.q,u/(u+r*(n-u)))
  y=np.log((u+.5)/(n-u+.5)/r)
  w=1/np.sqrt((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*rho))
  if axis=='share':w=np.ones(len(y));y=d.q.values
  for field in {'effort':['effort'],'windows':['window','width'],'protocol':['effort','window','width']}.get(ctrl,[]):
   z=d[field].values
   N=np.column_stack([N,T*(z-z.mean())[:,None]])
 if ctrl=='genus':
  G=pd.get_dummies(d.genus,dtype=float).values
  N=np.column_stack([N,G*(d.C.values[:,None] if rep else 1)])
 Q=null_space((N*w[:,None]).T).T*w
 if len(Q)<=X.shape[1] or np.linalg.svd(Q@X,compute_uv=False)[-1]<1e-8:return None
 beta=np.linalg.lstsq(Q@X,Q@y,rcond=None)[0]
 b1,b2=beta[:2]
 contrast=b2-b1 if rep else b1-b2
 result=[len(d),len(sp),d.f.nunique(),len(Q)-X.shape[1],b1,b2,contrast,abs(b2)-abs(b1) if rep else abs(b1)-abs(b2)]
 if diag:
  # equality test under common coefficient on aligned D and N
  null=np.column_stack([N,X[:,2:],X[:,0]+X[:,1]])
  U=null_space((null*w[:,None]).T)
  x=U@(U.T@(w*(X[:,0]-X[:,1])))
  z=U@(U.T@(w*y))
  result.extend([tail(x,z,d[k]) for k in ['key','f','genus']])
  # absolute dominance requires both equality and opposite-equality boundaries
  null[:,-1]=X[:,0]-X[:,1]
  U=null_space((null*w[:,None]).T)
  x=U@(U.T@(w*(X[:,0]+X[:,1])))
  z=U@(U.T@(w*y))
  result.extend([tail(x,z,d[k]) for k in ['key','f']])
 return result
if __name__=='__main__':
 rows=[];inf=[]
 for case in ['main','phyllo','omit','n10']:
  d=prep(case)
  for axis in ['rank','response','share']:
   for ctrl in ['base','no_common','mass','peak','mass_peak','ar_frame','ar','ar_peak','full','genus','v42']+([] if axis=='rank' else ['effort','windows','protocol','documented','equal_effort']):
    for rho in ([0,.02,.10] if ctrl=='base' and axis=='response' else [.02]):
     v=fit(d,axis,ctrl,rho)
     if v:rows.append([case,axis,ctrl,rho,*v])
   if case in ('main','phyllo'):
    for k in ['f','key','genus']:
     for v in filter_data(d,axis!='rank')[k].unique():
      a=fit(d[d[k]!=v],axis,diag=False)
      if a:inf.append([case,axis,k,v,*a])
 cols='rows species forests df digit narrow contrast magnitude_difference'.split()
 a=pd.DataFrame(rows,columns=['case','axis','control','rho']+cols+'tail_species tail_forest tail_genus opposite_species opposite_forest'.split())
 a.to_csv(out/'direct.csv',index=False)
 pd.DataFrame(inf,columns=['case','axis','field','omit']+cols).to_csv(out/'deletions.csv',index=False)
 print(a.query('control=="base" and rho==.02').round(4).to_string(index=False))

