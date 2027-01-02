"""Within forest x method x guild contrasts, conditional on the local species list."""
import numpy as np,pandas as pd
from scipy.linalg import helmert,block_diag,cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import t
E=pd.read_csv('../profiles.csv',index_col=0)
B=pd.read_csv('../bats.csv').dropna(subset=['guild']).copy()
P=pd.read_csv('../phy.csv',index_col=0)
assert len(E)==20 and E.shots.sum()==15588
B['block']=B.forest+'|'+B.method+'|'+B.guild
B['short']=-np.log(B.overlap)
B['small']=-B.ratio
B['linear']=-B.overlap
cols=['short','small','mass','voice_low','linear']
T=B.drop_duplicates('bat')[cols]
B[cols]=(B[cols]-T.mean())/T.std()
def prep(b):
 b=b[b.groupby('block').bat.transform('size')>=2].sort_values(['block','bat']).reset_index(drop=True)
 C=block_diag(*[helmert(n) for n in b.groupby('block').size()])
 f=np.repeat(b.groupby('block').forest.first().values,b.groupby('block').size()-1)
 K=C@P.loc[b.bat,b.bat].values@C.T
 Z=C@pd.get_dummies(b.bat,dtype=float).values
 return b,C,f,K,Z@Z.T
def design(b,C,k,key,method=False):
 z=E[k]*(1 if k=='density' else -1)
 e=b.forest.map((z-z.mean())/z.std()).values
 x=b[[key,'small','mass','voice_low']].values
 a=x[:,0]*x[:,1]
 parts=[x,a,x*e[:,None]]
 if method:parts.append(np.c_[x,a]*b.method.eq('acoustic').values[:,None])
 return C@np.column_stack(parts+[a*e])
def fit(y,X,K,J,theta=None):
 def solve(q,objective):
  V=np.eye(len(y))+q[0]*K+q[1]*J
  R=cho_factor(V)
  A=cho_solve(R,X).T
  F=A@X
  beta=np.linalg.solve(F,A@y)
  if not objective:return beta
  r=y-X@beta
  return 2*np.log(R[0].diagonal()).sum()+np.linalg.slogdet(F)[1]+(len(y)-len(beta))*np.log(r@cho_solve(R,r)/(len(y)-len(beta)))
 if theta is None:
  o=minimize(lambda q:solve(q,True),[.3,.3],bounds=[(0,100)]*2,method='L-BFGS-B')
  if not o.success:raise ValueError(o.message)
  theta=o.x
 return solve(theta,False),theta
rows=[];loo=[];counts=[]
def run(name,b,key='short'):
 b,C,f,K,J=prep(b);y=C@b.upper_share.values
 fs=np.unique(f)
 if name=='main':
  for u,h in b.groupby('forest'):
   counts.append([u,E.loc[u,'shots'],len(h),h.bat.nunique(),h.block.nunique(),sum(h.groupby('block').size().apply(lambda n:n*(n-1)//2))])
 for k in (['density','run5','open5','order5','run10','run15','order10','order15'] if name=='main' else ['density','run5']):
  X=design(b,C,k,key,name=='method')
  if np.linalg.matrix_rank(X)<X.shape[1] or len(y)<=X.shape[1]+3:continue
  beta,q=fit(y,X,K,J)
  effects=[];err=[]
  for u in fs:
   i=f!=u;A=X[i];M=K[i][:,i];N=J[i][:,i]
   if np.linalg.matrix_rank(A)<X.shape[1]:continue
   full,r=fit(y[i],A,M,N)
   reduced,_=fit(y[i],A[:,:-1],M,N)
   losses=[np.mean((y[~i]-X[~i]@full)**2),np.mean((y[~i]-X[~i,:-1]@reduced)**2)]
   effects.append(full[-1]);err.append(losses)
   loo.append([name,k,u,full[-1],*losses])
  if len(effects)!=len(fs):continue
  se=np.std(effects)*np.sqrt(len(fs)-1)
  half=t.ppf(.975,len(fs)-1)*se
  rmse=np.sqrt(np.mean(err,0))
  rows.append([name,k,len(fs),len(b),b.bat.nunique(),len(y),*q,beta[5],beta[6],beta[-1],beta[-1]-half,beta[-1]+half,2*t.sf(abs(beta[-1]/se),len(fs)-1),min(effects),max(effects),*rmse,1-rmse[0]/rmse[1]])
if __name__=='__main__':
 run('main',B)
 run('raw_distance',B,'linear')
 run('method',B)
 run('capture',B[B.method=='capture'])
 run('acoustic',B[B.method=='acoustic'])
 run('insect',B[B.guild.isin(['aerial','animal_glean'])])
 run('fruit',B[B.guild=='fruit'])
 run('trim',B[B.overlap<=1])
 o=pd.DataFrame(rows,columns='model metric forests records species contrasts phy_var species_var short_env small_env three lo hi p min max rmse_full rmse_reduced gain'.split())
 o.to_csv('effects.csv',index=False)
 pd.DataFrame(loo,columns='model metric omitted beta mse_full mse_reduced'.split()).to_csv('leaveout.csv',index=False)
 pd.DataFrame(counts,columns='forest shots records species blocks pair_records'.split()).to_csv('scope.csv',index=False)
 print(o.round(4).to_string(index=False))
