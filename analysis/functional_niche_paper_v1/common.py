import numpy as np,pandas as pd
from scipy.stats import f,t,false_discovery_control as bh
from scipy.linalg import null_space,orth
rng=np.random.default_rng(30122026)
D=pd.read_csv('input.csv',index_col=0)
tr=np.load('phylo.npz');C=tr['C'];C=C/C[:,0,0][:,None,None]
def std(X):return (X-X.mean(0))/X.std(0)
def white(u,lam=.5):
 i=pd.Index(tr['keys']).get_indexer(u.index);assert i.min()>=0 and u.index.is_unique
 return np.linalg.inv(np.linalg.cholesky((1-lam)*np.eye(len(u))+lam*C.mean(0)[i][:,i]))
def resid(X,Y):return Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]
def rss(X,Y):return (resid(X,Y)**2).sum(0)
def randomtest(R,X,Y):
 # Under matrix-normal errors rotate to independent residual coordinates.
 N=null_space(R.T);Z=N.T@Y;Z/=np.linalg.norm(Z,axis=0)
 Q=orth(N.T@X);observed=((Q.T@Z)**2).sum()/Z.shape[1]
 P=Z[rng.random((4999,len(Z))).argsort(1)]
 s=((Q.T@P)**2).sum((1,2))/Z.shape[1]
 return observed,(1+(s>=observed).sum())/5000
def controls(u,fam):
 cats=['source','realm']+(['family'] if fam else [])
 return orth(np.c_[np.ones(len(u)),u.rec,pd.get_dummies(u[cats],drop_first=True,dtype=float)])
