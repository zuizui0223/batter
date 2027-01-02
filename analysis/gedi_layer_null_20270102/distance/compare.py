"""LOFO comparison on fixed layer diversity targets, run from distance/."""
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.optimize import isotonic_regression
from scipy.stats import spearmanr
from itertools import combinations
from pathlib import Path
import sys
mode=sys.argv[1] if len(sys.argv)>1 else 'main'
assert mode in ['main','known','wingrank','no_phy','guild']
r=pd.read_csv('../../paired_vertical_20270101/current.csv')
t=r.drop_duplicates('bat').set_index('bat').sort_index().join(pd.read_csv('../inputs/traits.csv',index_col=0))
if mode=='known':r=r[r.bat.isin(t.dropna(subset=['foraging_group']).index)]
t['guild']=t.foraging_group.fillna('unknown')
G=pd.get_dummies(t.guild,dtype=float).values
Z=t[['ratio','long_call','lower_call','mass']].values
K=pd.read_csv('../inputs/shared.csv',index_col=0).loc[t.index,t.index].values
assert np.isfinite(K).all() and np.allclose(K,K.T)
F=(Z-Z.mean(0))/Z.std(0,ddof=1)
M={'wing':cdist(F[:,:1],F[:,:1]),'sonar':cdist(F[:,1:3],F[:,1:3])/np.sqrt(2),'joint':cdist(F[:,:3],F[:,:3])/np.sqrt(3)}
groups={}
for (f,site,m),d in r.groupby(['cluster','forest','method']):
 if len(d)<5:continue
 assert d.bat.is_unique
 i=t.index.get_indexer(d.bat)
 y=d.upper_share.values
 assert min(i)>=0 and y.sum()>0 and y.sum()<len(y)
 groups[f,site,m]=(i,y)
fs=sorted(set(k[0] for k in groups));n={f:sum(k[0]==f for k in groups) for f in fs}
def fd(i,y):
 u=y/y.sum();l=(1-y)/(1-y).sum()
 return {k:np.array([u@D[np.ix_(i,i)]@u,l@D[np.ix_(i,i)]@l]) for k,D in M.items()}
def ridge(X,y,w,pen=.1):
 w=w/w.sum()
 mu=w@X;sd=np.sqrt(w@(X-mu)**2);sd[sd<1e-7]=1
 A=(X-mu)/sd
 b=np.linalg.solve(A.T@(w[:,None]*A)+pen*np.eye(X.shape[1]),A.T@(w*y))
 return lambda v:(v-mu)/sd@b+w@y
def center(x):return x-x.mean(0)
def metrics(diff):
 a,b,c=diff[:,:3].T
 d2=a*a+b*b+c*c
 return d2,np.c_[2*a*b,2*a*c,a*a-c*c,b*b-c*c]
def frame(i,m,z):
 a,b=np.triu_indices(len(i),1);u=i[a];v=i[b];delta=z[u]-z[v]
 g=G[u]+G[v]
 same=((g.max(1)==2)&(t.guild.values[u]!='unknown')).astype(float)
 X=np.c_[np.full(len(a),m=='acoustic'),g,same,abs(delta[:,3]),(z[u,3]+z[v,3])/2]
 if mode!='no_phy':X=np.c_[X,K[u,v]]
 d,c=metrics(delta)
 return a,b,X,d,c,same
def dist(d,c,rho):return np.sqrt(np.maximum(d+c@rho,0)/3)
def fit(f):
 tr={k:v for k,v in groups.items() if k[0]!=f}
 ii=np.unique(np.concatenate([s[0] for s in tr.values()]))
 z=(Z-Z[ii].mean(0))/Z[ii].std(0,ddof=1)
 R=z[:,:1] if mode=='wingrank' else np.c_[z,G]
 A=[];Y=[];W=[];L=[];Q=[];U=[];means=[]
 for (g,site,m),(i,y) in tr.items():
  a,b,x,d,c,s=frame(i,m,z)
  keep=s==1 if mode=='guild' else np.ones(len(a),bool)
  if keep.any():
   A.append(np.c_[x,d,c][keep]);Y.extend(abs(y[a]-y[b])[keep]);W.extend([1/(n[g]*keep.sum())]*keep.sum())
  L.append(center(R[i]));Q.extend(center(y));U.extend([1/(n[g]*len(i))]*len(i))
  means.append([m,y.mean(),1/n[g]])
 rank=ridge(np.vstack(L),np.array(Q),np.array(U))
 base={m:np.average([a for k,a,w in means if k==m],weights=[w for k,a,w in means if k==m]) for m in ['capture','acoustic']}
 A=np.vstack(A);X=A[:,:-5];d=A[:,-5];c=A[:,-4:];y=np.array(Y);w=np.array(W);w/=w.sum()
 # Select a positive-definite metric by partial least squares after nuisance projection.
 T=np.c_[np.ones(len(y)),X];H=np.linalg.pinv(T.T@(w[:,None]*T))@(T.T*w)
 res=y-T@(H@y)
 grid=np.array([(a/10,b/10) for a in range(-9,10) for b in range(-9,10) if a*a+b*b<=81])
 def best(grid):
  D=dist(d[:,None],c,grid.T);D-=T@(H@D)
  norm=np.sqrt(w@(D**2))
  return grid[np.argmax((w*res)@D/np.maximum(norm,1e-10))]
 def oriented(weights):
  return best(np.c_[grid*np.sqrt(weights[0]*weights[1:]),np.tile(weights[:2]-1,(len(grid),1))])
 rho=oriented(np.ones(3))
 diag=best(np.array([[0,0,a/10-1,b/10-1] for a in range(1,29) for b in range(1,30-a)]))
 weights=np.r_[1+diag[2:],1-diag[2:].sum()]
 models={'euclid':np.zeros(4),'direction':rho,'fixed':np.array([.5,0.,0.,0.]),'weighted':diag,'weighted_dir':oriented(weights)}
 fitted={k:ridge(np.c_[X,dist(d,c,v)],y,w) for k,v in models.items()}
 baseline=ridge(X,y,w)
 return z,R,rank,base,models,fitted,baseline
if __name__=='__main__':
 rows=[];pars=[];fdrows=[];pairlist=set();used=set()
 for f in fs:
  z,R,rank,base,models,fitted,baseline=fit(f)
  pars.append([f,*models['direction'][:2],*models['weighted_dir']])
  for (g,site,m),(i,y) in groups.items():
   if g!=f:continue
   a,b,x,d,c,s=frame(i,m,z);gap=abs(y[a]-y[b]);score=rank(R[i]);order=np.argsort(score)
   used.update(i);pairlist.update(zip(np.minimum(i[a],i[b]),np.maximum(i[a],i[b])))
   ref=fd(i,y)
   for key in ['control',*models]:
    if key=='control':pred=baseline(x);raw=np.zeros(len(a))
    else:
     raw=dist(d,c,models[key]);pred=fitted[key](np.c_[x,raw])
    pred=np.clip(pred,0,1)
    for lab,idx in [('all',np.ones(len(a),bool)),('same',s==1),('different',s==0)]:
     if lab=='different':idx=idx&(t.guild.values[i[a]]!='unknown')&(t.guild.values[i[b]]!='unknown')
     if not idx.any():continue
     err=pred[idx]-gap[idx]
     rho=spearmanr(raw[idx],gap[idx]).statistic if len(err)>=3 and np.ptp(raw[idx])>0 and np.ptp(gap[idx])>0 else np.nan
     rows.append([f,site,m,len(i),key,lab,len(err),np.mean(abs(err)),np.mean(err**2),rho])
    if mode=='guild':continue
    signed=pred*np.sign(score[a]-score[b])
    delta=(np.bincount(a,signed,minlength=len(i))-np.bincount(b,signed,minlength=len(i)))/len(i)
    delta[order]=isotonic_regression(delta[order]).x
    q=np.clip(base[m]+center(delta),.01,.99)
    for target,v in fd(i,q).items():
     obs=ref[target]
     fdrows.append([f,site,m,key,target,*obs,*v,obs[0]-obs[1],v[0]-v[1]])
 print(mode,len(fs),len(groups),len(used),sum(len(x[0]) for x in groups.values()),len(pairlist))
 pd.DataFrame(rows,columns='forest site method richness model subset pairs mae mse spearman'.split()).to_csv(mode+'_gap.csv',index=False)
 pd.DataFrame(pars,columns='forest duration frequency cross_duration cross_frequency wing_increment duration_increment'.split()).to_csv(mode+'_rho.csv',index=False)
 if fdrows:pd.DataFrame(fdrows,columns='forest site method model target upper lower predicted_upper predicted_lower observed predicted'.split()).to_csv(mode+'_fd.csv',index=False)
