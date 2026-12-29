"""Post-primary diagnostic: identical diet model within each held-genus fold; permuted diet control."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp,expit
P=Path(__file__).parent
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz']
b=pd.read_csv(P.parent/'trait_interaction_resource_v1/bat_features.csv.gz').dropna(subset=B+['genus']).set_index('accepted_key')
d=pd.read_csv(P/'training_links.csv.gz');w0=pd.read_csv(P/'order_portfolios.csv.gz');O=sorted(w0.order.unique())
d['w']=1/d.groupby(['accepted_key','unit']).food.transform('size')/d.groupby('accepted_key').unit.transform('nunique')
q=d.pivot_table(index='accepted_key',columns='order',values='w',aggfunc='sum',fill_value=0).reindex(columns=O,fill_value=0)
assert np.allclose(q.sum(1),1)
m=pd.read_csv(P/'macro_features.csv.gz');arms={'joint':list(range(5)),'acoustic':[0,3,4],'digits':[0,1,2],'mass':[0]}
rng=np.random.default_rng(20261229)
def fit(genus,ids,perm):
 tr=q.index[b.loc[q.index,'genus'].ne(genus)];Y=q.loc[tr].to_numpy();N=len(tr)
 prior=(Y.sum(0)+1/len(O))/(N+1);lp=np.log(prior)
 z=b.loc[tr,B].to_numpy()[:,ids];mu=z.mean(0);sd=z.std(0);sd[sd<1e-10]=1
 z=(z-mu)/sd;zt=(b.loc[m.bat,B].to_numpy()[:,ids]-mu)/sd
 if perm:Y=Y[rng.permutation(N)]
 k=len(O)
 def obj(v):
  s=lp+z@v.reshape(len(ids),k);l=s-logsumexp(s,axis=1,keepdims=True)
  return -np.sum(Y*l)/N+.1*np.dot(v,v),(z.T@(np.exp(l)-Y)/N).ravel()+.2*v
 r=minimize(obj,np.zeros(len(ids)*k),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-11,'gtol':1e-7});assert r.success
 s=lp+zt@r.x.reshape(len(ids),k)
 return np.exp(s-logsumexp(s,axis=1,keepdims=True))
def pred(X,y,train,test):
 a=X[train];mu=a.mean(0);sd=a.std(0);sd[sd<1e-10]=1;X=np.column_stack([np.ones(len(X)),(X-mu)/sd]);a=X[train];yy=y[train]
 tr=m[train];w=(1/tr.groupby('bat').bat.transform('size')/tr.bat.nunique()).to_numpy();pen=np.r_[0,np.ones(X.shape[1]-1)]
 def obj(v):
  s=a@v;return w@(np.logaddexp(0,s)-yy*s)+.25*np.dot(v*pen,v),a.T@(w*(expit(s)-yy))+.5*pen*v
 r=minimize(obj,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-11,'gtol':1e-7});assert r.success
 p=expit(X[test]@r.x);return p
res=[];base=m[B].to_numpy();y=m.y.to_numpy()
for genus,t in m.groupby('genus'):
 # One same diet model generates weights for all macro training and test bats; excludes outer test genus entirely.
 PRED={'direct':None,**{arm:fit(genus,ids,False) for arm,ids in arms.items()}}
 for i in range(30):PRED[f'perm_{i:02d}']=fit(genus,arms['joint'],True)
 for i in range(30):PRED[f'perm_acoustic_{i:02d}']=fit(genus,arms['acoustic'],True)
 for forest in t.forest.unique():
  te=m.genus.eq(genus)&m.forest.eq(forest);tr=m.genus.ne(genus)&m.forest.ne(forest)
  if m[tr].bat.nunique()<10 or m[tr].forest.nunique()<3:continue
  for arm,z in PRED.items():
   X=base if z is None else np.column_stack([base,z]);p=pred(X,y,tr,te);assert np.isfinite(p).all();l=-(y[te]*np.log(p)+(1-y[te])*np.log1p(-p))
   for row,pr,v in zip(m[te].itertuples(),p,l):res.append([row.forest,row.bat,row.genus,arm,pr,v])
s=pd.DataFrame(res,columns=['forest','bat','genus','arm','p','loss']);s.to_csv(P/'nested_macro_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
f=s.groupby(['forest','arm']).loss.mean().reset_index()
z=f.groupby('arm').loss.mean().sort_values();z.to_csv(P/'nested_macro_scores.csv')
print(z.to_string());print('joint gain',z['direct']-z['joint'],'perm better',sum(z[z.index.str.match(r"perm_\d") ]<z["joint"]));print("acoustic gain",z["direct"]-z["acoustic"],"perm acoustic better",sum(z[z.index.str.startswith("perm_acoustic_")]<z["acoustic"]))
