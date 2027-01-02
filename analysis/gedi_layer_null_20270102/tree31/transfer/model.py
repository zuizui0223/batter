# From tree31: python transfer/model.py /path/to/PR201 [draws]
import numpy as np,pandas as pd,sys
from runpy import run_path
from scipy.special import expit,logit,softmax
from scipy.spatial.distance import cdist
from scipy.linalg import cho_factor,cho_solve
from itertools import combinations
s=run_path('build.py')
a,x,C,t=[s[k] for k in ['a','x','C','t']]
P='transfer/'
N=int(sys.argv[2]) if len(sys.argv)>2 else 2048
rng=np.random.default_rng(310291)
env=pd.read_csv('canopy.csv').query('radius==5').set_index('cluster')
H=pd.concat([pd.read_csv('../inputs/climate.csv'),pd.read_csv(P+'extra.csv')]).pivot(index='forest',columns='bat_key',values='climate_score').fillna(0)
b=a[a.key.isin(x.dropna().index)&a.key.isin(C.index)&a.forest.isin(env.index)].copy()
b=b.groupby(['forest','method']).filter(lambda d:len(d)>=3).reset_index(drop=True)
assert b.forest.nunique()==20 and len(b)==253 and H.index.is_unique
X=np.log(t.loc[b.key.unique(),['digit3_over_digit5','peak_frequency_khz','call_duration_ms','mass_g']])
X.columns=['wing','low','duration','mass'];X.low*=-1
assert np.isfinite(X).all().all()
H=H.reindex(columns=X.index,fill_value=0)
Z=(X-X.mean())/X.std()
D=[cdist(Z[['low','duration']],Z[['low','duration']])/np.sqrt(2),cdist(Z[['wing']],Z[['wing']])]
K=(1-C.loc[X.index,X.index].values/66.5+np.eye(len(X)))/2
ix=X.index.get_indexer
def fd(keys,q,h):
 idx=ix(keys);assert (idx>=0).all()
 def calc(w):
  w=w/w.sum(axis=-1,keepdims=True)
  return np.stack([((w@d[np.ix_(idx,idx)])*w).sum(axis=-1) for d in D],axis=-1)
 return calc(h*q)-calc(h*(1-q))
def predict(tr,te,model):
 ref=X.loc[tr.key.unique()];r=env.loc[tr.forest.unique()]
 g=pd.concat([tr,te],ignore_index=True);n=len(tr);m=len(te)
 z=((X.loc[g.key]-ref.mean())/ref.std()).values
 u=(env.loc[g.forest,'mosaic'].values-r.mosaic.mean())/r.mosaic.std()
 mic=(g.method.values=='mic').astype(float)-.5
 main=z[:,[0,3]] if model=='wing' else z
 B=np.column_stack([np.ones(len(g))*1.5,mic*.7,u*.35,main*.65,main[:,:1]*u[:,None]*.25,main*mic[:,None]*.4])
 if model=='integrated':B=np.c_[B,z[:,1:3]*u[:,None]*.35]
 if model=='history_only':B=np.column_stack([np.ones(len(g))*1.5,mic*.7,u*.35,z[:,3]*.65,z[:,3]*mic*.4])
 # Same species, phylogeny, and forest intercept. Prior relative to variance scale.
 ids=ix(g.key);sp=K[np.ix_(ids,ids)]
 f=g.forest.to_numpy();base=B@B.T+.18*(f[:,None]==f)
 y=logit(.025+.95*tr.q.values)
 pp=[];post=[];df=n+4
 for h in (np.arange(15)+.5)/15:
  A=base+h*sp;A[np.arange(n),np.arange(n)]+=1-h
  L=cho_factor(A[:n,:n]);alpha=cho_solve(L,y);ss=4+y@alpha
  pp.append(-np.log(np.diag(L[0])).sum()-.5*df*np.log(ss))
  R=A[n:,:n];W=A[n:,n:]-R@cho_solve(L,R.T)
  post.append((R@alpha,np.linalg.cholesky((W+W.T)/2+np.eye(m)*1e-9),ss))
 out=[]
 for count,(mu,L,ss) in zip(rng.multinomial(N,softmax(pp)),post):
  if count:out.append(expit(mu+(rng.normal(size=(count,m))@L.T)*np.sqrt(ss/rng.chisquare(df,size=(count,1)))))
 return np.vstack(out)
rows=[];scores=[];coverage=[]
models=['wing','additive','integrated','history_only']
for f in sorted(b.forest.unique()):
 tr=b[b.forest!=f];assert f not in set(tr.forest)
 for method,g in b[b.forest==f].groupby('method'):
  cand=sorted(set(tr[tr.method==method].key)&set(H.columns[H.loc[f]>0]))
  known=g.key.tolist();keys=sorted(set(known)|set(cand))
  te=pd.DataFrame(dict(key=keys,forest=f,method=method))
  shared=set(cand)&set(known)
  coverage.append([f,method,len(known),len(cand),len(shared)])
  assert len(cand)>=2
  sites=pd.read_csv('../inputs/sites.csv').set_index('forest')
  src=tr[tr.method==method]
  d=sites.loc[src.forest].to_numpy()-sites.loc[f].to_numpy()
  dist=111*np.hypot(d[:,0],d[:,1]*np.cos(np.deg2rad(sites.loc[f,'lat'])))
  E=env[['mosaic','layers','gap']];de=((E.loc[src.forest]-E.loc[f])/E.loc[tr.forest.unique()].std()).to_numpy()
  weights={'sdm':np.ones(len(cand))}
  for label,wt in [('frequency',np.ones(len(src))),('regional',np.exp(-dist/1000)),('habitat',np.exp(-dist/1000-(de**2).mean(1)/2))]:
   weights[label]=.05+pd.Series(wt,index=src.key).groupby(level=0).sum().loc[cand].values
  for model in models:
   rng=np.random.default_rng(310291+models.index(model)*1000+len(coverage))
   draws=predict(tr,te,model);avg=draws.mean(0)
   obs=g.set_index('key').q.reindex(keys)
   for k,v in zip(keys,avg):scores.append([f,method,k,model,H.loc[f,k] if k in cand else 0,obs[k],v])
   target=fd(known,g.q.values,np.ones(len(g)))
   for mode,S in [(nm,cand) for nm in weights]+[('known',known)]:
    h=H.loc[f,S].values*weights[mode] if mode!='known' else np.ones(len(S))
    val=fd(S,draws[:,pd.Index(keys).get_indexer(S)],h)
    for j,axis in enumerate(['sound','wing']):
     v=val[:,j];a0=target[j];p=(v>0).mean()
     rows.append([f,method,model,mode,axis,a0,v.mean(),np.quantile(v,.025),np.quantile(v,.975),p])
pd.DataFrame(rows,columns='forest method model mode axis observed pred lo hi ppos'.split()).to_csv(P+'layers.csv',index=False)
pd.DataFrame(scores,columns='forest method key model H obs q'.split()).to_csv(P+'scores.csv',index=False)
pd.DataFrame(coverage,columns='forest method recorded candidates shared'.split()).to_csv(P+'coverage.csv',index=False)
