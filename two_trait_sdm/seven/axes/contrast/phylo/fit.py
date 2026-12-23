"""Capture allocation, acoustic PCA and phylogenetic mixed models."""
import io,base64,hashlib,itertools
import numpy as np,pandas as pd
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import t
from pathlib import Path
root=Path(__file__).resolve().parent
def source(n):
 return root/n if (root/n).exists() else root.parent.parent.parent/n
raw=pd.read_csv(source('input.csv'))
F=pd.read_csv(source('forests.csv'))
P=F[['p'+str(i) for i in range(7)]].values
F['C']=P@np.arange(2.5,35,5)/P.sum(1)
F['low']=P[:,:2].sum(1)/P.sum(1)
T=pd.read_csv(root/'traits.csv')
d=raw.merge(T,on='key',validate='many_to_one').merge(F[['f','C','low']],on='f',validate='many_to_one')
assert len(d)==77 and np.allclose(d.band,d.log_band)
d['panel']=d.f+'|'+d.p
tr=(root/'tree.b64').read_bytes()
assert hashlib.sha256(tr).hexdigest()=='631a7d9287888ecf15223477e597dc114892c49874c6e3384d7dcd992cb0e804'
z=np.load(io.BytesIO(base64.b64decode(tr)))
names=pd.Index(z['names']);i,j=np.triu_indices(len(names),1)
m=np.zeros((20,len(names),len(names)));m[:,i,j]=m[:,j,i]=z['v'][z['code']]
trees=1-m/m.max((1,2))[:,None,None]
K=trees.mean(0)
def ids(a):
 ix=names.get_indexer(a.key.replace({'hsunycteris_thomasi':'lonchophylla_thomasi'}))
 assert min(ix)>=0
 return ix
assert len(set(ids(d)))==23
calls=['log_band','log_pf','log_dur']
def pca(train,data,style='main'):
 s=train.drop_duplicates('key')
 X=s[calls].values;Y=data[calls].values
 if style=='resid':
  Z=np.c_[np.ones(len(s)),s.log_mass]
  b=np.linalg.lstsq(Z,X,rcond=None)[0]
  X=X-Z@b;Y=Y-np.c_[np.ones(len(data)),data.log_mass]@b
 V=K[np.ix_(ids(s),ids(s))] if style=='phylo' else np.eye(len(s))
 inv=np.linalg.inv(V);mu=inv.sum(0)@X/inv.sum()
 cov=(X-mu).T@inv@(X-mu)/(len(X)-1)
 sd=np.sqrt(np.diag(cov))
 val,R=np.linalg.eigh(cov/np.outer(sd,sd));R=R[:,::-1];val=val[::-1]
 R*=np.sign(R[2,:])
 pc=(Y-mu)/sd@R
 return pc,R,val/val.sum()
def filter_d(a,repeat):
 while True:
  n=len(a)
  if repeat:a=a[a.groupby('key').f.transform('nunique')>=2]
  a=a[a.groupby('panel').key.transform('size')>=2]
  if len(a)==n:return a.copy().reset_index(drop=True)
def build(a,endpoint,case='main',rho=.02,tree=K):
 rep=endpoint!='rank'
 if case=='family':a=a[a.family=='Phyllostomidae']
 if case=='n10':a=a[a.total>=10]
 if case=='AR':a=a.dropna(subset='log_ar')
 if case=='no_common':a=a[~a.key.isin(['carollia_perspicillata','artibeus_lituratus'])]
 a=filter_d(a,rep)
 # Keep PC orientation fixed, independent of outcomes and cohort.
 pc,_,_=pca(d,a,case)
 a['PC1'],a['PC2'],a['PC3']=pc.T
 traits=['digit','PC1','log_mass']+(['log_ar'] if case=='AR' else ['PC2','PC3'] if case=='allPC' else [])
 sp=a.drop_duplicates('key')[traits]
 X=((a[traits]-sp.mean())/sp.std()).values
 ix=ids(a);A=tree[np.ix_(ix,ix)];S=(ix[:,None]==ix[None,:]).astype(float)
 fr=a.f.nunique()
 N=pd.get_dummies(a[['key','panel'] if rep else ['panel']],dtype=float).values
 known=np.zeros_like(S)
 if rep:
  field='low' if case=='low' else 'C'
  e=a.drop_duplicates('f')[field]
  C=((a[field]-e.mean())/e.std()).values
  if case=='effort':N=np.column_stack([N,X*np.log(a.r.values[:,None])])
  X=X*C[:,None]
  B=np.outer(C,C)
  V=[A*B,S*B,np.eye(len(a))]
  n=a.total.values;r=a.r.values
  u=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r))
  assert np.allclose(a.q,u/(u+(n-u)*r))
  y=np.log((u+.5)/(n-u+.5)/r)
  known=np.diag((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*rho))
  if endpoint=='share':
   y=a.q.values;known=np.zeros_like(S)
 else:
  y=((a.groupby('panel').q.rank()-.5)/a.groupby('panel').q.transform('size')-.5).values
  V=[A,S,np.eye(len(a))]
 if case=='forcedK':V=[V[0],V[2]]
 if case=='fixed80':V=[.8*V[0]+.2*V[1],V[2]]
 if case=='noK':V=V[1:]
 Q=null_space(N.T).T
 assert np.linalg.matrix_rank(Q@X)==X.shape[1]
 return Q@y,Q@X,Q@known@Q.T,np.array([Q@v@Q.T for v in V]),[len(a),len(sp),fr],traits
def reml(y,X,B,V):
 L=null_space(X.T).T
 H=L@B@L.T;A=np.array([L@v@L.T for v in V]);r=L@y
 I=np.eye(len(r));scale=max(np.var(r),.005)
 def fn(h):
  ch=cho_factor(H+np.einsum('i,ijk->jk',h*scale,A),lower=True)
  w=cho_solve(ch,r)
  return np.log(ch[0].diagonal()).sum()+.5*r@w,.5*scale*np.einsum('ijk,jk->i',A,cho_solve(ch,I)-np.outer(w,w))
 bounds=[(0,None)]*len(V)
 if np.max(abs(B))<1e-9:bounds[-1]=(1e-6,None)
 res=minimize(fn,np.full(len(V),.25),method='L-BFGS-B',jac=True,bounds=bounds,options={'maxls':60,'ftol':1e-11})
 if not res.success:raise RuntimeError(res.message)
 var=res.x*scale
 cov=B+np.einsum('i,ijk->jk',var,V)
 M=cho_solve(cho_factor(cov),X)
 G=np.linalg.inv(X.T@M)
 return G@M.T@y,G,var,cov
def estimate(a,endpoint,case='main',rho=.02,tree=K):
 y,X,B,V,info,labels=build(a,endpoint,case,rho,tree)
 b,G,v,_=reml(y,X,B,V)
 out=[]
 for label,L in list(zip(labels,np.eye(len(labels))))+[('contrast',np.r_[1,-1,np.zeros(len(labels)-2)]*(1 if endpoint=='rank' else -1))]:
  s=np.sqrt(L@G@L);c=t.ppf(.975,info[2]-1)*s
  out.append([*info,label,L@b,s,L@b-c,L@b+c,v[0] if case!='noK' else 0,v[-2] if case not in ['forcedK','fixed80'] else 0,v[-1]])
 return out
if __name__=='__main__':
 a=d.drop_duplicates('key').copy()
 pc,R,val=pca(a,a)
 a[['PC1','PC2','PC3']]=pc
 a[['key','digit','log_mass',*calls,'PC1','PC2','PC3']].to_csv('scores.csv',index=False)
 pd.DataFrame(np.c_[R.T,val],columns=calls+['variance']).to_csv('pca.csv',index=False)
 print(R,val,flush=True)
 rows=[]
 for endpoint in ['rank','response','share']:
  for case in ['main','family','phylo','resid','n10','AR','no_common','allPC','forcedK','fixed80','noK']+([] if endpoint=='rank' else ['effort','low']):
   for rho in ([0,.02,.10] if endpoint=='response' and case=='main' else [.02]):
    for row in estimate(d,endpoint,case,rho):rows.append([endpoint,case,rho,'mean',*row])
  for i,k in enumerate(trees):
   for row in estimate(d,endpoint,tree=k):rows.append([endpoint,'main',.02,'tree'+str(z['draws'][i]),*row])
  for col in ['key','f']:
   for label in filter_d(d,endpoint!='rank')[col].unique():
    for row in estimate(d[d[col]!=label],endpoint):rows.append([endpoint,'main',.02,'omit_'+col+'_'+label,*row])
 o=pd.DataFrame(rows,columns='endpoint case rho run rows taxa forests term beta se lo hi phy_var species_var residual_var'.split())
 o.to_csv('models.csv',index=False)
 print(o.query('run=="mean" and case=="main" and rho==0.02').round(4).to_string(index=False))

