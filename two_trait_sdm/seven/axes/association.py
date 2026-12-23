"""Species-level baseline and within-species trait x GEDI contrasts."""
from predict import frame,layer,out
import pandas as pd,numpy as np
from scipy.stats import rankdata
from scipy.linalg import null_space
rng=np.random.default_rng(231225)
traits=['digit','band']
def baseline(d,case):
 d=d.copy()
 d['panel']=d.f+'|'+d.p
 # fractional ranks, mid-ranks for ties. Equal weight per forest.
 d['rank']=(d.groupby('panel').q.rank()-.5)/d.groupby('panel').q.transform('size')-.5
 sp=d.drop_duplicates('key').set_index('key')[traits]
 X=((sp-sp.mean())/sp.std()).values
 i=sp.index.get_indexer(d.key)
 w=1/(d.groupby('panel').q.transform('size')*d.groupby('f').p.transform('nunique'))
 M=pd.get_dummies(d.panel,dtype=float).values
 w=w.to_numpy()
 W=np.diag(w)-((w[:,None]*M)/M.T.dot(w))@(M.T*w)
 def solve(t):
  xx=t[i];return np.linalg.lstsq(xx.T@W@xx,xx.T@W@d['rank'].values,rcond=None)[0]
 b=solve(X)
 # shuffle trait vectors across unique taxa. Global null for joint partial slopes.
 perm=np.array([solve(rng.permutation(X)) for _ in range(4999)])
 # Leave whole taxa/forests out of aggregated estimate, recomputing ranks.
 for j,name in enumerate(traits):
  vals=[]
  for col in ['key','f']:
   r=[]
   for key in d[col].unique():
    a=d[d[col]!=key].copy()
    a=a[a.groupby('panel').key.transform('size')>=2]
    y=(a.groupby('panel').q.rank()-.5)/a.groupby('panel').q.transform('size')-.5
    m=pd.get_dummies(a.panel,dtype=float).values
    z=X[sp.index.get_indexer(a.key)]
    wt=(a.groupby('panel').q.transform('size')*a.groupby('f').p.transform('nunique')).values**(-.5)
    v=np.linalg.lstsq(np.column_stack([z,m])*wt[:,None],y*wt,rcond=None)[0][j]
    r.append(v)
   vals.extend([min(r),max(r)])
  base.append([case,name,len(d),len(X),d.f.nunique(),b[j],(1+sum(abs(perm[:,j])>=abs(b[j])))/5000,*vals])
def repeated(d):
 while True:
  n=len(d)
  d=d[d.groupby('key').f.transform('nunique')>=2]
  d=d[d.groupby(['f','p']).key.transform('size')>=2]
  if n==len(d):return d.copy()
def setup(d):
 d=repeated(d)
 a=d.drop_duplicates('f').set_index('f')
 p=a[layer.P].values
 c=layer.center(p)
 E=np.c_[c,p[:,:2].sum(1)/p.sum(1),5*p.sum(1),np.sqrt(((layer.Z-c[:,None])**2*p).sum(1)/p.sum(1))]
 E=(E-E.mean(0))/E.std(0,ddof=1)
 t=d.drop_duplicates('key')[traits]
 T=((d[traits]-t.mean())/t.std()).values
 n=d.total.values;r=d.r.values
 u=np.round(n*d.q.values*r/(1-d.q.values+d.q.values*r))
 assert np.allclose(d.q,u/(u+(n-u)*r))
 y=np.log((u+.5)/(n-u+.5)/r)
 V=1/(u+.5)+1/(n-u+.5)
 P=pd.get_dummies(pd.DataFrame(dict(s=d.key,p=d.f+'|'+d.p)),dtype=float).values
 return d,E,T,a.index.get_indexer(d.f),y,V,P
envs=['centroid','low_fraction','integral','vertical_sd']
def conditional(d,rho,scenario,perms=0):
 d,E,T,i,y,V,P=setup(d)
 if rho==-1:y=d.q.values;w=np.ones(len(d))
 else:w=1/np.sqrt(V*(1+(d.total.values-1)*rho))
 Q=null_space((w[:,None]*P).T).T*w
 Y=Q@y
 # Same forest permutation for every variable. Each regression includes both interactions.
 perm=np.vstack([np.arange(len(E)),rng.permuted(np.tile(np.arange(len(E)),(perms,1)),axis=1)])
 stats=[];coefs=[]
 for e in range(4):
  t=E[perm,e][:,i]
  A=(t*T[:,0])@Q.T;B=(t*T[:,1])@Q.T
  aa=(A*A).sum(1);ab=(A*B).sum(1);bb=(B*B).sum(1)
  det=aa*bb-ab**2
  assert det.min()>1e-10
  b=np.c_[((A@Y)*bb-(B@Y)*ab)/det,((B@Y)*aa-(A@Y)*ab)/det]
  sse=((Y-A*b[:,0,None]-B*b[:,1,None])**2).sum(1)
  stat=abs(b)/np.sqrt(np.c_[bb,aa]/det[:,None]*sse[:,None]/(len(Y)-2))
  stats.append(stat);coefs.append(b[0])
 S=np.stack(stats,axis=1)
 for e,name in enumerate(envs):
  for j,tr in enumerate(traits):
   p=np.mean(S[:,e,j]>=S[0,e,j]-1e-12) if perms else np.nan
   mx=np.mean(S.max((1,2))>=S[0,e,j]-1e-12) if perms else np.nan
   rows.append([scenario,rho,len(d),d.key.nunique(),len(E),len(Y)-2,name,tr,coefs[e][j],p,mx])
base=[];rows=[]
for case in ['main','omit','phyllo','n10']:
 d=frame(case)
 baseline(d,case)
 for rho in [0,.02,.10,-1]:
  conditional(d,rho,case,9999)
pd.DataFrame(base,columns='case axis rows taxa forests beta permutation_global species_min species_max forest_min forest_max'.split()).to_csv(out/'baseline.csv',index=False)
d=frame('main')
for f in d.f.unique():conditional(d[d.f!=f],.02,'dropForest_'+f)
for k in repeated(d).key.unique():conditional(d[d.key!=k],.02,'dropSpecies_'+k)
r=pd.DataFrame(rows,columns='case rho rows taxa forests df environment axis beta permutation_global max8'.split())
r.to_csv(out/'interaction.csv',index=False)
print(r.query("case=='main' and rho==0.02").round(4).to_string(index=False))

