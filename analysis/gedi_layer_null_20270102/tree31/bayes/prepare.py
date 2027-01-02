# Run from tree31: python bayes/prepare.py /path/to/PR201
from runpy import run_path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist
from scipy.linalg import helmert,block_diag,null_space
s=run_path('build.py')
a,x,C,t=[s[v] for v in ('a','x','C','t')]
b=a.join(x.dropna(),on='key',how='inner').query('key in @C.index').copy()
b['mass']=np.log(t.mass_g.reindex(b.key).values)
b['mass']=(b.mass-b.mass.mean())/b.mass.std()
b['low']=-b.peak_frequency_khz
b=b.rename(columns={'digit3_over_digit5':'wing','call_duration_ms':'long'})
idx=['forest','method']; traits=['wing','low','long']; stats=[]
def effects(g):
 q=g.q.to_numpy()
 return np.r_[pdist(q[:,None]).mean(),[spearmanr(q,g[j]).statistic for j in traits]] if len(g)>=4 else np.r_[pdist(q[:,None]).mean(),[0.]*3]
def extract(d,tag):
 rows=[];inf=[]
 for (f,m),g in d.groupby(idx):
  n=len(g)
  if n<3:continue
  u=effects(g) if tag=='both' else [pdist(g[['q']]).mean()]
  # Delete a species from all the panels where it occurs.
  v=np.array([effects(g.drop(i)) if tag=='both' else [pdist(g.drop(i)[['q']]).mean()] for i in g.index])
  v=np.nan_to_num(v)
  J=np.zeros((len(u),len(keys)))
  J[:,keys.get_indexer(g.key)]=((v-v.mean(0))*np.sqrt((n-1)/n)).T
  inf.append(J)
  rows.append([f,m,n,*u])
 k=pd.DataFrame(rows,columns=['forest','method','n','gap']+(traits if tag=='both' else []))
 J=np.array(inf)
 if tag=='both':
  cols=['forest','method','n']+traits
  k.loc[k.n>=5,cols].to_csv('bayes/effects.csv',index=False)
  for j,name in enumerate(traits):
   L=J[k.n>=5,j+1];G=L@L.T
   np.savetxt('bayes/'+name+'.csv',G,delimiter=',',fmt='%.10g')
 B=pd.get_dummies(k.forest,dtype=float);W=B.values.T/B.values.sum(0)[:,None]
 L=W@J[:,0];M=L@L.T
 pd.DataFrame(M,index=B.columns,columns=B.columns).to_csv('bayes/'+tag+'.csv')
 assert np.allclose(W@k.gap,pd.read_csv('forest31.csv').set_index('forest').loc[B.columns,'sep_both' if tag=='both' else 'sep'])
keys=pd.Index(a.key.unique())
extract(a.reset_index(drop=True),'full');extract(b.reset_index(drop=True),'both')
def kernel_skip(name,tag):return name!="mixed" and tag not in ["pooled","gedi"]
def within(d,tag):
 d=d.groupby(idx).filter(lambda g:len(g)>=3).sort_values(idx).reset_index(drop=True)
 F=block_diag(*(helmert(n) for n in d.groupby(idx).size()))
 K=1-C.loc[d.key,d.key].to_numpy()/66.5
 U=(d.key.values[:,None]==d.key.values).astype(float)
 A=d[traits+['mass']].copy()
 if tag!='pooled':
  z=d.forest.map(pd.read_csv('forest31.csv').set_index('forest').mosaic)
  if tag=='near':
   z=d.forest.map(pd.read_csv('canopy.csv').query('radius==2').set_index('cluster').mosaic)
  z=(z-z.mean())/z.std()
  for j in traits:A[j+'_by_mosaic']=A[j]*z
  if tag in ['fixed','method','near','slope'] or tag.startswith('omit'):
   for j in traits:A[j+'_by_mic']=A[j]*((d.method=='mic').astype(float)-(d.method=='mic').mean())
 if tag=='fixed':
  F=null_space((F@pd.get_dummies(d.key,dtype=float).values).T,rcond=1e-9).T@F
  A=A.iloc[:,4:]
 D=F@np.column_stack((d.q,A))
 # Save sufficient cross-products via eigenbasis for exact fitting
 for name,H in [('mixed',(U+K)/2),('species',U),('phylo',K)]:
  if kernel_skip(name,tag):continue
  if tag=='slope':
   T=d[traits].values
   H=H+.125*(T@T.T)*(d.forest.values[:,None]==d.forest.values)

  w,V=np.linalg.eigh(F@H@F.T)
  assert w.min()>-1e-6
  np.savez_compressed('bayes/'+tag+name+'.npz',w=w.clip(0),D=V.T@D,names=A.columns.to_numpy(str),info=[d.forest.nunique(),len(d),d.key.nunique()])
within(b,'pooled')
within(b[b.forest.isin(pd.read_csv('forest31.csv').dropna(subset=['mosaic']).forest)],'gedi')

g=b[b.forest.isin(pd.read_csv('forest31.csv').dropna(subset=['mosaic']).forest)]
for tag in ['method','slope','fixed']:within(g,tag)
within(g[g.method=='net'],'net')
within(g[g.forest.isin(pd.read_csv('canopy.csv').query('radius==2').cluster)],'near')
for f in g.groupby(idx).size().loc[lambda x:x>=3].index.get_level_values(0).unique():
 within(g[g.forest!=f],'omit_'+f)
