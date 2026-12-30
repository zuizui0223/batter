import pandas as pd,numpy as np
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage,cophenet
from scipy.sparse.csgraph import connected_components
from scipy.stats import rankdata
z=pd.read_csv('../environmental_ou_v1/panel.csv',index_col=0).dropna(subset=['finger','food_height','mass','family','realm'])
trees=np.load('../environmental_ou_v1/trees.npz')
d=pd.read_csv('links.csv');f=pd.read_csv('plants.csv');C=np.load('shared.npz')['C']
H=C.max()-C;np.fill_diagonal(H,0)
for h in [30,60,100]:
 f[str(h)]=connected_components(H<=h,directed=False)[1]
f['h']=f.plant.map(d.groupby('plant').h.first())
def weight(s):
 s=s.copy();s['wt']=1/s.groupby(['bat','unit']).plant.transform('size')/s.groupby('bat').unit.transform('nunique')
 return s.pivot_table(index='bat',columns='plant',values='wt',aggfunc='sum',fill_value=0)
def design(b,adj):
 A=np.c_[np.ones(len(b)),b.mass]
 if adj=='full':A=np.c_[A,pd.get_dummies(b[['family','realm']],dtype=float)]
 return np.eye(len(b))-A@np.linalg.pinv(A)
def pics(b):
 n=len(b);ix=pd.Index(trees['keys']).get_indexer(b.index);assert min(ix)>=0
 for j,c in enumerate(trees['C']):
  h=c[0,0]-c[np.ix_(ix,ix)];np.fill_diagonal(h,0);v=squareform(h,checks=False);L=linkage(v)
  assert np.allclose(cophenet(L),v)
  T=np.r_[np.zeros(n),L[:,2]];u=T*0;D=np.vstack([np.eye(n),np.zeros((n-1,n))]);P=[]
  for i,(l,r,t,_) in enumerate(L,n):
   l,r=int(l),int(r);a=t-T[l]+u[l];e=t-T[r]+u[r]
   D[i]=(e*D[l]+a*D[r])/(a+e);u[i]=a*e/(a+e);P.append((D[l]-D[r])/np.sqrt(a+e))
  yield L[:,2],np.asarray(P)
def cor(x,y):return x@y/(np.linalg.norm(x)*np.linalg.norm(y))
def draws(labels,B,rng):
 idx=np.tile(np.arange(len(labels)),(B,1))
 for v in np.unique(labels):
  i=np.flatnonzero(labels==v)
  if len(i)>1:idx[:,i]=i[np.argsort(rng.random((B,len(i))),axis=1)]
 return idx
if __name__=='__main__':
 rng=np.random.default_rng(20261230);B=4999;out=[];summ=[];coverage=[]
 for name,mask in [('all',f.h.notna()),('mapped',f.match!='missing'),('exact',f.match=='exact'),('noFicus',~f.genus.isin(['ficus'])),('noPiper',~f.genus.isin(['piper'])),('noBoth',~f.genus.isin(['piper','ficus']))]:
  s=d[d.plant.isin(f[mask].plant)];w=weight(s);b=z.loc[w.index];p=f.set_index('plant').loc[w.columns];y=p.h.values;W=w.values
  if name=='all':assert np.max(abs(W@y-b.food_height))<.000051
  coverage.append([name,len(b),b.family.value_counts().get('Pteropodidae',0),len(p),len(s),s.unit.nunique(),(w.gt(0).sum(axis=1)==1).sum()])
  P=list(pics(b))
  for cl in (['genus','30','60','100'] if name in ['all','exact','mapped'] else ['genus','60']):
   if name=='all' and cl!='genus':continue
   labels=p[cl].values;avg=p.groupby(cl).h.transform('mean').values
   Y=y[draws(labels,B,rng)].T
   for adj in ['full','mass']:
    R=design(b,adj);X=R@b.finger.values;M=R@W
    v=[];perms=[]
    for j,(ages,A) in enumerate(P):
     for group,I in [('old',ages>=10),('recent',ages<10)]:
      x=A[I]@X;G=A[I]@M;g=x@G/(x@x);v.append(g)
      # Same denominator, so between and within slopes add exactly
      vals=[cor(x,G@y),cor(x,G@avg),cor(x,G@(y-avg)),g@y,g@avg,g@(y-avg)]
      out.append([name,adj,cl,j,group,len(x),*vals])
    V=np.array(v).reshape(20,2,-1);V=np.concatenate([V,V[:,0:1]-V[:,1:2]],axis=1)
    for k,group in enumerate(['old','recent','old_minus_recent']):
     G=V[:,k];dev=G@(y-avg);null=G@(Y-avg[:,None]);pval=(1+(np.abs(np.median(null,axis=0))>=abs(np.median(dev))-1e-12).sum())/(B+1)
     summ.append([name,adj,cl,group,p[cl].nunique(),(p.groupby(cl).h.transform('size')>1).sum(),np.median(G@y),np.median(G@avg),np.median(dev),np.median((G@avg)/(G@y)),pval])
 raw=pd.DataFrame(out,columns='sample adj clade tree age n r between_r within_r slope between within'.split());raw.to_csv('bytree.csv',index=False)
 a=raw.groupby(['sample','adj','clade','age'])[['n','r','between_r','within_r']].median().reset_index()
 r=pd.DataFrame(summ,columns='sample adj clade age clusters movable total between within fraction p'.split()).merge(a,how='left')
 r.to_csv('summary.csv',index=False);pd.DataFrame(coverage,columns='sample bats ptero plants records units single_plant_bats'.split()).to_csv('coverage.csv',index=False)
 print(r.query("age=='old' and adj=='full'").round(3).to_string(index=False))
