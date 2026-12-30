"""OU tracking along conditional mean environmental histories, time in Myr."""
import numpy as np,pandas as pd
from scipy.linalg import cholesky,cho_solve,solve_triangular
from pathlib import Path
import sys
D=pd.read_csv('panel.csv',index_col=0)
trees=np.load('trees.npz' if Path('trees.npz').exists() else '../evo/trees.npz')
keys=pd.Index(trees['keys']);Cs=trees['C']
clim=['rain','cold_winter','season'];veg=['trees','height','lai'];sound=['voice_low','voice_long']
halves=2.**np.arange(-8,11,dtype=float)
def cohort(tag):
 t=tag.split('_')[0]
 z=D.copy()
 if t=='sound':
  ys=sound; xs=clim+veg; sub={'climate':clim,'vegetation':veg,'both':xs}
  if 'core' in tag:z=z.loc[pd.read_csv('core.csv').species]
 elif t=='joint':
  ys=['finger'];xs=['capture','food_height'];sub={'capture':xs[:1],'food':xs[1:],'both':xs}
 else:
  ys=['finger'];xs=[t if t!='fruit' else 'food_height'];sub={'env':xs}
 if 'phyllo' in tag:z=z[z.family=='Phyllostomidae']
 if 'ptero' in tag:z=z[z.family=='Pteropodidae']
 if 'measured' in tag:z=z[z.direct==1]
 z=z.dropna(subset=ys+xs+['mass','family','realm'])
 return z,ys,xs,{'null':[],**sub}
def std(x):
 return (x-x.mean(axis=0))/x.std(axis=0)
def data(tag):
 z,ys,xs,sub=cohort(tag)
 ctr=['family','realm'] if 'simple' not in tag else ['family']
 if tag=='joint':ctr=[]
 A=np.c_[np.ones(len(z)),std(z.mass.values)]
 if ctr:A=np.c_[A,pd.get_dummies(z[ctr],dtype=float).values]
 u,s,_=np.linalg.svd(A,full_matrices=False);A=u[:,s>1e-7]
 return z,ys,xs,sub,A,std(z[xs].values),std(z[ys].values)
def kern(C,k):
 H=C[0,0]
 return C if k==0 else np.exp(-k*(H-C))*(-np.expm1(-k*C))/k
def history(C,X,g,eta=0):
 K=kern(C,2*g)
 V=K+np.eye(len(C))*K[0,0]*eta
 L=cholesky(V,lower=True)
 Z=cho_solve((L,True),np.c_[np.ones(len(X)),X])
 mean=Z[:,1:].sum(0)/Z[:,0].sum()
 return K,Z[:,1:]-np.outer(Z[:,0],mean),L
def design(C,HX,g,a):
 K,B,L=HX
 return a/(a-g)*((K-kern(C,g+a))@B)
def penalty(n,k):
 return 2*k+2*k*(k+1)/(n-k-1) if n>k+1 else np.inf
def fit(tag,scenario,nt=20):
 z,ys,xs,sub,A,X,Y=data(tag);n,p=A.shape
 idx=keys.get_indexer(z.index);assert min(idx)>=0
 g=np.log(2)/7 if scenario=='OU7' else 0.
 eta=.2 if scenario=='tips' else 0.
 rows=[];prof=[]
 for j,c in enumerate(Cs[:nt]):
  C=c[np.ix_(idx,idx)];E=history(C,X,g,eta)
  I=np.eye(n)
  for half in np.r_[halves,np.inf,0.]:
   typ='OU' if 0<half<np.inf else ('BM' if half else 'IID')
   a=np.log(2)/half if typ=='OU' else 0
   K=kern(C,2*a);K=K/K[0,0]
   B=design(C,E,g,a) if typ=='OU' else X
   for noise in ([1.] if typ=='IID' else [0.,.05,.15,.35,.6,.85]):
    L=cholesky(K*(1-noise)+I*noise,lower=True,check_finite=False)
    ld=2*np.log(L.diagonal()).sum()
    W=solve_triangular(L,np.c_[A,B,Y],lower=True,check_finite=False)
    for label,ls in sub.items():
     sel=list(range(p))+[p+xs.index(v) for v in ls];x=W[:,sel];y=W[:,-len(ys):]
     beta,_,rk,_=np.linalg.lstsq(x,y,rcond=1e-10)
     if rk!=len(sel):continue
     v=((y-x@beta)**2).mean(0)
     k=rk+1+(typ=='OU')+(0<noise<1)
     dev=n*np.log(v)+ld
     for i,target in enumerate(ys):
      out=dict(panel=tag,scenario=scenario,n=n,tree=j,trait=target,model=typ,env=label,half=half,noise=noise,k=k,aicc=dev[i]+penalty(n,k),dev=dev[i])
      out.update({l:beta[p+b,i] for b,l in enumerate(ls)})
      rows.append(out)
 f=pd.DataFrame(rows)
 gr=['panel','scenario','n','tree','trait','model','env']
 best=f.loc[f.groupby(gr).aicc.idxmin()].copy()
 pure=f[(f.model=='OU')&(f.noise==0)].copy()
 b=pure.loc[pure.groupby(gr).aicc.idxmin()].copy();b['model']='OU_only'
 best=pd.concat([best,b])
 profile=f.query("model=='OU'").groupby(gr+['half'],as_index=False).aicc.min()
 return best,profile
if __name__=='__main__':
 mode=sys.argv[1];out=[];pf=[]
 jobs={'main':[(k,'BM') for k in 'capture fruit acoustic sound_core sound'.split()],
 'extra':[(k,s) for k in ['capture','fruit','sound_core'] for s in ['tips','OU7']]+[(k,'BM') for k in 'capture_phyllo fruit_phyllo fruit_ptero sound_measured joint'.split()]}
 for tag,sc in jobs[mode]:
  print(tag,sc,len(cohort(tag)[0]),flush=True)
  b,f=fit(tag,sc);out.append(b);pf.append(f)
  pd.concat(out).to_csv(mode+'.csv',index=False)
  pd.concat(pf).to_csv(mode+'_profile.csv.gz',index=False,compression={'method':'gzip','mtime':0})
