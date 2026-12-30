import os,sys,ctypes as ct
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,cophenet
from scipy.spatial.distance import squareform
from scipy.optimize import minimize
from multiprocessing import Pool
os.chdir('../environmental_ou_v1')
sys.path.insert(0,os.getcwd())
import model as m
os.chdir(os.path.dirname(os.path.abspath(__file__)))
score=ct.CDLL('./like.so').score
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
score.argtypes=[ct.c_int,arr,arr,arr,ct.c_double];score.restype=ct.c_double
mods={'ind':[],'shared':[6],'NtoT':[4],'TtoN':[5],'NtoT_S':[4,6],'TtoN_S':[5,6],'both':[4,5],'both_S':[4,5,6]}
def inputs(tag,j,adj='full'):
 os.chdir('../environmental_ou_v1')
 z,ys,xs,_,A,X,Y=m.data(tag)
 os.chdir(os.path.dirname(os.path.abspath(__file__)))
 ix=m.keys.get_indexer(z.index);assert ix.min()>=0 and len(ix)<1024
 C=m.Cs[j][np.ix_(ix,ix)]
 H=C[0,0]-C;np.fill_diagonal(H,0)
 v=squareform(H,checks=False);L=linkage(v,method='single')
 assert np.allclose(cophenet(L),v,atol=1e-6)
 if adj=='mass':A=np.linalg.qr(np.c_[np.ones(len(z)),z.mass])[0]
 if tag.startswith('sound'):
  for name,b in [('climate',X[:,:3]),('veg',X[:,3:])]:
   w=np.linalg.svd(b,0)[2][0];X=np.column_stack((X,b@w*np.sign(w[0])));xs=xs+[name]
 Z=np.c_[Y,X];Z=m.std(Z-A@(A.T@Z))
 return L,dict(zip(ys+xs,Z.T))
def fit(arg):
 tag,j,adj,eta=arg;L,Z=inputs(tag,j,adj);out=[]
 pairs=[('finger',{'capture':'capture','acoustic':'acoustic','fruit':'food_height'}.get(tag))]
 if tag.startswith('sound'):pairs=[(t,x) for t in m.sound for x in ['climate','veg','rain']]
 for t,x in pairs:
  Y=np.column_stack([Z[t],Z[x]]);n=len(Y);sol={}
  for name,extra in mods.items():
   sel=[0,1,2,3]+extra
   def fun(u):
    p=np.zeros(7);p[sel]=u
    return score(n,L,Y,p,eta)
   bounds=[(-6,2.5)]*2+[(-6,3)]*2+[(-.97,.97) if k<6 else (-2.5,2.5) for k in extra]
   starts=[np.array([s,s,(s+.693)/2,(s+.693)/2,0.,0.,0.]) for s in [-3.,0.]]
   if sol:starts=[min((v for key,v in sol.items() if set(mods[key])<=set(extra)),key=lambda v:v[0])[1],starts[0]]
   fits=[minimize(fun,u[sel],bounds=bounds,method='L-BFGS-B',options={'ftol':1e-10,'maxiter':200}) for u in starts]
   f=min(fits,key=lambda r:r.fun);p=np.zeros(7);p[sel]=f.x;sol[name]=(f.fun,p)
   k=len(sel)
   out.append([tag,j,adj,eta,t,x,n,name,f.fun,f.fun+m.penalty(n,k),f.success,*p])
 return out
cols='tag tree adj eta trait niche n model dev aicc ok la lb lq lr c d z'.split()
if __name__=='__main__':
 mode=sys.argv[1];tasks=[(t,j,a,e) for j in (range(20) if mode=='base' else range(0,20,4)) for t in (['capture','fruit','sound','acoustic'] if mode=='base' else ['sound_measured','sound_core'] if mode=='subset' else ['capture','fruit','sound']) for a,e in ([('full',0.)] if mode!='sens' else [('mass',0.),('full',.25)])]
 with Pool(7) as pool:
  for i,rows in enumerate(pool.imap(fit,tasks)):
   pd.DataFrame(rows,columns=cols).to_csv(mode+'.csv',mode='a' if i else 'w',header=i==0,index=False)
