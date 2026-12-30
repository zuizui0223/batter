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
score=ct.CDLL('./epoch.so').score
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
score.argtypes=[ct.c_int,arr,arr,*([ct.c_double]*3),ct.c_int,ct.c_int,*([ct.c_double]*3),arr];score.restype=ct.c_double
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
  X=np.column_stack((X,z.climate_breadth));xs=xs+["breadth"]
  for name,b in [('climate',X[:,:3]),('veg',X[:,3:6])]:
   w=np.linalg.svd(b,0)[2][0];X=np.column_stack((X,b@w*np.sign(w[0])));xs=xs+[name]
 Z=np.c_[Y,X];Z=m.std(Z-A@(A.T@Z))
 return L,z,dict(zip(ys+xs,Z.T))
def pairs(tag):
 if tag.startswith('sound'):
  return [(t,x) for t in m.sound for x in ['climate','rain','veg','breadth']]
 return [('finger',{'capture':'capture','fruit':'food_height','acoustic':'acoustic'}[tag])]
def fit(arg):
 tag,j,adj,cut=arg
 L,z,Z=inputs(tag,j,adj);n=len(z);out=[];o=np.zeros(2)
 for t,x in pairs(tag):
  Y=np.column_stack([Z[t],Z[x]]);assert np.isfinite(Y).all()
  def val(a,b,old=0,recent=0,ko=0,kr=0,r=0):
   return score(n,L,Y,a,b,cut,old,recent,ko,kr,r,o)
  rates=np.log(2.)/2.**np.arange(-3,9)
  a=min(rates,key=lambda v:val(v,1.));b=min(rates,key=lambda v:val(1.,v))
  start={}
  for typ in ['S','T','N','TN','NT','TT','NN']:
   old='SNT'.index(typ[0]);recent='SNT'.index(typ[-1])
   def fun(u):
    return val(a,b,old,recent,u[1] if old else 0.,u[-1] if old else 0.,u[0])
   if typ=='S':init=[[0.]]
   elif len(typ)==1:init=[[start['S'][0],0.]]
   else:init=[[start[k][0],start[k][1] if k==typ[0] else 0.,start[k][1] if k==typ[1] else 0.] for k in set(typ)]
   fits=[minimize(fun,u,method='L-BFGS-B',bounds=[(-.98,.98)]+[(-2.,2.)]*(len(u)-1),options={'ftol':1e-10,'maxls':50}) for u in init]
   f=min(fits,key=lambda v:v.fun);u=start[typ]=f.x
   dev=fun(u);k=4+len(u)
   out.append([tag,j,adj,cut,t,x,n,typ,dev,dev+m.penalty(n,k),f.success,np.log(2)/a,np.log(2)/b,u[0],u[1] if old else 0.,u[-1] if old else 0.,*o])
 return out
cols='tag tree adj cut trait niche n model dev aicc ok half_t half_n rho old recent sd_t sd_n'.split()
if __name__=='__main__':
 mode=sys.argv[1]
 tasks=[(t,j,a,c) for j in (range(20) if mode=='main' else range(0,20,4)) for t in ['capture','fruit','acoustic','sound'] for a,c in ([('full',10)] if mode=='main' else [('mass',10),('full',5),('full',20)])]
 with Pool(4) as pool:
  for i,rows in enumerate(pool.imap(fit,tasks)):
   pd.DataFrame(rows,columns=cols).to_csv(mode+'.csv',mode='a' if i else 'w',header=i==0,index=False)
