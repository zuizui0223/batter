"""Does the PC1 term change the *amount* of stretching?"""
from latent import *
E=pd.read_csv('pc7_dyads.csv').query('stable==1').copy()
lookup=pd.MultiIndex.from_frame(a[['f','p','key']])
def loc(k,j):
 return lookup.get_indexer(pd.MultiIndex.from_frame(E[['f'+j,'p'+j,k]]))
i1,i2,j1,j2=[loc(k,j) for k,j in [('a','1'),('b','1'),('a','2'),('b','2')]]
w=1/E.groupby(['f1','f2','p1','p2']).a.transform('size')
w=w/w.groupby([E.f1,E.f2]).transform('sum');w=(w/w.sum()).values
def shift(x):
 q=expit(x)
 return abs(q[:,j1]-q[:,j2])-abs(q[:,i1]-q[:,i2])
out=[]
for model,rho in configs:
 if model in ['constant','control','free']:continue
 X=design(model)
 x=np.load(file(model,rho))['draw'].astype(float)
 x=x.reshape(-1,x.shape[-1])
 shiftterm=x[:,33:34]*X[:,32]
 for random in [False,True]:
  et=x[:,1:1+X.shape[1]]@X.T
  if random:et+=x[:,1+X.shape[1]:][:,idx]
  d1=shift(et);d0=shift(et-shiftterm)
  for name,u in [('net_magnitude',(abs(d1)-abs(d0))@w),('absolute_effect',abs(d1-d0)@w)]:
   out.append([model,rho,random,name,*np.percentile(u,[2.5,50,97.5]),(u>0).mean()])
r=pd.DataFrame(out,columns='model rho cell_effects term lo median hi positive'.split())
r.to_csv('latent_contrast.csv',index=False)
print(r.query('rho==.02 and model=="full"').round(4))
