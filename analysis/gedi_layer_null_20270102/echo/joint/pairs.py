import numpy as np,pandas as pd,sys,os
os.chdir('..');sys.path.insert(0,'.')
from model import d,eligible,E
os.chdir('joint')
from scipy.stats import t
s=pd.read_csv('../bats.csv').dropna(subset=['guild']).drop_duplicates('bat')
d['A']=d.log.abs()/np.log(s.overlap).std()
d['W']=d.wing.abs()/s.ratio.std()
def calc(h,k,rep):
 h=eligible(h,rep)
 a=h.A.values;w=h.W.values
 x=np.c_[a,w,h.mass.abs(),h.freq.abs(),h.kin]
 z=abs(E[k]);v=((z-z.mean())/z.std()).loc[h.f].values
 X=np.c_[a*w*v,x*v[:,None],a*w,x,pd.get_dummies(h.block,dtype=float)]
 if rep:X=np.c_[X,pd.get_dummies(h.pair,dtype=float)]
 wt=np.sqrt(1/h.groupby('panel').a.transform('size')/h.groupby('f').m.transform('nunique')).values
 A=X*wt[:,None];r=np.linalg.pinv(A)[0]
 assert np.allclose(r@A,np.eye(1,X.shape[1])[0],atol=1e-6)
 return r@(h.y.abs()*wt)
out=[]
for name,sub in [('all',d),('repeat',d),('capture',d[d.m=='capture']),('acoustic',d[d.m=='acoustic']),('insect',d[d.g.isin(['animal_glean','aerial'])]),('fruit',d[d.g=='fruit'])]:
 rep=name=='repeat';h=eligible(sub,rep)
 for k in (['density','run5','open5','order5','run10','run15'] if name in ['all','repeat'] else ['density','run5']):
  b=calc(h,k,rep)
  v=[calc(h[h.f!=f],k,rep) for f in h.f.unique()]
  df=len(v)-1;se=np.std(v)*np.sqrt(df);a=t.ppf(.975,df)*se
  out.append([name,k,len(v),len(h),h.pair.nunique(),b,b-a,b+a,2*t.sf(abs(b/se),df),min(v),max(v)])
o=pd.DataFrame(out,columns='subset metric forests records pair_methods three lo hi p min max'.split())
o.to_csv('pairs.csv',index=False)
print(o.round(4).to_string(index=False))
