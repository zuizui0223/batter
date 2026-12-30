from model import *
from scipy.integrate import quad
def load(f):return pd.read_csv(f,keep_default_na=False,na_values=[''])
d=pd.concat([load(k+'.csv') for k in ['main','extra']])
assert np.isfinite(d.aicc).all()
assert len(d.groupby(['panel','scenario','trait','model','env']).size().unique())==1
assert d.groupby(['panel','scenario','trait','model','env']).tree.nunique().min()==20
for g in [0,np.log(2)/7]:
 for a in np.log(2)/halves:
  c=np.array([[66.52,50],[50,66.52]])
  f=lambda u:np.exp(-g*u)
  w=lambda u:a/(a-g)*(np.exp(-g*u)-np.exp(-a*u))
  I=quad(lambda t:f(t)*w(t),16.52,66.52)[0]
  assert abs(I-a/(a-g)*(kern(c,2*g)-kern(c,a+g))[0,1])<1e-7
for tag in d.panel.unique():
 z,ys,xs,sub,A,X,Y=data(tag)
 assert set(z.index)==set(load('members.csv').query('panel==@tag').species)
 for model,sc in [('OU','BM'),('BM','BM'),('IID','BM')]:
  rows=d[(d.panel==tag)&(d.model==model)&(d.scenario==sc)&(d.tree==0)]
  idx=keys.get_indexer(z.index);C=Cs[0][np.ix_(idx,idx)]
  for r in rows.itertuples():
   a=np.log(2)/r.half if model=='OU' else 0
   B=design(C,history(C,X,0),0,a) if model=='OU' else X
   K=kern(C,2*a);V=K/K[0,0]*(1-r.noise)+r.noise*np.eye(len(z))
   W=np.c_[A,B[:,[xs.index(k) for k in sub[r.env]]]]
   y=Y[:,ys.index(r.trait)];J=np.linalg.solve(V,W);b=np.linalg.solve(J.T@W,J.T@y);e=y-W@b
   assert np.isclose(len(z)*np.log(e@np.linalg.solve(V,e)/len(z))+np.linalg.slogdet(V)[1],r.dev,atol=1e-6)
   assert np.allclose(b[A.shape[1]:],[getattr(r,k) for k in sub[r.env]],rtol=1e-4,atol=1e-6)
print('kernel quadrature, cohorts, direct GLS, finite criteria and tree counts verified',len(d))
