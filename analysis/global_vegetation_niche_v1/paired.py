import pandas as pd,numpy as np
from scipy.stats import t,rankdata
from scipy.linalg import solve_triangular
from scipy.stats import false_discovery_control
d=pd.read_csv('atlas.csv.gz').set_index('accepted_key').join(pd.read_csv('vegetation.csv',index_col=0).drop(columns=['range_cells','phylacine_name'])).rename(columns=dict(peak_frequency_khz='peak',call_duration_ms='duration',digit_ratio='digit',aspect_ratio='aspect',wing_loading_N_m2='loading',mass_g='mass',bio12_mean='rain',bio1_mean='temp',diet_fruit_pct='fruit',diet_invertebrate_pct='invert'))
d=d[d.eligible.eq(True)].copy()
d['open']=1-d.trees
d['short']=-d.height;d['sparse']=-d.lai
p=np.load('phylo.npz');C=pd.DataFrame(p['cor'],index=p['accepted_key'],columns=p['accepted_key'])
v=pd.read_csv('community.csv').query('not rank_only')
traits=['peak','duration','digit','aspect','loading','mass']
niches=['rain','temp','fruit','invert','open','short','sparse']
out=[];members=[];contr=[]
def calc(q,T,Y,lam=.5,region=True,extra=[]):
 n=len(q);K=C.loc[q.index,q.index].values
 L=np.linalg.cholesky((1-lam)*np.eye(n)+lam*K)
 X=np.ones((n,1))
 if region:X=np.c_[X,pd.get_dummies(q.realm,drop_first=True,dtype=float).values]
 if extra:X=np.c_[X,rankdata(q[extra],axis=0)]
 Z=solve_triangular(L,np.c_[X,rankdata(q[T+Y],axis=0)],lower=True)
 A=Z[:,:X.shape[1]];B=Z[:,X.shape[1]:]
 R=B-A@np.linalg.lstsq(A,B,rcond=None)[0]
 def corr(h):
  z=h/np.where(np.linalg.norm(h,axis=0)>1e-8,np.linalg.norm(h,axis=0),np.nan)
  return z.T@z
 a=corr(R);mass=R[:,T.index('mass')]
 b=corr(R-np.outer(mass,mass@R/(mass@mass)))
 b[T.index('mass')]=a[T.index('mass')]
 df=n-np.linalg.matrix_rank(A)-2
 return b[:len(T),len(T):],df
m=pd.read_csv('members.csv',index_col=0)
rows=[]
for panel in ['capture','acoustic']:
 q=m.query('panel==@panel')
 axes=niches+['upper']
 def delta(z):
  r,_=calc(z,traits,axes)
  return np.abs(r[:,-1,None])-np.abs(r[:,:-1])
 est=delta(q)
 for cluster in ['genus','species']:
  ids=q.genus if cluster=='genus' else q.index
  jk=np.stack([delta(q[ids!=g]) for g in ids.unique()])
  err=jk.std(axis=0)*np.sqrt(len(jk)-1)
  for i,x in enumerate(traits):
   for j,y in enumerate(niches):
    a,b=est[i,j],err[i,j]
    rows.append([panel,cluster,x,y,a,b,a-1.96*b,a+1.96*b])
pd.DataFrame(rows,columns='panel jackknife trait comparison abs_upper_minus_abs_other se lo hi'.split()).to_csv('paired.csv',index=False)
