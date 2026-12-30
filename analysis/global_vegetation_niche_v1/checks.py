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
members=pd.read_csv('members.csv',index_col=0)
rows=[]
for panel in ['six','wide','capture','acoustic']:
 q=members.query('panel==@panel').copy()
 T=[x for x in traits if q[x].notna().all()]
 Y=niches+(['upper'] if 'upper' in q and q.upper.notna().all() else [])
 for variant in ['family','other_traits','omitPhyllostomidae','phyllostomids','plantfree','observed_both','habitat','raincontrol']:
  a=q.copy()
  if variant=='omitPhyllostomidae':a=a[a.family!='Phyllostomidae']
  if variant=='phyllostomids':a=a[a.family=='Phyllostomidae']
  if variant=='plantfree':a=a[a.invert>=70]
  if variant=='observed_both':a=a.loc[d.loc[a.index,['peak_frequency_khz_basis','call_duration_ms_basis']].eq('median of measured sources').all(axis=1)]
  if len(a)<12:continue
  X=pd.get_dummies(a.realm,dtype=float).values
  if variant in ['family']:X=np.c_[X,pd.get_dummies(a.family,dtype=float).values]
  L=np.linalg.cholesky(.5*np.eye(len(a))+.5*C.loc[a.index,a.index].values)
  for x in T:
   cov=[w for w in T if w!=x and (w=='mass' or variant=='other_traits')]
   if variant=='habitat':cov+=['rain','temp','open','short','sparse','fruit','invert']
   if variant=='raincontrol':cov+=['rain','temp']
   cov=[w for w in cov if a[w].nunique()>1]
   y=[w for w in Y if w not in cov and a[w].nunique()>1]
   if not y:continue
   B=np.c_[X,a[cov].rank().values];df=len(a)-np.linalg.matrix_rank(B)-1
   if df<5:continue
   B=solve_triangular(L,B,lower=True);R=solve_triangular(L,a[[x]+y].rank().values,lower=True);R-=B@np.linalg.lstsq(B,R,rcond=None)[0]
   R/=np.where(np.linalg.norm(R,axis=0)>1e-8,np.linalg.norm(R,axis=0),np.nan)
   for w,r in zip(y,R[:,0]@R[:,1:]):rows.append([panel,variant,len(a),x,w,r,df])
pd.DataFrame(rows,columns='panel variant n trait niche r df'.split()).to_csv('checks.csv',index=False)
rob=[]
for panel in ['capture','acoustic']:
 q=members.query('panel==@panel').copy()
 u=pd.read_csv(panel+'_records.csv')
 def strat(s):
  s=s[s.groupby('forest').bat.transform('size')>=2].copy()
  a=q.loc[s.bat];n=len(a);G=pd.get_dummies(s.forest,dtype=float).values
  K=C.loc[s.bat,s.bat].values;I=(s.bat.values[:,None]==s.bat.values).astype(float)
  L=np.linalg.cholesky(.5*np.eye(n)+.25*K+.25*I)
  for joint in [False,True]:
   for x in ['digit','peak','duration','aspect','loading']:
    co=[w for w in traits if w!=x and (joint or w=='mass')]
    B=np.c_[G,pd.get_dummies(a.realm,dtype=float).values,q[co].rank().loc[s.bat].values]
    W=solve_triangular(L,B,lower=True);R=solve_triangular(L,np.c_[q[x].rank().loc[s.bat],s.upper_share],lower=True);R-=W@np.linalg.lstsq(W,R,rcond=None)[0]
    yield [joint,x,(R[:,0]@R[:,1])/np.prod(np.linalg.norm(R,axis=0))]
 for drop in ['none']+list(u.forest.unique()):
  for a,b,c in strat(u[u.forest!=drop]):rob.append([panel,drop,a,b,c])
pd.DataFrame(rob,columns='panel omitted joint trait r'.split()).to_csv('forest_checks.csv',index=False)
