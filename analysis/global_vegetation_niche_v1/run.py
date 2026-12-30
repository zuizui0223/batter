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
for panel,T in [('six',traits),('wide',[x for x in traits if x!='digit']),('highcoverage',traits),('measured_calls',traits),('no_CF_families',traits),('capture',traits),('acoustic',traits)]:
 q=d.dropna(subset=T+niches).copy();Y=niches.copy()
 if panel=='highcoverage':q=q[q.coverage>=.8]
 if panel=='measured_calls':q=q[q.peak_frequency_khz_basis=='median of measured sources']
 if panel=='no_CF_families':q=q[~q.family.isin(['Hipposideridae','Rhinolophidae','Rhinonycteridae'])]
 nf=0
 if panel in ['capture','acoustic']:
  u=v[(v.method==panel)&v.bat.isin(q.index)].copy()
  u=u[u.groupby('forest').bat.transform('size')>=2].copy()
  u['upper']=u.upper_share-u.groupby('forest').upper_share.transform('mean')
  nf=u.forest.nunique();q=q.join(u.groupby('bat').upper.mean(),how='inner');Y+=['upper']
  u.to_csv(panel+'_records.csv',index=False)
 print(panel,len(q),nf,q.family.nunique(),q.genus.nunique(),q.realm.nunique())
 members.append(q[T+Y+['family','genus','realm']].assign(panel=panel))
 for model,lam,reg,extra in [('main',.5,True,[]),('raw',0,False,[]),('region',0,True,[]),('strong',.9,True,[]),('climate',.5,True,['rain','temp']),('vegetation',.5,True,['open','short','sparse'])]:
  axes=[y for y in Y if y not in extra]
  R,df=calc(q,T,axes,lam,reg,extra)
  for i,x in enumerate(T):
   for j,y in enumerate(axes):
    r=R[i,j];f=df+int(x=='mass')
    out.append([panel,model,len(q),nf,x,y,r,f,2*t.sf(abs(r)*np.sqrt(f/max(1-r*r,1e-12)),f)])
 if panel in ['six','wide']:
  r,_=calc(q,T,Y)
  jack=np.stack([calc(q[q.genus!=g],T,Y)[0] for g in q.genus.unique()])
  for i,x in enumerate(T[:2]):
   for k,w in enumerate(T[2:-1],2):
    for j,y in enumerate(Y):
     delta=abs(r[i,j])-abs(r[k,j]);a=abs(jack[:,i,j])-abs(jack[:,k,j])
     se=a.std()*np.sqrt(len(a)-1)
     contr.append([panel,x,w,y,delta,se,delta-1.96*se,delta+1.96*se])
r=pd.DataFrame(out,columns='panel model bats forests trait niche r df p'.split())
r['q']=r.groupby(['panel','model']).p.transform(lambda x:false_discovery_control(x.fillna(1)))
r.to_csv('effects.csv',index=False)
pd.concat(members).to_csv('members.csv')
pd.DataFrame(contr,columns='panel acoustic wing niche abs_diff jack_se lo hi'.split()).to_csv('contrasts.csv',index=False)
for k in ['six','wide','capture','acoustic']:
 a=r.query("panel==@k and model=='main'")
 print(a.pivot(index='trait',columns='niche',values='r').round(2))
 print(a[a.q<.05][['trait','niche','r','q']].round(4))
