from spatial import *
import itertools,sys
sys.path.insert(0,'../sonar_climate_v1')
from physics import solve,absorption
# conditional comparison of small and large fractions
s=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0).loc[r['keys']]
u=pd.read_csv('uk.csv')
T=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float)
sel=(s.diet_invertebrate_pct>=90)&s.diet_primary
v=u.groupby('cell').mean(numeric_only=True)
m=r['mask'][sel.values][:,v.index].T.astype(float);use=m.sum(0)>0
m=m[:,use];m/=m.sum(1)[:,None];t=s[sel][use]
W=T[:,v.index];ii,jj=np.where(W[:,:,0]>=283.15)
def area(f):return np.bincount(jj,weights=solve(absorption(f*1000,*W[ii,jj].T))**2)/np.bincount(jj)
V=np.array([area(f)/area(50) for f in t.freq]).T
groups=t.groupby(t.index.str.split('_').str[0]).indices
perm=np.array([np.concatenate(p) for p in itertools.product(*[itertools.permutations(i) for i in groups.values()])])[:,np.argsort(np.concatenate(list(groups.values())))]
def scale(x):return (x-x.mean())/x.std()
out=[]
for kind,total in [('n','matched'),('mg','mg')]:
 for j in [12,15,18,20,25]:
  large=u[kind+str(j)];sm=u[total]-large
  for typ,amount in [('large',large/u.SPERIOD_D),('small',sm/u.SPERIOD_D),('fraction',large/u[total])]:
   a=scale(-np.log(amount).groupby(u.cell).mean().values)
   b=scale(-v.cover3.values);X=np.c_[np.ones(len(a)),a,b,scale(a*b)]
   for mode,H in [('voice',np.broadcast_to(t.voice_low.values,m.shape)),('area',V)]:
    A=np.linalg.pinv(X)[-1]
    Q=m.T@(A[:,None]*H)
    null=Q[np.arange(len(t)),perm].sum(1);mu=null.mean();stat=np.trace(Q)
    out.append([kind,j,typ,mode,len(perm),stat,mu,stat-mu,np.mean(abs(null-mu)>=abs(stat-mu)-1e-10)])
a=pd.DataFrame(out,columns='unit cutoff group mode permutations b null_b excess exact_p'.split())
a.to_csv('exact.csv',index=False)
print(a.query('cutoff==20').round(4))
print(u[['SPERIOD_D','VALUE','matched','n20','mg20','mg']].sum(),(u.n20/u.SPERIOD_D).describe())
