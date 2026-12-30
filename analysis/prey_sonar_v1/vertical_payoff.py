from spatial import *
import sys
sys.path.insert(0,'../sonar_climate_v1')
from physics import absorption,solve
z=pd.read_csv('matched.csv').query('filter=="all" and shots>=30').copy();z['closed']=1-z.gap
s=pd.read_csv('species.csv',index_col=0).loc[r['keys']]
T=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float)
rng=np.random.default_rng(3613);out=[]
for tag,sel in [('insect',(s.diet_invertebrate_pct>=90)&s.diet_primary),('aerial',s.foraging_group=='aerial')]:
 for o in ['closed','lower','mid','upper']:
  d=z.groupby(['DataSource_ID','cell'])[[tag,o,'sparse']].mean().dropna().reset_index()
  d=d[d.groupby('DataSource_ID').cell.transform('size')>=2].reset_index(drop=True)
  cell=d.cell.astype(int).values
  G=pd.get_dummies(d.DataSource_ID,dtype=float).values;C=np.eye(len(d))-G@np.linalg.pinv(G)
  def scale(v):
   a=C@np.array(v);return a/a.std()
  a,b=scale(d['sparse']),-scale(d[o])
  X=np.array([a,b,scale(a*b)]).T
  m=r['mask'][sel.values][:,cell].T.astype(float);u=m.sum(0)>0
  m=m[:,u];m/=m.sum(1)[:,None];t=s[sel][u].copy()
  g=t.index.str.split('_').str[0]
  perm=np.tile(np.arange(len(t)),(4999,1))
  for q in pd.unique(g):
   ix=np.flatnonzero(g==q)
   if len(ix)>1:perm[:,ix]=ix[np.argsort(rng.random((len(perm),len(ix))),axis=1)]
  temps=T[:,cell];ii,jj=np.where(temps[:,:,0]>=283.15)
  assert len(set(jj))==len(cell)
  def avg(x):return np.bincount(jj,weights=x)/np.bincount(jj)
  f=t.freq.values
  for small in [0,1]:
   def sweep(hz):
    loss=40*np.log10(min(1,hz/50)) if small else 0
    return avg(solve(absorption(hz*1000,*temps[ii,jj].T),50+loss)**2)
   V=np.array([sweep(hz)/sweep(50) for hz in f]).T
   # Mean relative search cross-section across predicted members of the local species pool
   A=(np.linalg.pinv(X)@C)[2]
   Q=m.T@(A[:,None]*V)
   stat=np.trace(Q);null=Q[np.arange(len(t)),perm].sum(1);mu=null.mean()
   out.append([tag,o,small,len(t),len(set(cell)),stat,mu,stat-mu,(1+sum(null>=stat-1e-10))/5000,(1+sum(abs(null-mu)>=abs(stat-mu)-1e-10))/5000])
p=pd.DataFrame(out,columns='panel density small species cells interaction null_mean excess positive_p two_sided'.split())
p.to_csv('vertical_payoff.csv',index=False);print(p.round(4).to_string(index=False))
