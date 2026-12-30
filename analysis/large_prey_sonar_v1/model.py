from spatial import *
from scipy.stats import t as student
import sys
sys.path.insert(0,'../sonar_climate_v1')
from physics import absorption,solve
s=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0).loc[r['keys']]
z=pd.read_csv('life.csv');u=pd.read_csv('uk.csv');c=pd.read_csv('../prey_sonar_v1/cells.csv.gz')
rain=pd.read_csv('../eco_sonar_v1/cells.csv.gz').rain
eco=pd.read_csv('../eco_sonar_v1/legend.csv')
pt=np.load('../eco_sonar_v1/points.npz')['ids']
realm=[]
for row in pt:
 a=eco.REALM.iloc[row[row>=0]].dropna()
 realm.append(a.mode().iloc[0] if len(a) else 'other')
z['realm']=z.cell.map(dict(enumerate(realm)))
z.groupby('realm').agg({'SITE':'size','cell':'nunique','insect':'count','days':'sum'}).to_csv('realms.csv')
T=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float)
rng=np.random.default_rng(329)
out=[]
def run(tag,d,y,o,panel='insect'):
 h=d.copy()
 h['scarce']=-np.log(h[y]);h['open']=-h[o]
 h=h.replace([np.inf,-np.inf],np.nan).dropna(subset=['scarce','open','cell'])
 v=h.groupby('cell')[['scarce','open']].mean()
 sel=((s.diet_invertebrate_pct>=90)&s.diet_primary) if panel!='aerial' else s.foraging_group=='aerial'
 if panel=='direct':sel&=s.direct==1
 m=r['mask'][sel.values][:,v.index.astype(int)].T.astype(float)
 ok=(m.sum(1)>=3)&np.isfinite(c.low.values[v.index.astype(int)])
 v=v[ok];m=m[ok];cell=v.index.astype(int);use=m.sum(0)>0;m=m[:,use];m/=m.sum(1)[:,None];t=s[sel][use]
 if len(cell)<7:return
 def scale(x):return (x-x.mean())/x.std()
 a,b=scale(v.scarce.values),scale(v.open.values)
 x=np.c_[np.ones(len(v)),a,b]
 if not tag.startswith('UK'):
  x=np.c_[x,pd.get_dummies(pd.Series(realm).iloc[cell],drop_first=True,dtype=float).values,scale(abs(r['lat'][cell])),scale(rain.values[cell])]
 X=np.c_[x,scale(a*b)]
 df=len(v)-np.linalg.matrix_rank(X)
 if df<3:return
 P=np.linalg.pinv(X);A=P[-1]
 block=t.index.str.split('_').str[0]
 perm=np.tile(np.arange(len(t)),(4999,1));nn=0
 for g in pd.unique(block):
  ix=np.flatnonzero(block==g)
  if len(ix)<2:continue
  nn+=len(ix);perm[:,ix]=ix[np.argsort(rng.random((len(perm),len(ix))),axis=1)]
 W=T[:,cell];ii,jj=np.where(W[:,:,0]>=283.15)
 def area(f,small):
  l=40*np.log10(min(1,f/50)) if small else 0
  return np.bincount(jj,weights=solve(absorption(f*1000,*W[ii,jj].T),50+l)**2)/np.bincount(jj)
 ref=area(50,0)
 for mode in ['voice','area','small']:
  V=np.broadcast_to(t.voice_low.values,m.shape) if mode=='voice' else np.array([area(f,mode=='small')/ref for f in t.freq]).T
  Y=(m*V).sum(1);B=P@Y;e=Y-X@B
  if Y.std()<1e-10:continue
  se=np.linalg.norm(A*e/(1-np.diag(X@P)).clip(.00001))
  Q=m.T@(A[:,None]*V)
  null=Q[np.arange(len(t)),perm].sum(1);mu=null.mean()
  assert np.isclose(B[-1],np.trace(Q))
  out.append([tag,panel,y,o,mode,h[h.cell.isin(cell)].shape[0],len(cell),len(t),nn,B[-1],mu,(B[-1]-mu)/Y.std(),(1+sum(abs(null-mu)>=abs(B[-1]-mu)-1e-10))/5000,2*student.sf(abs(B[-1]/se),df)])
for panel in ['insect','direct','aerial']:
 for o in ['cover3','stems']:run('Life',z,'daily',o,panel)
for name,d,y in [('fullYear',z[z.months==12],'daily'),('summer',z,'summer'),('noMG',z[~z.kind.str.contains('madagascar')],'daily'),('nineMonths',z[z.months>=9],'daily')]:run(name,d,y,'cover3')
for j in [12,15,18,20,25]:
 for unit in ['n','mg']:
  key=unit+str(j);u[key]=u[key]/u.SPERIOD_D
  run('UK',u,key,'cover3')
pd.DataFrame(out,columns='tag panel scarcity openness mode sites cells species exchangeable b null_b standardized_excess genus_p hc3_p'.split()).to_csv('models.csv',index=False)
