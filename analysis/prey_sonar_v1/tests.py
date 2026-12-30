import pandas as pd,numpy as np,itertools
from scipy.stats import false_discovery_control
s=pd.read_csv('sites.csv')
out=[]
def test(x,tag,y,o):
 z=x.groupby(['DataSource_ID','cell'])[[y,o,'sparse']].mean().dropna().reset_index()
 z=z[z.groupby('DataSource_ID').cell.transform('size')>=2].reset_index(drop=True)
 if not len(z):return
 d=z.DataSource_ID
 def center(x):return x-x.groupby(d).transform('mean')
 def scale(x):
  v=center(x);return v/np.sqrt(np.mean(v**2))
 if np.std(center(z[y]))<1e-9:return
 a,b,c=scale(z['sparse']),-scale(z[o]),scale(z[y])
 w=center(a*b)
 if np.std(w)<1e-8:return
 X=np.array([a,b,w/np.std(w)]).T
 if np.linalg.matrix_rank(X)<3 or len(z)-d.nunique()<=3:return
 u=pd.get_dummies(d,dtype=float).values
 coef=np.linalg.lstsq(X,c,rcond=None)[0]
 score=(X[:,2]-X[:,:2]@np.linalg.lstsq(X[:,:2],X[:,2],rcond=None)[0])*(c-X[:,:2]@np.linalg.lstsq(X[:,:2],c,rcond=None)[0])
 g=u.T@score
 # study-block sign-flip score diagnostic under a null of no interaction
 p=(np.abs(np.array(list(itertools.product([-1,1],repeat=len(g))))@g)>=abs(sum(g))-1e-10).mean()
 loo=[]
 for i in d.unique():
  m=d!=i
  if np.linalg.matrix_rank(X[m])==3:loo.append(np.linalg.lstsq(X[m],c[m],rcond=None)[0][2])
 out.append([tag,y,o,len(g),z.cell.nunique(),len(d),int((abs(g)>1e-9).sum()),*coef,p,min(loo,default=np.nan),max(loo,default=np.nan)])
for tag,z in [('all',s),('night',s[s.group.isin(['moth','mosquito'])]),('mass',s[s.group=='mass']),('mosquito',s[s.group=='mosquito']),('moth',s[s.group=='moth']),('noAphids',s[s.group!='aphid']),('singleStudyCells',s[s.groupby('cell').DataSource_ID.transform('nunique')==1]),('long',s[s['size']>=5])]:
 for y in ['insect','aerial','direct']:
  for o in ['stems','tree','cover3']:test(z,tag,y,o)
a=pd.DataFrame(out,columns='tag y density studies cells pairs informative sparse open interaction score_p min_drop max_drop'.split())
a.to_csv('interaction.csv',index=False)
print(a.query('y=="insect" and (tag=="all" or density=="stems")').round(3).to_string(index=False))
c=pd.read_csv('cells.csv.gz')
out=[]
for loss,cap in itertools.product([0,6,12],[3,6,10,100]):
 g=c[f'g{loss}_{cap}'].dropna().values
 for mu in [.01,.05,.1,.25,.5,.6,1,2,4,8]:
  delta=np.exp(-mu)-np.exp(-mu*g)
  out.append([loss,cap,mu,np.median(delta),np.mean(delta),np.median(1-1/g)])
pd.DataFrame(out,columns='loss cap expected50 delta_median delta_mean relative_time_saved'.split()).to_csv('encounter.csv',index=False)
