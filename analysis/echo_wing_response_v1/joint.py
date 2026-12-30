from prep import *
from scipy.linalg import block_diag,helmert
from scipy.stats import f
p=pd.read_csv('main_panel.csv')
rows=[]
def model(omit='',profile='main',perm=0):
 v=p[p.forest!=omit].drop(columns=['density','run','shots']).merge(e[e.label==profile],on='forest').sort_values(['forest','method','foraging_group','bat'])
 h=block_diag(*[helmert(len(j)) for _,j in v.groupby(['forest','method','foraging_group'])])
 z=h@np.eye(len(keys))[keys.get_indexer(v.bat)]
 w=np.linalg.solve(np.linalg.cholesky(.5*np.eye(len(h))+.25*z@(np.eye(len(keys))+C.mean(0))@z.T),h)
 v['short']=-np.log(v.distance)
 l=['short','ratio','mass'];u=v.drop_duplicates('bat')[l]
 s=((v[l]-u.mean())/u.std(ddof=0)).values
 d=np.c_[s[:,0]*s[:,1],s]
 ac=v.method.eq('acoustic').values[:,None]*1.
 B=w@np.c_[d,d*(ac-ac.mean())]
 r=w-B@np.linalg.pinv(B)@w
 y=r@v.upper_share.values
 g=v.drop_duplicates('forest').set_index('forest')[['run','density']]
 x=((g-g.mean())/g.std(ddof=0)).values
 idx=g.index.get_indexer(v.forest)
 m=np.array([r@(d*(idx==i)[:,None]) for i in range(len(g))]).reshape(len(g),-1)
 df=len(y)-np.linalg.matrix_rank(B)-8
 groups=v.groupby('forest').method.apply(lambda k:tuple(sorted(set(k))))
 rng=np.random.default_rng(814);ix=np.tile(np.arange(len(g)),(perm+1,1))
 for j in groups.groupby(groups).indices.values():ix[1:,j]=rng.permuted(ix[1:,j],axis=1)
 stats=[]
 for order in ix:
  a=(x[order].T@m).reshape(2,len(y),4).transpose(1,0,2).reshape(len(y),8)
  inv=np.linalg.pinv(a);b=inv@y;rss=np.sum((y-a@b)**2)
  sub=a[:,[1,2,3,5,6,7]]
  rss0=np.sum((y-sub@np.linalg.lstsq(sub,y,rcond=None)[0])**2)
  stats.append([(rss0-rss)*df/(2*rss),b[0],b[4],1-rss/rss0])
 F,run,den,gain=stats[0]
 rows.append([profile,omit,len(g),np.corrcoef(x.T)[0,1],run,den,gain,F,df,f.sf(F,2,df),np.mean(np.array(stats)[:,0]>=F-1e-10) if perm else None])
model(perm=1999)
for site in p.forest.unique():model(site)
for profile in ['ten','fifteen','hq','days','wide']:model(profile=profile)
q=pd.DataFrame(rows,columns='profile omit n corr run density partial_R2 F df p p_shuffle'.split())
q.to_csv('joint.csv',index=False)
print(q.iloc[[0,-5,-4,-3,-2,-1]].round(4));print(q.iloc[1:21][['run','density','partial_R2']].agg(['min','max']))
