import pandas as pd,numpy as np
from scipy.spatial.distance import pdist
from scipy.stats import rankdata
r=pd.read_csv('../../../paired_vertical_20270101/current.csv')
k=['cluster','forest','method']
fd=pd.read_csv('../fd.csv').pivot(index=k,columns='axis',values=['pooled','between','excess'])
fd.columns=['_'.join(v) for v in fd.columns]
a=r.groupby(k).upper_share.agg(n='size',separation=lambda v:pdist(v.to_numpy()[:,None]).mean()).join(fd).reset_index()
b=a.groupby('cluster').mean(numeric_only=True)
c=pd.read_csv('canopy.csv')
d=pd.read_csv('../../geo/null_profiles.csv').query("metric=='adj'")[['f','radius','excess']].rename(columns={'f':'cluster','excess':'adj'})
c=c.merge(d,how='left')
w=pd.read_csv('../../echo/profiles.csv').rename(columns={'forest':'cluster'})
stats=[];rng=np.random.default_rng(913)
for scope,h in [('all',b),('capture',a.query("method=='capture'").set_index('cluster').select_dtypes('number'))]:
 for tag,t in [('5km',c.query('radius==5')),('2km',c.query('radius==2')),('tall',w[['cluster','wd_density','wd_run10','shots']]),('network',None)]:
  g=h if t is None else h.join(t.set_index('cluster'),how='inner')
  g.to_csv(scope+tag+'.csv')
  for x in (['n','pooled_wing','pooled_sound'] if t is None else sorted(set(t)-{'cluster','radius','shots'})):
   for y in ['separation','excess_wing','excess_sound','n','pooled_wing','pooled_sound']:
    if x==y:continue
    z=g[[x,y]].dropna().values
    if len(z)<6:continue
    def norm(x):
     u=rankdata(x);u-=u.mean();return u/np.linalg.norm(u)
    def rho(v):return norm(v[:,0])@norm(v[:,1])
    v=rho(z);lo=[rho(np.delete(z,i,axis=0)) for i in range(len(z))]
    perm=norm(z[:,0])[rng.random((9999,len(z))).argsort(1)]@norm(z[:,1])
    stats.append([scope,tag,x,y,len(z),v,(1+(abs(perm)>=abs(v)-1e-10).sum())/10000,min(lo),max(lo)])
o=pd.DataFrame(stats,columns='scope source x y n rho p loo_low loo_high'.split())
o.to_csv('tests.csv',index=False,float_format='%.6g')
print(o.query('source!="2km" and (p<.06 or (x=="layers" and y=="separation"))').round(3).to_string(index=False))
from scipy.stats import false_discovery_control
o['BH_all']=false_discovery_control(o.p)
o.to_csv('tests.csv',index=False,float_format='%.6g')
print(o.query('x=="wd_density" and y=="excess_sound"'))
a['mic']=(a.method=='acoustic').astype(float)
extra=[]
for src,x,y,controls in [('tall','wd_density','excess_sound',['mic','n','pooled_sound']),('network','pooled_sound','separation',['mic','n'])]:
 g=pd.read_csv('all'+src+'.csv').join(a.groupby('cluster').mic.mean(),on='cluster')
 X=np.column_stack([np.ones(len(g)),rankdata(g[controls],axis=0)])
 R=np.eye(len(g))-X@np.linalg.pinv(X)
 u,v=R@rankdata(g[x]),R@rankdata(g[y])
 stat=np.corrcoef(u,v)[0,1]
 z=R@v[rng.random((9999,len(g))).argsort(1)].T
 null=(u@z)/(np.linalg.norm(u)*np.linalg.norm(z,axis=0))
 extra.append([src,stat,(1+(abs(null)>=abs(stat)-1e-10).sum())/10000])
 if src=='tall':
  print(g.sort_values(x).groupby(np.argsort(np.argsort(g.sort_values(x)[x]))//8)[['separation','between_sound','excess_sound']].mean())
  print(g[[x,'between_sound','excess_sound','separation']].corr('spearman'))
  print(g[g.shots>=300][[x,y]].corr('spearman'))
pd.DataFrame(extra,columns=['source','partial','p']).to_csv('partial.csv',index=False)
print(extra)
