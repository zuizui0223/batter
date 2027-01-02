from itertools import combinations
import pandas as pd, numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
r=pd.read_csv('../../paired_vertical_20270101/current.csv')
s=pd.read_csv('../sdm/scores.csv').query("pool=='sdm' and model=='integrated'").rename(columns={'species':'bat','observed_share':'upper_share'})
s['cluster']=s.forest
r['H']=1.
rows=[]
for mode,x in [('records',r),('matched',s.dropna(subset=['upper_share'])),('projection',s)]:
 for m,a in x.groupby('method'):
  h=a.pivot(index='bat',columns='forest',values='H').fillna(0)
  h=h/a.groupby('cluster').forest.transform('nunique').groupby(a.forest).first()
  p=h.div(h.sum(axis=1),axis=0).values
  cl=a.drop_duplicates('forest').set_index('forest').cluster.loc[h.columns].values
  def matrix(col):return a.pivot(index='bat',columns='forest',values=col).fillna(0).values
  Q={k:matrix(k) for k in ['upper_share','q'] if k in a and (k!='upper_share' or mode!='projection')}
  for i,j in combinations(range(len(h)),2):
   v,w=p[i],p[j]; u=np.minimum(v,w);d=u.sum()
   if not d:continue
   b=dict(mode=mode,method=m,i=h.index[i],j=h.index[j],groups=len(set(cl[u>0])),D2=d)
   for k,q in Q.items():
    z=np.minimum(v*q[i],w*q[j]).sum()+np.minimum(v*(1-q[i]),w*(1-q[j])).sum()
    assert -1e-9<=z<=d+1e-9
    key='obs' if k=='upper_share' else 'pred'
    b[key]=z;b[key+'_loss']=1-z/d
    b[key+'_gap']=u@abs(q[i]-q[j])/d
    assert b[key+'_gap']>=1-z/d-1e-9
   rows.append(b)
A=pd.DataFrame(rows)
def save(x,name):x.to_csv(name+'.csv',index=False,float_format='%.8g')
save(A,'pairs')
out=[];sw=[]
for (mode,m),a in A.groupby(['mode','method']):
 for n in [2,3,5]:
  t=a[a.groups>=n]
  if not len(t):continue
  key='pred' if mode=='projection' else 'obs'
  b=dict(mode=mode,method=m,min_groups=n,pairs=len(t),species=len(set(t.i)|set(t.j)),mean2=t.D2.mean(),mean3=t[key].mean(),median_loss=t[key+'_loss'].median(),total_loss=1-t[key].sum()/t.D2.sum(),gap=t[key+'_gap'].median())
  if mode=='matched':b.update(mae2=(t.D2-t.obs).mean(),mae3=(t.pred-t.obs).abs().mean(),rho_loss=spearmanr(t.obs_loss,t.pred_loss).statistic if len(t)>2 else np.nan)
  both=pd.concat([t,t.rename(columns={'i':'j','j':'i'})])
  changes=eligible=flips=tests=0
  for sp,g in both.groupby('i'):
   if len(g)<2:continue
   x=g.D2.values;y=g[key].values
   dx=x[:,None]-x;dy=y[:,None]-y
   tests+=int(((dx>1e-8)&(abs(dy)>1e-8)).sum());flips+=int(((dx>1e-8)&(dy< -1e-8)).sum())
   if (x.max()-x<1e-8).sum()!=1 or (y.max()-y<1e-8).sum()!=1:continue
   eligible+=1;l=g.iloc[x.argmax()];h=g.iloc[y.argmax()]
   changes+=int(l.j!=h.j)
   sw.append(dict(mode=mode,method=m,min_groups=n,focal=sp,first2=l.j,first3=h.j,D2_old=l.D2,D2_new=h.D2,D3_old=l[key],D3_new=h[key],gain=h[key]-l[key],changed=l.j!=h.j))
  b.update(eligible=eligible,changes=changes,flips=flips,tests=tests);out.append(b)
save(pd.DataFrame(out),'summary');save(pd.DataFrame(sw),'neighbours')
rng=np.random.default_rng(1701)
T=r.drop_duplicates('bat').set_index('bat')[['ratio','lower_call','long_call']]
T=(T-T.mean())/T.std()
fd=[]
for (cl,f,m),a in r.groupby(['cluster','forest','method']):
 q=a.upper_share.values
 assert 0<q.mean()<1
 z=np.vstack([q,q[rng.random((4999,len(q))).argsort(axis=1)]])
 for axis,c in [('wing',['ratio']),('sound',['lower_call','long_call'])]:
  x=T.loc[a.bat,c];d=cdist(x,x)/np.sqrt(len(c))
  def Q(w):
   w=w/w.sum(axis=1,keepdims=True)
   return ((w@d)*w).sum(axis=1)
  top=Q(z);bot=Q(1-z);pool=d.mean()
  frac=1-(q.mean()*top+(1-q.mean())*bot)/pool
  fd.append(dict(cluster=cl,forest=f,method=m,n=len(q),axis=axis,pooled=pool,upper=top[0],lower=bot[0],between=frac[0],null=frac[1:].mean(),excess=frac[0]-frac[1:].mean(),sim=frac))
F=pd.DataFrame(fd);save(F.drop(columns='sim'),'fd')
stats=[]
for (axis,m),a in pd.concat([F,F.assign(method='all')]).groupby(['axis','method']):
 b=a.groupby('cluster').sim.agg(lambda v:np.mean(list(v),axis=0))
 y=np.mean(list(b),axis=0)
 stats.append(dict(axis=axis,method=m,clusters=len(b),panels=len(a),between=y[0],null=y[1:].mean(),excess=y[0]-y[1:].mean(),p=(y>=y[0]-1e-12).mean()))
save(pd.DataFrame(stats),'fd_summary')
# Oracle scalar and matched ordering diagnostics
diag=[]
for m,a in A[A['mode']=='matched'].groupby('method'):
 for n in [2,3,5]:
  t=a[a.groups>=n]
  if len(t)<3:continue
  b=t.sort_values('obs_loss')
  scale=1-b.obs_loss[b.D2.cumsum()>=b.D2.sum()/2].iloc[0]
  for tol in [0,.05,.1]:
   counts=np.zeros(4,int)
   for _,g in pd.concat([t,t.rename(columns={'i':'j','j':'i'})]).groupby('i'):
    x,y,z=[g[k].to_numpy() for k in ['D2','obs','pred']]
    dx,dy,dz=[l[:,None]-l for l in (x,y,z)]
    test=(dx>tol+1e-8)&(abs(dy)>tol+1e-8)&(abs(dz)>1e-8)
    counts+=[test.sum(),(test&(dy<0)).sum(),(test&(dz<0)&(dy<0)).sum(),(test&(dz<0)&(dy>0)).sum()]
   diag.append(dict(method=m,min_groups=n,threshold=tol,scale=scale,oracle_mae=abs(t.D2*scale-t.obs).mean(),model_mae=abs(t.pred-t.obs).mean(),tests=counts[0],reversed_obs=counts[1],corrected=counts[2],introduced=counts[3]))
save(pd.DataFrame(diag),'diagnostics')
