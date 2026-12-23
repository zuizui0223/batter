"""Can non-focal taxa calibrate a common forest scale?"""
from coherence import *
from scipy.special import logit
from scipy.optimize import least_squares
def calibrate(x,y,penalty):
 # positive slope about a freely fitted local intercept, regularized toward identity
 def fit(stretch):
  def residual(v):
   slope=v[1] if stretch else 1.
   return np.r_[expit(v[0]+x*slope)-y, np.sqrt(penalty)*v[0], np.sqrt(penalty)*(slope-1)]
  r=least_squares(residual,[0.,1.] if stretch else [0.],bounds=([-8,.01],[8,6]) if stretch else ([-8],[8]))
  assert r.success
  return r.x
 return fit(False)[0],*fit(True)
def task(name):
 d=data(name)
 h=pd.read_csv('../seven/held.csv')
 out=[]
 for f,v in d.groupby('f'):
  tr=d[d.f!=f]
  history=tr.groupby(['s','f']).q.mean().groupby('s').mean()
  for p,t in v.groupby('p'):
   if len(t)<4:continue
   for prior in (['fixed','joint','history'] if name=='matched' else ['history']):
    if prior=='history':
     # missing training history excluded rather than counted as a mean observation
     u=t[t.s.isin(history.index)].copy()
     u['x']=u.s.map(history)
    else:
     l=h[(h.model==prior)&(h.f==f)&(h.p==p)]
     u=t.copy()
     u['x']=u.s.map(l.set_index('key').pred)
    if len(u)<4:continue
    assert not u.x.isna().any()
    x=logit(u.x.clip(.025,.975).values);y=u.q.values
    for i,j in it.combinations(range(len(u)),2):
     keep=np.ones(len(u),dtype=bool);keep[[i,j]]=False
     assert not set(u.s.iloc[[i,j]])&set(u.s[keep])
     for pen in [.1,.5] if name=='matched' else [.1]:
      offset,a,b=calibrate(x[keep],y[keep],pen)
      obs=y[[i,j]];ref=x[[i,j]]
      for mod,z in [('prior',ref),('shift',ref+offset),('stretch',a+b*ref)]:
       pred=expit(z);delta=abs(np.diff(obs)[0]);gap=abs(np.diff(pred)[0])
       out.append([name,prior,f,p,u.s.iloc[i],u.s.iloc[j],len(u)-2,pen,mod,delta,gap,abs(delta-gap),np.mean(abs(obs-pred)),a,b])
 return pd.DataFrame(out,columns='set template f p i j calibration penalty model observed_gap predicted_gap gap_mae q_mae intercept scale'.split())
r=pd.concat([task('matched'),task('expanded')])
r.to_csv('predictions.csv',index=False)
keys=['set','template','penalty']
t=r.groupby(keys+['model','f','p'])[['gap_mae','q_mae']].mean().groupby(level=[0,1,2,3,4]).mean().reset_index()
t.to_csv('forest_scores.csv',index=False)
s=[]
for k,v in t.groupby(keys):
 for metric in ['gap_mae','q_mae']:
  z=v.pivot(index='f',columns='model',values=metric)
  diff=z['shift']-z.stretch
  jack=(diff.sum()-diff)/(len(diff)-1)
  s.append([*k,metric,len(z),z.prior.mean(),z['shift'].mean(),z.stretch.mean(),diff.mean(),(diff>0).sum(),jack.min(),jack.max()])
pd.DataFrame(s,columns=keys+'metric forests prior shift stretch gain wins deletion_min deletion_max'.split()).to_csv('transfer.csv',index=False)
