import numpy as np,pandas as pd
from scipy.stats import t
p=pd.read_csv('profiles.csv')
q=pd.read_csv('comparison.csv').rename(columns={'cluster':'f','wing_diff':'wing','mass_diff':'size','phylo':'kin'})
b=pd.read_csv('current.csv').drop_duplicates('bat').set_index('bat')
for col,v in [('range',.1715*np.exp(b.long_call)),('duration',b.long_call/b.long_call.std()),('freq',b.lower_call/b.lower_call.std())]:
 q[col]=abs(q.a.map(v)-q.b.map(v))
m=pd.read_csv('matches.csv.gz')
m=m.groupby(['pair','f','side','u'])[['co','delta']].mean().groupby(level=[0,1,2]).mean().unstack().dropna()
m['change']=abs(m.co.mean(axis=1))-abs(m.co.mean(axis=1)-m.delta.sum(axis=1))
q=q.join(m.change,on=['pair','f'])
q['different']=1-q.same
q.to_csv('sample.csv',index=False)
res=[];deletes=[]
def keep(u):
 return u[u.groupby('pair').f.transform('size')>=2]
def run(label,sub,metric,y='gap',radius=5,trait='range',extra=[]):
 v=keep(sub.merge(p[p.radius==radius],on='f').dropna(subset=[metric,y]+extra)).copy()
 ids=sorted(v.f.unique())
 if len(ids)<5:return
 cols=[trait,'wing','freq','size','kin','overlap','different']
 if v.same.nunique()==1:cols.remove('different')
 vals=v[cols].mul(v[metric],axis=0)
 for e in extra:vals['d_'+e]=v[trait]*v[e]
 x=np.c_[v[y],vals,pd.get_dummies(v.panel,dtype=float)]
 j=pd.factorize(v.pair)[0];n=np.bincount(j)
 def fit(mask):
  a=x[mask].copy();g=j[mask];cnt=np.bincount(g,minlength=len(n))
  w=np.zeros((len(cnt),a.shape[1]));np.add.at(w,g,a)
  a-=w[g]/cnt[g,None]
  a/=np.sqrt(cnt[g,None])
  z=a[:,1]-a[:,2:]@np.linalg.lstsq(a[:,2:],a[:,1],rcond=1e-9)[0]
  return z@a[:,0]/(z@z) if z@z>1e-10 else np.nan
 coef=fit(np.ones(len(v),bool))
 jk=np.array([fit(v.f.values!=i) for i in ids])
 ci=t.ppf(.975,len(ids)-1)*jk.std()*np.sqrt(len(ids)-1)
 sp=sorted(set(v.a)|set(v.b))
 sk=[fit((v.a.values!=i)&(v.b.values!=i)) for i in sp] if label in ['same','capture','fruit','change','adjust'] and metric in ['run10','frag10','hetero','adj'] else [np.nan]
 C=v.drop_duplicates('f')
 scale=C[metric].std()
 res.append([label,metric,trait,len(ids),len(sp),v.pair.nunique(),len(v),C.shots.sum(),scale,coef,coef*scale,(coef-ci)*scale,(coef+ci)*scale,min(jk)*scale,max(jk)*scale,min(sk)*scale,max(sk)*scale])
 deletes.extend([[label,metric,i,vv*scale] for i,vv in zip(ids,jk)])
def core(h):
 for _ in range(20):
  a=keep(h[h.groupby("panel").pair.transform("size")>=2])
  if len(a)==len(h):break
  h=a
 return a
s=q[q.same==1]
for metric in ['adj','run10','frag10','hetero','short10','run5','run15','frag5','frag15']:
 run('same',s,metric)
 if metric not in ['run10','frag10','hetero','adj']:continue
 run('all',q,metric)
 run('capture',s[s.method=='capture'],metric)
 run('fruit',s[s.fruit==1],metric)
 run('change',s,metric,'change')
 run('core',core(s[s.f.isin(p.f)&s.change.notna()]),metric,'change')
 run('matchonly',s[s.resource15.notna()],metric,'change')
 run('trimchange',s[s.range<=1],metric,'change')
 run('change_net',s[s.method=='capture'],metric,'change')
 run('change_log',s,metric,'change',trait='duration')
 run('change_adjust',s,metric,'change',extra=['height','resource15'])
 run('trim',s[s.range<=1],metric)
 run('fruit_adjust',s[s.fruit==1],metric,extra=['height','resource15'])
 if metric=='adj':
  f0=s[s.fruit==1]
  run('fruit_log',f0,metric,trait='duration')
  run('fruit_change',f0,metric,'change')
  run('fruit_match',f0[f0.resource15.notna()],metric)
  run('fruit_near',f0,metric,radius=2)
  run('fruit_height',f0,metric,extra=['height'])
 run('amount_control',s,metric,extra=['amount10'])

 run('near',s,metric,radius=2)
 run('log',s,metric,trait='duration')
 run('adjust',s,metric,extra=['height','resource15']+(['amount10'] if metric=='frag10' else []))
 run('both',s,metric,extra=[x for x in ['run10','frag10','hetero'] if x!=metric])
o=pd.DataFrame(res,columns='label metric trait groups species pairs rows shots sd beta scaled lo hi fmin fmax smin smax'.split())
o.to_csv('effects.csv',index=False)
pd.DataFrame(deletes,columns=['label','metric','omit','scaled']).to_csv('delete.csv',index=False)
print(o.drop(columns=['trait','beta','sd']).round(3).to_string(index=False))
