from evaluate import *
R=pd.read_csv('folds.csv')
V=pd.read_csv('reversals.csv')
S=pd.read_csv('scores.csv')
assert len(groups)==17 and len(F)==15 and len(R)==17*6*6*2
rng=np.random.default_rng(20270102)
B=4999
checks=[];loss=[];FD=[]
for (f,m),d in S.query("pool=='known' and model=='integrated'").groupby(['forest','method']):
 i=idx(d.species);a=d.q.values;o=d.observed_share.values
 real=fd(i,o,np.ones(len(i)))
 q=rng.permuted(np.tile(a,(B,1)),axis=1)
 u=q/q.sum(1)[:,None];l=(1-q)/(1-q).sum(1)[:,None]
 for k,tag in enumerate(['sensory','motor']):
  dist=D[k][np.ix_(i,i)]
  sim=((u@dist)*u-(l@dist)*l).sum(1)
  loss.append([f,tag,np.abs(sim-real[k])])
for tag in ['sensory','motor']:
 h=R.query("fd==@tag and pool=='known' and model=='integrated'")
 obs=h.groupby('forest').mae.mean().mean()
 null=np.mean([np.mean([a for z,l,a in loss if l==tag and z==f],axis=0) for f in F.index],axis=0)
 checks.append([tag,obs,null.mean(),(1+sum(null<=obs))/(1+B)])
print(checks)
pd.DataFrame(checks,columns=['fd','observed_mae','null_mae','p']).to_csv('null.csv',index=False)
for (f,m,pool,model),d in S.groupby(['forest','method','pool','model']):
 i=idx(d.species)
 for k,tag in enumerate(['sensory','motor']):
  M=D[k][np.ix_(i,i)]
  def val(a):
   x=a.values/a.sum();return x@M@x
  up,lo=val(d.upper),val(d.lower)
  est=R.query("forest==@f and method==@m and fd==@tag and pool==@pool and model==@model").iloc[0]
  assert np.isclose(up-lo,est.estimate)
  FD.append([f,m,pool,model,tag,up,lo,up-lo,est.truth])
pd.DataFrame(FD,columns='forest method pool model fd upperQ lowerQ contrast observed_contrast'.split()).to_csv('layers.csv',index=False)
boot=[]
for pool in ['known','sdm','regional']:
 for tag in ['sensory','motor','gap']:
  l='sensory' if tag=='gap' else tag
  x=R.query('fd==@l and pool==@pool').pivot_table(index='forest',columns='model',values='gap_mae' if tag=='gap' else 'mae')
  for base in ['wing','spacing','food','flat']:
   diff=x[base]-x.integrated
   lo,hi=np.quantile(rng.choice(diff.values,(B,len(diff))).mean(1),[.025,.975])
   boot.append([pool,tag,base,diff.mean(),lo,hi,(diff>0).sum()])
a=pd.DataFrame(boot,columns='pool fd reference gain lo hi wins'.split());a.to_csv('gain.csv',index=False)
print(a[a.pool=='known'].round(4))
h=R.query("pool=='sdm' and model=='integrated' and fd=='sensory'")
print(h[['observed','candidates','overlap']].sum())
print(R.query("pool=='known' and model=='integrated' and fd=='sensory'")[['forest','truth','estimate','gap_mae']].round(3))
