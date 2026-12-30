from pathlib import Path
import numpy as np,pandas as pd,hashlib,itertools
P=Path('../forest31_stage_v9')
base=pd.read_csv(P/'profiles.csv').query("support=='primary'").set_index('forest')
def longest(a):
 r=m=0
 for v in a:
  r=(r+1)*int(v);m=max(r,m)
 return 5*m
def calc(p):
 n=p.shape[1]
 out={'avg':p.mean(axis=1),'step':np.abs(np.diff(p,axis=1)).mean(axis=1),'sd':p.std(axis=1)}
 patterns=np.array(list(itertools.product([0,1],repeat=n)))
 runs=np.array(list(map(longest,patterns)));num=patterns.sum(axis=1)
 expected=np.array([runs[num==j].mean() for j in range(n+1)])
 for cut in [5,10,15]:
  a=p<cut/100
  r=runs[a@2**np.arange(n-1,-1,-1)]
  out['amount'+str(cut)]=5*a.sum(axis=1);out['run'+str(cut)]=r;out['ten'+str(cut)]=(r>=10).astype(float)
  out['excess'+str(cut)]=r-expected[a.sum(axis=1)]
 return pd.DataFrame(out)
assert longest([1,1,0,1])==10 and longest([0,1,0,1])==5
rows=[];days=[];shots=[]
for s in pd.read_csv(P/'candidates.csv').itertuples():
 path=P/(s.forest+'.csv.gz')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==base.loc[s.forest,'raw_hash']
 d=pd.read_csv(path,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 p=d[['pavd_z_'+str(i) for i in range(1,8)]]
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 ok=(d.l2b_quality_flag_rel3==1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&p.notna().all(axis=1)&p.ge(0).all(axis=1)&(p.sum(axis=1)>0)&(dist<=5)
 assert ok.sum()==base.loc[s.forest,'shots']
 for lab,k,mask in [('main',4,ok),('near',4,ok&(dist<=2)),('hq',4,ok&(d.sensitivity>=.95)),('days',4,ok),('short',3,ok),('deep',5,ok),('above5',4,ok)]:
  sel=mask&(d.rh_99>=5*k)
  a=p.loc[sel].iloc[:,int(lab=='above5'):k].values
  m=calc(a);m['mid']=p.loc[sel].iloc[:,2:4].mean(axis=1).values;m['pgap']=d.loc[sel,'pgap_theta'].values
  g=m.groupby(d.loc[sel,'time'].values).mean()
  if lab=='main':
   days.append(g.assign(forest=s.forest,n=m.groupby(d.loc[sel,'time'].values).size()))
   shots.append(m.assign(forest=s.forest,shot=d.loc[sel,'shot_number'].values))
  rows.append(dict(forest=s.forest,support=lab,n=len(m),days=len(g),**(g if lab=='days' else m).mean().to_dict()))
pd.concat(days).rename_axis('time').to_csv('daily.csv',float_format='%.9g')
pd.concat(shots).to_csv('per_shot.csv.gz',index=False,float_format='%.7g',compression={'method':'gzip','mtime':0})
e=pd.DataFrame(rows);e.to_csv('environment.csv',index=False)
print(e.query("support=='main'")[['forest','n','days','step','run10','ten10','excess10']].round(4).to_string(index=False));print(e.groupby('support')[['n','days']].min())
