from pathlib import Path
import numpy as np,pandas as pd,hashlib,itertools
P=Path('.')
base=pd.read_csv('../forest31_stage_v9/profiles.csv').query("support=='primary'").set_index('forest')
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
rows=[]
for s in pd.read_csv('candidates.csv').itertuples():
 path=P/(s.forest+'.csv.gz')
 assert path.exists(),path
 rawhash=hashlib.sha256(path.read_bytes()).hexdigest()
 d=pd.read_csv(path,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 p=d[['pavd_z_'+str(i) for i in range(1,8)]]
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 ok=(d.l2b_quality_flag_rel3==1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&p.notna().all(axis=1)&p.ge(0).all(axis=1)&(p.sum(axis=1)>0)&(dist<=5)

 for lab,k,mask in [('main',4,ok),('near',4,ok&(dist<=2)),('short',3,ok),('hq',4,ok&(d.sensitivity>=.95)),('days',4,ok)]:
  sel=mask&(d.rh_99>=5*k)
  m=calc(p.loc[sel].iloc[:,:k].values)
  m['mid']=p.loc[sel].iloc[:,2:4].mean(axis=1).values;m['pgap']=d.loc[sel,'pgap_theta'].values
  g=m.groupby(d.loc[sel,'time'].values).mean()
  rows.append(dict(forest=s.forest,support=lab,raw=len(d),shots=len(m),days=len(g),valid=len(m)>=30 and len(g)>=2,**(g if lab=='days' else m).mean().to_dict(),rawhash=rawhash))
e=pd.DataFrame(rows);e.to_csv('structure.csv',index=False)
a=e.query("support=='main' and valid")
print(len(a),a.shots.sum(),e.query("support=='main' and not valid")[['forest','shots','days']])
old=pd.read_csv('../forest31_stage_v10/environment.csv').query("support=='main'").set_index('forest')
assert np.allclose(a.set_index('forest').loc[old.index,'run10'],old.run10)
