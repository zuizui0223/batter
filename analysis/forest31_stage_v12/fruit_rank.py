import pandas as pd,numpy as np
from scipy.stats import rankdata
q=pd.read_csv('../forest31_stage_v11/community.csv').query("method=='capture' and diet_fruit_pct>=50 and not rank_only and digit3_over_digit5>0")
groups=[g for _,g in q.groupby('forest') if len(g)>=3 and g.upper_share.nunique()>1 and g.digit3_over_digit5.nunique()>1]
s=pd.concat(groups).drop_duplicates('bat').set_index('bat')
rng=np.random.default_rng(612)
def norm(x):
 x=x-x.mean(axis=-1,keepdims=True)
 return x/np.maximum(np.linalg.norm(x,axis=-1,keepdims=True),1e-10)
out=[]
for mode,blocks in [('free',[np.arange(len(s))]),('genus',s.groupby('genus').indices.values())]:
 a=np.tile(s.digit3_over_digit5.to_numpy(),(10000,1))
 for b in blocks:a[1:,b]=a[0,b[np.argsort(rng.random((9999,len(b))),axis=1)]]
 r=np.array([norm(rankdata(a[:,s.index.get_indexer(g.bat)],axis=1))@norm(rankdata(g.upper_share)) for g in groups])
 u=r.mean(0);mu=u[1:].mean() if mode=='genus' else 0.
 out.append([mode,len(s),len(groups),sum(map(len,groups)),sum(r[:,0]>1e-9),u[0],mu,np.mean(abs(u-mu)>=abs(u[0]-mu)-1e-9)])
d=pd.DataFrame(out,columns='pool bats forests rows positive rho center p'.split());print(d);d.to_csv('fruit_rank.csv',index=False)
