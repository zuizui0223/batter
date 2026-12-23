"""Matched five-way forest permutations with simultaneous two-forest exclusion."""
from contrast import *
rng=np.random.default_rng(231226)
res=[];pair=[]
for case in ['main','phyllo']:
 d=filter_data(prep(case).dropna(subset=['log_ar']),True)
 names=['D','N','PF','AR','M']
 cols=['digit','narrow','log_pf','log_ar','log_mass']
 fs=sorted(d.f.unique());E=d.drop_duplicates('f').set_index('f').loc[fs,'C'].values
 E=np.vstack([E,rng.permuted(np.tile(E,(4999,1)),axis=1)])
 edges=[];picked=[];matched=[];dyads={}
 for f,g in itertools.combinations(fs,2):
  a=filter_data(d[~d.f.isin([f,g])],True)
  tr=a.drop_duplicates('key')[cols]
  Q=null_space(pd.get_dummies(a[['panel','key']],dtype=float).values.T).T
  means=E[:,[fs.index(k) for k in a.f.unique()]]
  env=(E[:,[fs.index(k) for k in a.f]]-means.mean(1)[:,None])/means.std(1,ddof=1)[:,None]
  X=(a[cols]-tr.mean()).values/tr.std().values
  slope=[]
  for v in X.T:
   R=(env*v)@Q.T
   slope.append(R@(Q@a.q.values)/((R*R).sum(1)+.1))
  coef=np.stack(slope,axis=1)*((E[:,fs.index(g)]-E[:,fs.index(f)])/means.std(1,ddof=1))[:,None]
  scores=[];other=[];local={}
  for p,u in d[d.f==f].groupby('p'):
   for o,v in d[d.f==g].groupby('p'):
    h=u.merge(v,on='key',suffixes=['1','2'])
    if len(h)<2:continue
    i,j=np.triu_indices(len(h),1);t=h[[k+'1' for k in cols]].values/tr.std().values
    delta=(h.q2-h.q1).values
    obs=delta[i]-delta[j]
    z=abs(obs)-abs(obs-coef[:,:,None]*(t[i]-t[j]).T)
    scores.append(z.mean(2))
    for m,(ii,jj) in enumerate(zip(i,j)):
     key=tuple(sorted([h.key.iloc[ii],h.key.iloc[jj]]))
     local.setdefault(key,[]).append(z[:,:,m].copy())
    keep=np.array([{h.key.iloc[l],h.key.iloc[r]}!={'artibeus_lituratus','carollia_perspicillata'} for l,r in zip(i,j)])
    if keep.any():other.append(z[:,:,keep].mean(2))
  if scores:edges.append(np.mean(scores,0))
  if other:
   picked.append(np.mean(other,0))
   matched.append(np.mean(scores,0))
  for key,block in local.items():
   dyads.setdefault(key,[]).append(np.mean(block,0))
 for score,A in [('all',edges),('omit_pair',picked),('matched28',matched),('dyad_equal',[np.mean(v,0) for v in dyads.values()])]:
  s=np.mean(A,0)
  for j,n in enumerate(names):
   res.append([case,score,n,len(A),s[0,j],np.mean(s[:,j]>=s[0,j]-1e-12),np.mean(s.max(1)>=s[0,j]-1e-12)])
  diff=s[:,1]-s[:,2]
  pair.append([case,score,diff[0],np.mean(abs(diff)>=abs(diff[0])-1e-12)])
a=pd.DataFrame(res,columns='case score model edges gain tail max5'.split())
b=pd.read_csv(out/'performance.csv').query("penalty==0.1")
for r in a.query('score=="all"').itertuples():
 assert np.isclose(b[(b['case']==r.case)&(b.model==r.model)].gain.item(),r.gain)
a.to_csv(out/'permutation.csv',index=False)
pd.DataFrame(pair,columns='case score bandwidth_minus_peak_gain global_null_tail'.split()).to_csv(out/'acoustic.csv',index=False)
print(a.round(4).to_string(index=False));print(pair)

