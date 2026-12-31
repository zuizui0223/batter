import pandas as pd,numpy as np,itertools
p=pd.read_csv('../echo_plasticity_v1/panel.csv').query('guild=="fruit"')
h=pd.read_csv('../echo_asymmetry_v1/stable.csv').query('guild=="fruit"').copy()
assert len(h)==396 and (h.compression>0).sum()==207
h['lower']=np.where(h.gapA<0,h.bat1,h.bat2);h['upper']=np.where(h.gapA<0,h.bat2,h.bat1)
h['pair']=h.bat1+'|'+h.bat2
diet=pd.read_csv('diet.csv')
local=pd.read_csv('local_diet_ledger.csv.gz')
local=local.drop_duplicates(["forest","bat_key","grade","food_key"])
r=pd.read_csv('resource_potential_profiles.csv.gz').query('eligible and mode=="annual_unweighted"')
i=pd.read_csv('inventory.csv').query('eligible and scope=="named_forest_historical"')
base=p.groupby('forest')[['op','sparse']].first()
def profiles(factor=.8,cut='absolute_10m'):
 v=base.copy()
 for name,lab in [('reg15','presence_union_15km'),('reg5','presence_union_5km'),('plots','splot_cover_15km')]:
  v[name]=r[(r.panel==lab)&(r.fruit_position_factor==factor)&(r.threshold==cut)].set_index('forest').upper_share_potential
 for lab in ['count','presence']:
  v[lab]=i[(i['mode']==lab)&(i.factor==factor)&(i.threshold==cut)].set_index('forest').upper_share
 return v
f=profiles()
for side in ['lower','upper']:
 for mode in ['GIFT','Tallo','guild4']:
  h[side+mode]=h[side].map(diet[diet.panel==mode].set_index('bat').y)
 for t in ['A','B']:
  m=local[local.grade=='same_survey'].groupby(['forest','bat_key']).genus_stature.mean()
  h[side+t]=m.reindex(pd.MultiIndex.from_arrays([h['forest'+t],h[side]])).values
for name in f.columns[2:]:
 for t in ['A','B']:h[name+t]=h['forest'+t].map(f[name])
f.to_csv('forests.csv');h.to_csv('links.csv',index=False)
out=[]
def test(label,d,f,source,perm=0,omit='',opening='op',modifier=None):
 q=f.dropna(subset=[source,opening]).drop(index=omit,errors='ignore')
 v=d[d.forestA.isin(q.index)&d.forestB.isin(q.index)].copy()
 if modifier:v=v.dropna(subset=[modifier])
 if len(v)<3:return
 q=q.loc[sorted(set(v.forestA)|set(v.forestB))]
 if len(q)<3:return
 a=q.index.get_indexer(v.forestA);b=q.index.get_indexer(v.forestB)
 w=1/v.pair.map(v.pair.value_counts()).values;w/=sum(w)
 direction=np.sign(v.opB-v.opA).values
 Y=v[['lower_up','upper_down','compression']].values*direction[:,None]
 raw=q[[opening,source]].values
 x=(raw-raw.mean(0))/raw.std(0)
 dif=x[b]-x[a]
 X=dif
 if modifier:
  z=v[modifier].values;z=(z-w@z)/np.sqrt(w@(z-w@z)**2)
  X=np.c_[dif,dif*z[:,None]]
 if np.linalg.matrix_rank(X)<X.shape[1]:return
 bet=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y*np.sqrt(w[:,None]),rcond=None)[0]
 pp=np.full(bet.shape,np.nan)
 rng=np.random.default_rng(805)
 if perm:
  for k in range(2):
   # shuffle the forest residual of this covariate after linear adjustment for the other
   other=x[:,1-k];res=x[:,k]-other*(other@x[:,k])/(other@other)
   idx=np.array(list(itertools.permutations(range(len(q))))) if len(q)<=6 else rng.permuted(np.tile(np.arange(len(q)),(perm,1)),axis=1)
   T=X[:,np.arange(X.shape[1])%2!=k]
   R=np.linalg.pinv(T.T@(w[:,None]*T))@(T.T*w)
   y=Y-T@(R@Y)
   draws=[]
   for sub in np.array_split(idx,int(np.ceil(len(idx)/100))):
    dx=res[sub[:,b]]-res[sub[:,a]]
    A=np.stack([dx,dx*z] if modifier else [dx],axis=2)
    A-=T@(R@A)
    At=A.transpose(0,2,1)*w
    draws.append(np.linalg.pinv(At@A)@(At@y))
   S=np.concatenate(draws)
   pp[k::2]=(1+(abs(S)>=abs(bet[k::2])-1e-10).sum(0))/(1+len(S))
 for k in range(len(bet)):
  for j,end in enumerate(['lower_up','upper_down','compression']):
   out.append([label,source,omit,len(q),v.pair.nunique(),len(v),np.corrcoef(x.T)[0,1],end,['open','resource','open_diet','resource_diet'][k],bet[k,j],pp[k,j],raw.std(0)[k%2]])
if __name__=='__main__':
 for source in ['reg15','reg5','count','presence','plots']:
  test('main',h,f,source,4999)
  for site in f.index:test('drop',h,f,source,omit=site)
 for a in [.6,.8,1.]:
  for cut in ['absolute_10m','relative_half_canopy']:
   panel=profiles(a,cut)
   for src in ['reg15','reg5','count','presence']:test(str(a)+cut,h,panel,src)
 for src in ['reg15','reg5','count','presence']:
  test('common_local',h,f.dropna(subset=['count','reg15','reg5']),src,999)
  test('common_region',h,f.dropna(subset=['reg5','reg15']),src,999)
  test('sparse',h,f,src,999,opening='sparse')
  for mode in ['GIFT','Tallo','guild4']:
   test(mode,h,f,src,999,modifier='lower'+mode)
 for name in ['all','external']:
  j=pd.read_csv('../echo_asymmetry_v1/'+name+'.csv').query('guild=="fruit"').copy()
  j['pair']=j.bat1+'|'+j.bat2
  test(name,j,f,'reg15',1999)
 pd.DataFrame(out,columns='case source omit forests pairs comparisons corr response predictor beta p sd'.split()).to_csv('effects.csv',index=False)
