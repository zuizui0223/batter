import pandas as pd,numpy as np
from scipy.linalg import block_diag,helmert
d=pd.read_csv('../echo_wing_response_v1/main_panel.csv')
e=pd.read_csv('../echo_fragmentation_v1/profiles.csv').query('label=="main" and forest in @d.forest').set_index('forest')
T='Thayatal'
e['mean_run']=(e.lo_run+e.hi_run)/2
e['mean_pavd']=(e.lo_density+e.hi_density)/2
for name,cols in [('contrast',['run','density']),('absolute',['mean_run','mean_pavd'])]:
 x=e[cols]/e[cols].std(ddof=0)
 e[name+'_distance']=np.linalg.norm(x-x.loc[T],axis=1)
e[['shots','lo_run','hi_run','lo_density','hi_density','run','density','mean_run','mean_pavd','contrast_distance','absolute_distance']].sort_values('contrast_distance').to_csv('structure.csv')
tr=np.load('../gleaner_traits_v1/trees.npz');keys=pd.Index(tr['keys']);C=tr['C'];C=(C/C[:,0,0][:,None,None]).mean(0)
g=['forest','method','foraging_group'];rows=[]
for omit in [False,True]:
 v=d[d.bat.ne('nyctalus_leisleri')| (not omit)].sort_values(g+['bat']).copy()
 v['short']=-np.log(v.distance)
 H=block_diag(*[helmert(len(j)) for _,j in v.groupby(g)])
 z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
 V=.5*np.eye(len(H))+.25*z@(np.eye(len(keys))+C)@z.T
 train=np.repeat([k[0]!=T for k,_ in v.groupby(g)],v.groupby(g).size().values-1)
 y=H@v.upper_share.values
 W=np.linalg.inv(np.linalg.cholesky(V[np.ix_(train,train)]))
 a=v[v.forest!=T]
 l=['short','ratio','mass'];u=a.drop_duplicates('bat')[l]
 s=((v[l]-u.mean())/u.std(ddof=0)).values
 D=np.c_[s[:,0]*s[:,1],s];B=np.c_[D,D*v.method.eq('acoustic').values[:,None]]
 cols=['run','density'];F=e.loc[a.forest.unique(),cols]
 b=None
 for site in e.index:
  x=((e.loc[v.forest.replace(T,site),cols]-F.mean())/F.std(ddof=0)).values
  X=H@np.c_[B,D*x[:,0,None],D*x[:,1,None]]
  if b is None:b=np.linalg.lstsq(W@X[train],W@y[train],rcond=None)[0]
  r=y-X@b
  rows.append([omit,site,np.sum(r[~train]**2)/sum(v.forest==T)])
r=pd.DataFrame(rows,columns=['omit_N','profile','mse']);r['rank']=r.groupby('omit_N').mse.rank();r.sort_values(['omit_N','rank']).to_csv('swap.csv',index=False)
print(r[r.profile==T])
