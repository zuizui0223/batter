import numpy as np,pandas as pd
from scipy.linalg import block_diag,helmert
from scipy.stats import f
p=pd.read_csv('../echo_wing_response_v1/main_panel.csv')
g=['forest','method','foraging_group'];key=['forest','method','bat']
raw=pd.read_csv('../forest_wing_segments_v2/community.csv')
p=p.merge(raw[key+['n']],on=key,validate='1:1').sort_values(g+['bat'])
e=pd.read_csv('../echo_fragmentation_v1/profiles.csv').query('valid')
tr=np.load('../gleaner_traits_v1/trees.npz');keys=pd.Index(tr['keys']);C=tr['C'];C=(C/C[:,0,0][:,None,None]).mean(0)
p['short']=-np.log(p.distance)
assert len(p)==222 and p.n.notna().all()
T='Thayatal';res=[];pred=[];perf=[]
def run(name,d,profile='main',metrics=('run','density'),cv=False):
 v=d.drop(columns=['density','run','shots']).merge(e[e.label==profile],on='forest').sort_values(g+['bat'])
 v=v[v.groupby(g).bat.transform('size')>=2].reset_index(drop=True)
 v['open']=(v.lo_run+v.hi_run)/2;v['mean_density']=(v.lo_density+v.hi_density)/2
 v['product']=v.open*v.run
 G=v.groupby(g);H=block_diag(*[helmert(len(j)) for _,j in G])
 z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
 V=.5*np.eye(len(H))+.25*z@(np.eye(len(keys))+C)@z.T
 sites=np.repeat([k[0] for k,_ in G],G.size().values-1)
 y=H@v.upper_share.values
 for site in (['']+list(v.forest.unique()) if cv else ['']):
  train=sites!=site;test=~train
  a=v[v.forest!=site]
  nm=['short','ratio','mass'];u=a.drop_duplicates('bat')[nm]
  x=((v[nm]-u.mean())/u.std(ddof=0)).values
  D=np.c_[x[:,0]*x[:,1],x]
  B=np.c_[D,D*(v.method=='acoustic').values[:,None]]
  q=list(metrics);F=a.drop_duplicates('forest')[q]
  s=((v[q]-F.mean())/F.std(ddof=0)).values
  full=np.column_stack([B]+[D*c[:,None] for c in s.T])
  base=np.delete(full,8+4*np.arange(len(q)),axis=1)
  W=np.linalg.inv(np.linalg.cholesky(V[np.ix_(train,train)]))
  for model,X in [('mass',D[:,3:4]),('wing_mass',D[:,2:]),('additive',D[:,1:]),('traits_product',D),('method',B),('base',base),('full',full)]:
   if not site:continue
   A=W@(H@X)[train]
   b=np.linalg.lstsq(A,W@y[train],rcond=None)[0]
   error=(y-H@X@b)[test]
   perf.append([name,site,model,np.sum(error**2)/sum(v.forest==site),len(b),np.linalg.matrix_rank(A)])
run('main',p,cv=True)
run('minus_N',p[p.bat!='nyctalus_leisleri'],cv=True)
run('no_T',p[p.forest!=T],cv=True)
q=pd.DataFrame(perf,columns='case forest model mse columns rank'.split())
print(np.sqrt(q.groupby(['case','model']).mse.mean().unstack()).round(4).to_string())
print(np.sqrt(q[q.forest==T].groupby(['case','model']).mse.mean().unstack()).round(4).to_string())
print('rank deficient',len(q[q['rank']<q['columns']]))
q.to_csv('benchmark.csv',index=False)
