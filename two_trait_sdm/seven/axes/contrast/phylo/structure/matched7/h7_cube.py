"""Construct a forest-specific cube with no held-site captures used for allocation."""
from h7 import *
def cube_task(k):
 f=forests[k]
 a=data[data.f!=f]
 b=data.drop_duplicates('key')[['key','digit','log_band','log_pf','log_dur','log_mass']].copy()
 b['f']=f;b['panel']=f
 b=b.merge(profiles[['f']+layers],on='f').merge(H[['f','key','H']],how='left',on=['f','key'])
 pred,Q,sim,info=train(a,b,'full',.02,'split10',1200,20261224+k)
 out=b[['f','key','H']].copy()
 out['seen']=b.key.isin(a.key)
 out['pred']=pred
 out['lower90'],out['upper90']=np.quantile(sim,[.05,.95],axis=0)
 for i in range(7):
  out['share'+str(i)]=Q[:,i]
  out['score'+str(i)]=b.H*Q[:,i]
 return out
if __name__=='__main__':
 with Pool(4) as pool:out=pd.concat(pool.map(cube_task,range(len(forests))))
 x=out.merge(pd.read_csv('h7_held.csv'),on=['f','key'],validate='one_to_many')
 assert len(x)==77 and np.allclose(x.pred_x,x.pred_y)
 assert np.allclose(out.filter(regex='^score').sum(1,min_count=7),out.H,equal_nan=True)
 assert len(out)==230 and out.H.count()==80
 out.to_csv('h7_cube.csv',index=False)
 print(out.groupby('f').H.count())
