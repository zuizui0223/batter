"""Run from rank7 with the macro environment table."""
from rank7 import *
folder=Path('../macro/environment') if Path('../macro/environment').exists() else Path('.')
env=pd.read_csv(folder/'environment.csv').set_index('f')
for col in ['rain','temperature','layers','npp','loss','tree']:
 if col in env:g[col]=env[col].reindex(g.index)
test=pd.read_csv('paired.csv.gz').query("method=='capture' and stable").copy()
def run(arg,detail=False):
 m,fs=arg
 tr=d[~d.f.isin(fs)];te=d[d.f.isin(fs)]
 out,v=fit(tr,te,'profile' if m=='profile' else 'joint',scale_metric='d30' if m=='profile' else m)
 z=test[test.held=='|'.join(fs)].copy()
 y=out.set_index(['p','s']).pred
 def sg(i):
  def values(k):return y.reindex(pd.MultiIndex.from_frame(z[['p'+i,'s'+k]])).values
  return values('a')-values('b')
 l=sg('1');r=sg('2')
 assert np.all(l*r>=-1e-12)
 e=abs(r)-abs(l)
 if m=='d30':assert np.allclose(z.forecast,e,atol=1e-7)
 z['pred']=e*100;z['obs']=z.delta*100
 z['hit']=np.where(abs(e*z.delta)<1e-12,.5,e*z.delta>0)
 z['mae']=abs(z.pred-z.obs)
 z['correct']=((l*z.obs1>0)&(r*z.obs2>0)).astype(float)
 z['fixed']=abs(z.obs)
 z['mag']=abs(z.pred)
 if detail:return z[['pred']].assign(metric=m)
 result=[]
 for case,h in [('stable',z),('complete',z[z.complete]),('deep',z[z.deep]),('other',z[(z.sa!='artibeus_lituratus')|(z.sb!='carollia_perspicillata')])]:
  if not len(h):continue
  stats=h.groupby(['p1','p2'])[['hit','mae','correct','fixed','mag']].mean().mean()
  result.append([m,case,'|'.join(fs),len(h),*stats,v[6],v[7]])
 return result
if __name__=='__main__':
 from pathlib import Path
 import sys
 ms=sys.argv[1:] or ['profile','d30','layers','rain','temperature','npp','loss','tree','treeTemp']
 with Pool(5) as pool:
  for m in ms:
   if m not in ['profile','treeTemp']:assert g[m].notna().all()
   result=pool.map(run,[(m,fs) for fs in folds if len(fs)==2])
   a=pd.DataFrame([row for res in result for row in res],columns='metric scope held rows direction mae ranks fixed magnitude coefficient second'.split())
   a.to_csv(folder/('z_'+m+'.csv'),index=False)
   print(m,a[a.scope=="stable"].mean(numeric_only=True).round(4).to_dict(),flush=True)
