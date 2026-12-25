"""Geographic cross-validation. Run from rank7."""
from rank7 import *
from types import FunctionType
folder=Path('../macro/environment') if Path('../macro/environment').exists() else Path('.')
env=pd.read_csv(folder/'environment.csv').set_index('f')
def blocks(e,scheme):
 if scheme=='broad':z=np.where(e.lat<-15,'south','north')
 elif scheme=='longitude':z=np.where(e.lon<-55,'west','east')
 else:z=np.where(e.lat<-15,'south',np.where(e.lon<(-60 if scheme=='west60' else -70),'west','north_east'))
 return pd.Series(z,index=e.index)
pair=pd.read_csv('paired.csv.gz').query("method=='capture' and obs1!=0 and obs2!=0").copy()
for j in '12':pair['f'+j]=pair['p'+j].str.split('|',regex=False).str[0]
def weight(h):
 w=1/h.groupby(['held','p1','p2']).sa.transform('size')
 w/=w.groupby(h.held).transform('sum')
 w/=w.groupby(h.region).transform('sum')
 return (w/w.sum()).values
def run(job):
 scheme,key,model=job
 ee=env.loc[g.index].copy()
 reg=blocks(ee,scheme)
 fs=reg.index[reg==key]
 train=d[d.f.isin(reg.index.difference(fs))]
 te=d[d.f.isin(fs)]
 assert set(te.f)==set(fs) and len(set(train.f)|set(te.f))==10
 ctx=g.join(ee[['tree','temperature']])
 if model=='geo':ctx['temperature']=ee.lat;ctx['tree']=ee.lon
 if model.startswith('within'):
  for col in ['temperature','tree']:ctx[col]-=ctx[col].groupby(reg).transform('mean')
 metric={'geo':'treeTemp','within':'treeTemp','withinT':'temperature','withinC':'tree'}.get(model,model)
 fit2=FunctionType(fit.__code__,dict(fit.__globals__,g=ctx),argdefs=fit.__defaults__)
 name=model if model in ['profile','fixed'] else 'joint'
 if name!='joint':metric='d30'
 out,v=fit2(train,te,name,scale_metric=metric)
 if scheme=='main' and model=='treeTemp':
  altered,_=fit2(train,te.assign(n=100,u=23,q=.3,r=2),name,scale_metric=metric)
  assert np.array_equal(out.pred,altered.pred)
 y=out.set_index(['p','s']).pred
 z=pair[pair.f1.isin(fs)&pair.f2.isin(fs)].copy()
 def diff(j):
  def one(s):return y.reindex(pd.MultiIndex.from_frame(z[['p'+j,s]])).values
  return one('sa')-one('sb')
 l=diff('1');r=diff('2')
 assert np.all(l*r>=-1e-12)
 z['shift']=100*(abs(r)-abs(l));z['observed']=100*z.delta
 z['right']=((l*z.obs1>0)&(r*z.obs2>0)).astype(float)
 z['hit']=np.where((abs(z['shift'])<1e-9)|(abs(z.observed)<1e-9),.5,(z['shift']*z.observed>0)*1.)
 z['joint']=z.hit*z.right
 z['fixed']=abs(z.observed);z['mae']=abs(z['shift']-z.observed)
 z['gain']=z.fixed-z.mae;z['size']=abs(z['shift'])
 z['region']=key;z['model']=model;z['scheme']=scheme
 for k in ['temperature','tree']:z[k]=z.f2.map(ee[k])-z.f1.map(ee[k])
 z['aligned']=z.temperature*z.tree>0
 z['compressed']=(z.temperature*z.observed<0)*1.
 z['signed']=np.sign(z.temperature)*z.observed
 z['transfer']=np.sign(z.temperature)*z['shift']
 z['seen']=z.sa.isin(train.s)&z.sb.isin(train.s)
 return z,[scheme,key,model,'|'.join(sorted(fs)),len(set(train.f)),v[6],v[7]]
models=['fixed','profile','geo','temperature','tree','treeTemp','withinT','withinC','within']
if __name__=='__main__':
 jobs=[(scheme,key,model) for scheme in ['main','broad','longitude','west60'] for key in sorted(blocks(env.loc[g.index],scheme).unique()) for model in models]
 with Pool(4) as pool:runs=pool.map(run,jobs)
 a=pd.concat([x for x,_ in runs])
 pd.DataFrame([v for _,v in runs],columns='scheme region model held train beta1 beta2'.split()).to_csv('region_fits.csv',index=False)
 a[(a.scheme=='main')&a.model.isin(models)]['region model held p1 p2 sa sb stable complete deep obs1 obs2 observed shift aligned signed right hit gain'.split()].to_csv('region_pairs.csv.gz',index=False)
 rows=[]
 for (scheme,model),h in a.groupby(['scheme','model']):
  s=h[h.stable]
  for scope,t in [('stable',s),('all',h),('deep',s[s.deep]),('complete',s[s.complete]),('seen',s[s.seen]),('other',s[(s.sa!='artibeus_lituratus')|(s.sb!='carollia_perspicillata')]),('aligned',s[s.aligned]),('opposed',s[~s.aligned])]:
   for key,z in [('mean',t),*list(t.groupby('region'))]:
    if z.empty:continue
    w=weight(z);cols='stable right hit joint fixed mae gain size compressed signed transfer'.split()
    rows.append([scheme,model,scope,key,z.region.nunique(),z.held.nunique(),len(z),z.groupby(['sa','sb']).ngroups,*[w@z[k].values for k in cols]])
 o=pd.DataFrame(rows,columns='scheme model scope region regions edges rows dyads persistence ranks direction joint fixed mae gain size compressed signed transfer'.split())
 o.to_csv('region_tests.csv',index=False)
 print(o.query("scheme=='main' and region=='mean' and scope=='stable'").round(3).to_string(index=False))
