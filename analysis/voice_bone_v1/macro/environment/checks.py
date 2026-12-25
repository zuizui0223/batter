from robust import *
def compare(a,feature,label):
 a=a.copy()
 y=a.delta.values
 x=a[feature].values
 Q,k,W=design(a)
 # An equal-dyad training sensitivity recomputes each species-pair denominator inside each fold.
 tag=pd.factorize(a.s1+'|'+a.s2)[0]
 m=np.bincount(tag)
 q=np.array([np.divide(u,np.maximum(np.bincount(tag,weights=u)[tag],1)) for u in (Q>0).astype(float)])
 S=1/m[tag]/len(m)
 mask=(a.s1=='artibeus_lituratus')&(a.s2=='carollia_perspicillata')
 for method,train,weight in [('edge',Q,W),('dyad',q,S)]:
  est=predict(x,y,train,k)
  for sub,flag in [('all',np.ones(len(m[tag]),bool)),('focal',mask.values),('others',~mask.values)]:
   if not flag.any():continue
   wt=weight*flag;wt/=wt.sum()
   results.append([feature,label,method,sub,flag.sum(),len(set(tag[flag])),wt@np.where(abs(est*y)<1e-10,.5,est*y>0),wt@abs(y),wt@(abs(y)-abs(y-est))])
results=[]
n=d.groupby(['landscape_id','taxon_key']).n.sum()
for name in ['rain','FD']:
 a=w.dropna(subset=[name]).copy()
 for j in '12':
  a['n'+j]=[min(n.loc[f,s1],n.loc[f,s2]) for f,s1,s2 in zip(a['f'+j],a.s1,a.s2)]
 compare(a,name,'primary')
 compare(a[(a.n1>=10)&(a.n2>=10)],name,'min10')
 for taxon in ['artibeus_lituratus','carollia_perspicillata']:
  compare(a[(a.s1!=taxon)&(a.s2!=taxon)],name,'no_'+taxon)
 compare(a[~a.f1.isin(['Rio_Itaya','Madre_Selva'])&~a.f2.isin(['Rio_Itaya','Madre_Selva'])],name,'omit_peru_pair')
df=pd.DataFrame(results,columns='feature case weighting subset rows dyads direction fixed gain'.split())
df.to_csv('checks.csv',index=False)
print(df.query("subset=='all' or (case=='primary' and weighting=='edge')").round(3).to_string(index=False))
