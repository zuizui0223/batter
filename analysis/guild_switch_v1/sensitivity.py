from data import *
from scipy.linalg import helmert,block_diag
from scipy.stats import t,false_discovery_control
out=[];site=[]
for tag,ss in [('all_mass',u[(~u.rank_only)&u.mass.notna()&u.bat.isin(keys)]),('strict90',s[(s.g=='F')|(s.diet_invertebrate_pct>=90)]),('n10',s[s.n>=10]),('capture',s[s.method=='capture']),('recording',s[s.method=='acoustic'])]:
 for gs in ['FA','AG','FG']:
  b=ss[ss.g.isin(list(gs))]
  c=b.groupby(['site','g']).size().unstack(fill_value=0).reindex(columns=list(gs),fill_value=0)
  x=b[b.site.isin(c.index[c.min(axis=1)>=2])].sort_values(['site','g','bat'])
  avg=x.groupby(['site','g']).upper_share.mean().unstack()
  for k,r in avg.iterrows():site.append([gs,k,*[r.get(g,np.nan) for g in 'FAG']])
  for omit in ['none']:
   v=x[x.site!=omit]
   if v.empty:continue
   H=block_diag(*[helmert(len(i)) for _,i in v.groupby('site')])
   Z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
   W=np.linalg.inv(np.linalg.cholesky(.5*np.eye(len(H))+.5*Z@(.5*np.eye(len(keys))+.5*C.mean(0))@Z.T))
   y=W@H@v.upper_share.values
   for cov in [['mass']]:
    X=W@H@np.c_[np.stack([(v.g==g).values for g in gs[1:]],axis=1),v[cov].values]
    P=np.linalg.pinv(X);B=P@y;df=len(y)-len(B);se=np.sqrt(np.diag(P@P.T)*np.sum((y-X@B)**2)/df)
    for i,g in enumerate(gs[1:]):
     out.append([gs,tag,v.forest.nunique(),v.bat.nunique(),g+'-'+gs[0],B[i],B[i]-t.ppf(.975,df)*se[i],B[i]+t.ppf(.975,df)*se[i],2*t.sf(abs(B[i]/se[i]),df)])
z=pd.DataFrame(out,columns='groups panel forests species diff b lo hi p'.split())
z.to_csv('sensitivity.csv',index=False)
print(z.round(4).to_string(index=False))
