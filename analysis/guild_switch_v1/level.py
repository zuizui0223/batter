from data import *
from scipy.linalg import helmert,block_diag
from scipy.stats import t,false_discovery_control
out=[];site=[]
for gs in ['FAG','FA','AG','FG']:
 b=s[s.g.isin(list(gs))]
 c=b.groupby(['site','g']).size().unstack(fill_value=0)
 x=b[b.site.isin(c.index[c.min(axis=1)>=2])].sort_values(['site','g','bat'])
 avg=x.groupby(['site','g']).upper_share.mean().unstack()
 for k,r in avg.iterrows():site.append([gs,k,*[r.get(g,np.nan) for g in 'FAG']])
 for omit in ['none']+list(avg.index):
  v=x[x.site!=omit];H=block_diag(*[helmert(len(i)) for _,i in v.groupby('site')])
  Z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
  W=np.linalg.inv(np.linalg.cholesky(.5*np.eye(len(H))+.5*Z@(.5*np.eye(len(keys))+.5*C.mean(0))@Z.T))
  y=W@H@v.upper_share.values
  for cov in [['mass'],['mass','voice_low','ratio']]:
   X=W@H@np.c_[np.stack([(v.g==g).values for g in gs[1:]],axis=1),v[cov].values]
   P=np.linalg.pinv(X);B=P@y;df=len(y)-len(B);se=np.sqrt(np.diag(P@P.T)*np.sum((y-X@B)**2)/df)
   for i,g in enumerate(gs[1:]):
    out.append([gs,omit,len(cov),g+'-'+gs[0],B[i],B[i]-t.ppf(.975,df)*se[i],B[i]+t.ppf(.975,df)*se[i],2*t.sf(abs(B[i]/se[i]),df)])
z=pd.DataFrame(out,columns='groups omitted terms diff b lo hi p'.split());k=(z.omitted=='none')&(z.groups.str.len()==2)
z.loc[k,'q']=false_discovery_control(z.loc[k,'p']);z.to_csv('positions.csv',index=False)
print(z[z.omitted=='none'].round(4).to_string(index=False))
sites=pd.DataFrame(site,columns='groups site F A G'.split());sites.to_csv('means.csv',index=False);print(sites.round(3))
