"""Species-level search-call components interacting with landscape structure."""
from balance import *
envs=['G_d30','D_gap7']
profiles=pd.read_csv('balanced_profiles.csv')
def sample(sc='main'):
 return panel(profiles[profiles.scenario==sc])
def arrays(a,case='main',rho=.02,tree=K,terms=envs):
 if case=='family':a=a[a.family=='Phyllostomidae']
 if case=='n10':a=a[a.total>=10]
 if case=='AR':a=a.dropna(subset='log_ar')
 if case=='no_common':a=a[~a.key.isin(['carollia_perspicillata','artibeus_lituratus'])]
 a=filter_d(a,True)
 a['pc']=pca(d,a)[0][:,0]
 fields=['digit','log_mass']+calls+['pc']+(['log_ar'] if case=='AR' else [])
 sp=a.drop_duplicates('key')[fields]
 T=((a[fields]-sp.mean())/sp.std()).values
 Z=a.drop_duplicates('f')[terms]
 C=((a[terms]-Z.mean())/Z.std()).values
 N=pd.get_dummies(a[['key','panel']],dtype=float).values
 if case=='effort':N=np.column_stack([N,T[:,:5]*np.log(a.r.values[:,None])])
 Q=null_space(N.T).T
 n=a.total.values;r=a.r.values
 u=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r))
 y=Q@np.log((u+.5)/(n-u+.5)/r)
 B=(Q*((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*rho)))@Q.T
 ix=ids(a);R=C@C.T/len(terms)
 V=[tree[np.ix_(ix,ix)]*R,(ix[:,None]==ix[None,:])*R,np.eye(len(a))]
 if case=='forcedK':V=[V[0],V[2]]
 X=Q@np.hstack([T*c[:,None] for c in C.T])
 return y,X,B,np.array([Q@v@Q.T for v in V]),fields,[len(a),len(sp),len(Z)]
def indices(fields,m,ne):
 idx=[0,1]+([6] if len(fields)>6 else [])
 idx+= [2,3,4] if m=='joint' else [fields.index(m)]
 return [v+i*len(fields) for i in range(ne) for v in idx]
def fits(a,case='main',rho=.02,tree=K,terms=envs):
 y,X,B,V,fields,info=arrays(a,case,rho,tree,terms)
 for m in ['pc']+calls+['joint']:
  idx=indices(fields,m,len(terms))
  A=X[:,idx]
  assert np.linalg.matrix_rank(A)==len(idx)
  b,G,v,_=reml(y,A,B,V)
  for j,k in enumerate(idx):
   if k>=len(fields) or k not in [2,3,4,5]:continue
   se=np.sqrt(G[j,j]);ci=t.ppf(.975,info[2]-1)*se
   yield [m,fields[k],*info,b[j],se,b[j]-ci,b[j]+ci,2*t.sf(abs(b[j]/se),info[2]-1),v[0]]
if __name__=='__main__':
 a=sample()
 s=filter_d(a,True).drop_duplicates('key')
 corr=s[calls+['digit','log_mass']].corr()
 corr['VIF']=np.diag(np.linalg.inv(corr))
 corr.to_csv('acoustic_corr.csv')
 rows=[]
 for sc in profiles.scenario.unique():
  for case in (['main','n10','family','effort','no_common','AR','forcedK','raw','density_only','rho0','rho10'] if sc=='main' else ['main']):
   terms={'raw':['d30','gap7'],'density_only':['G_d30']}.get(case,envs)
   for row in fits(sample(sc),case,{'rho0':0,'rho10':.10}.get(case,.02),terms=terms):rows.append([sc,case,*row])
 labels='model trait rows species forests beta se lo hi p phyvar'.split()
 r=pd.DataFrame(rows,columns=['scenario','case']+labels)
 r.to_csv('acoustic_models.csv',index=False)
 print(r.head(7).round(4).to_string(index=False),flush=True)
 assert abs(r.iloc[0].beta-.859127398)<1e-6
 rows=[]
 for field in ['f','key']:
  for key in filter_d(a,True)[field].unique():
   for row in fits(a[a[field]!=key]):rows.append([field,key,*row])
 for i,k in enumerate(trees):
  for row in fits(a,tree=k):rows.append(['tree',i,*row])
 v=pd.DataFrame(rows,columns=['omit','id']+labels)
 v.to_csv('acoustic_influence.csv',index=False)
 print(v.groupby(['model','trait','omit']).beta.agg(['min','max']).round(3))
