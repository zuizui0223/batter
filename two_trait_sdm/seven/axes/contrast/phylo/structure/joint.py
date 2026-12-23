from structure import *
a=filter_d(cohort(),True)
rows=[]
for fields in [['gap','d25'],['gap','d20'],['gap','heterogeneity'],['gap','d25','heterogeneity'],['gap','grid30'],['grid25','grid30']]:
 models=[build(a.assign(C=a[name]),'response') for name in fields]
 y,_,B,_,_,_=models[0]
 X=np.column_stack([m[1] for m in models])
 beta,G,_,_=reml(y,X,B,np.mean([m[3] for m in models],0))
 for i,name in enumerate(fields):
  j=3*i+1;ci=t.ppf(.975,9)*np.sqrt(G[j,j])
  rows.append(['+'.join(fields),name,beta[j],beta[j]-ci,beta[j]+ci])
joint=pd.DataFrame(rows,columns='terms field beta lo hi'.split())
joint.to_csv('joint.csv',index=False)
print(joint.round(3))
a['pc']=pca(d,a)[0][:,0]
fields=['digit','pc','log_mass']
sp=a.drop_duplicates('key')[fields]
traits=((a[fields]-sp.mean())/sp.std()).values
fs=a.drop_duplicates('f').set_index('f')
ix=fs.index.get_indexer(a.f)
n=a.total.values;r=a.r.values
u=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r))
y=np.log((u+.5)/(n-u+.5)/r)
w=1/np.sqrt((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*.02))
N=pd.get_dummies(a[['key','panel']],dtype=float).values
Q=null_space((N*w[:,None]).T).T*w
Y=Q@y
rng=np.random.default_rng(241226)
perms=np.vstack([np.arange(len(fs)),rng.permuted(np.tile(np.arange(len(fs)),(9999,1)),axis=1)])
rows=[]
main=pd.read_csv('models_structure.csv').query("scenario=='primary' and endpoint=='response' and case=='main' and rho==.02").set_index('environment')
for family in [primary,extra[-7:]]:
 stats=[]
 for name in family:
  e=fs[name]
  E=((e-e.mean())/e.std()).values[perms][:,ix]
  X=np.stack([(E*v)@Q.T for v in traits.T],axis=2)
  Xt=X.transpose(0,2,1)
  G=np.linalg.inv(Xt@X)
  bet=(G@Xt)@Y
  residual=Y-(X@bet[:,:,None])[:,:,0]
  stats.append(abs(bet[:,1])/np.sqrt(G[:,1,1]*(residual**2).sum(1)/(len(Y)-3)))
 p=2*t.sf(abs(main.loc[family].pc1/main.loc[family].se),9)
 o=p.argsort();holm=np.maximum.accumulate(p[o]*np.arange(len(p),0,-1)).clip(0,1)[o.argsort()]
 for k,s in enumerate(stats):
  rows.append([family[k],p[k],holm[k],(s>=s[0]).mean(),(np.max(stats,axis=0)>=s[0]).mean()])
out=pd.DataFrame(rows,columns='feature nominal holm wls_perm wls_max'.split())
out.to_csv('screen.csv',index=False)
print(out.round(4))
