from prep import *
from scipy.linalg import block_diag,helmert
from scipy.stats import t
results=[];checks=[]
def fit(label,profile='main',panel='all',extra=[],gear=True,rho=.5,lam=.5,tree=-1,omit='',fixed=False,perm=0):
 nm=['linear' if label=='linear' else 'short','ratio','mass']+extra
 d=c[c.bat.isin(keys)&c.forest.ne(omit)].dropna(subset=nm+['upper_share'])
 if panel=='insects':d=d[d.foraging_group.isin(['aerial','animal_glean'])&(d.diet_invertebrate_pct>=50)]
 elif panel in ('acoustic','capture'):d=d[d.method==panel]
 elif panel!='all':d=d[d.foraging_group==panel]
 if label=='brief':d=d[d.distance<=3.43]
 b=e[e.label==profile]
 group=['forest','method']+(['foraging_group'] if label=='within' else [])
 v=d.merge(b,on='forest',validate='many_to_one').sort_values(group+['bat'])
 v=v[v.groupby(group).bat.transform('size')>=2]
 assert not v.duplicated(['forest','method','bat']).any()
 H=block_diag(*[helmert(len(i)) for _,i in v.groupby(group)])
 Z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
 V=(1-rho)*np.eye(len(H))+rho*Z@((1-lam)*np.eye(len(keys))+lam*(C.mean(0) if tree<0 else C[tree]))@Z.T
 W=np.linalg.solve(np.linalg.cholesky(V),H)
 y=W@v.upper_share.values
 u=v.drop_duplicates('bat')[nm];S=((v[nm]-u.mean())/u.std(ddof=0)).values
 f=v.drop_duplicates('forest').set_index('forest');idx=f.index.get_indexer(v.forest)
 ac=v.method.eq('acoustic').values[:,None]*1.
 B=W@S
 if fixed:B=Z
 if gear and ac.std()>0:B=np.c_[B,W@(S*(ac-ac.mean()))]
 Q,sv,_=np.linalg.svd(B,full_matrices=False);Q=Q[:,sv>1e-8]
 R=W-Q@(Q.T@W);a=y-Q@(Q.T@y)
 if label in ['main','overlap']:
  v[['forest','method','bat','foraging_group','upper_share','distance','ratio','alloc','mass','shots']].to_csv(label+'_panel.csv',index=False)
 sh=v.groupby('forest').method.apply(lambda m:tuple(sorted(set(m)))).reindex(f.index)
 rng=np.random.default_rng(302)
 ix=np.tile(np.arange(len(f)),(perm+1,1))
 for j in sh.groupby(sh).indices.values():ix[1:,j]=rng.permuted(ix[1:,j],axis=1)
 for z in ['frag','split','barrier','run','step','sd','amount','conditional','adjusted']:
  zz=['frag','amount','density'] if z=='adjusted' else (['split','amount'] if z=='conditional' else [z])
  x=((f[zz]-f[zz].mean())/f[zz].std(ddof=0)).values
  if not np.isfinite(x).all():continue
  df=len(y)-Q.shape[1]-len(nm)*len(zz)
  if df<=0:continue
  mat=np.array([R@(S*(idx==i)[:,None]) for i in range(len(f))])
  M=mat.reshape(len(f),-1)
  def design(orders):
   return (x[orders].transpose(0,2,1)@M).reshape(len(orders),len(zz),len(a),len(nm)).transpose(0,2,1,3).reshape(len(orders),len(a),-1)
  A=design(ix[:1])[0]
  if np.linalg.matrix_rank(A)<A.shape[1]:continue
  pi=np.linalg.pinv(A);b=pi@a;err=np.linalg.norm(a-A@b)/np.sqrt(df);se=np.linalg.norm(pi,axis=1)*err
  pp=np.nan
  if perm and z not in ['adjusted','sd','conditional']:
   high=0
   for orders in np.array_split(ix[1:],int(np.ceil(perm/100))):
    T=design(orders);inv=np.linalg.pinv(T);beta=inv@a
    ts=beta[:,0]*np.sqrt(df)/(np.linalg.norm(inv[:,0,:],axis=1)*np.linalg.norm(a-(T@beta[:,:,None])[:,:,0],axis=1))
    high+=np.sum(abs(ts)>=abs(b[0]/se[0]))
   pp=(1+high)/(1+perm)
  for j,name in enumerate(nm):
   delta=t.ppf(.975,df)*se[j]
   results.append(dict(label=label,omit=omit,tree=tree,metric=z,term=name,forests=len(f),species=len(u),rows=len(v),shots=f.shots.sum(),df=df,b=b[j],lo=b[j]-delta,hi=b[j]+delta,p=2*t.sf(abs(b[j]/se[j]),df),p_shuffle=pp if j==0 else np.nan))
 return f.index
forests=fit('main',perm=1999)
for p in ['ten','fifteen','near','days','hq','overlap','wide','mid']:fit(p,profile=p,perm=999 if p in ['ten','overlap'] else 0)
for p in ['insects','aerial','animal_glean','fruit','capture','acoustic']:fit(p,panel=p,perm=999 if p=='insects' else 0)
fit('within');fit('fixed',fixed=True);fit('bones',extra=['alloc'],perm=999);fit('full',extra=['alloc','voice_low','FA']);fit('brief');fit('linear')
fit('frequency',extra=['voice_low']);fit('insect_freq',panel='insects',extra=['voice_low']);fit('insect_bones',panel='insects',extra=['alloc']);fit('insect_fixed',panel='insects',fixed=True)
for j in sorted(set(c[c.foraging_group.isin(['aerial','animal_glean'])].forest)&set(forests)):fit('idrop',panel='insects',omit=j)
for i in range(20):fit('trees',tree=i)
for i in forests:fit('drop',omit=i)
pd.DataFrame(results).to_csv('effects.csv',index=False,float_format='%.9g')
