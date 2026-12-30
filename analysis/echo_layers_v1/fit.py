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
 if profile=='height':
  b=e[((e.label=='low')&e.forest.isin(['Carlos_Botelho','Catuaba']))|((e.label=='mid')&(e.forest=='MorroSaoPedro'))].copy()
  # Carlos upper net 8 to 10.5 m
  j=b.forest.eq('Carlos_Botelho')
  for z in ['D','G','G10']:b.loc[j,z]=.8*b.loc[j,z]+.2*e.loc[(e.label=='mid')&e.forest.eq('Carlos_Botelho'),z].iloc[0]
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
 if label=='main':
  v[['forest','method','bat','foraging_group','upper_share','distance','ratio','alloc','mass','D','G','shots']].to_csv('panel.csv',index=False)
 f=v.drop_duplicates('forest').set_index('forest');idx=f.index.get_indexer(v.forest)
 ac=v.method.eq('acoustic').values[:,None]*1.
 B=W@S
 if fixed:B=Z
 if gear and ac.std()>0:B=np.c_[B,W@(S*(ac-ac.mean()))]
 Q,sv,_=np.linalg.svd(B,full_matrices=False);Q=Q[:,sv>1e-8]
 R=W-Q@(Q.T@W);a=y-Q@(Q.T@y)
 df=len(y)-Q.shape[1]-len(nm)
 for z in ['D','G','G10']:
  x=((f[z]-f[z].mean())/f[z].std(ddof=0)).values
  def calc(x):
   A=R@(S*x[idx,None]);P=np.linalg.pinv(A);b=P@a
   se=np.sqrt(np.diag(P@P.T)*np.sum((a-A@b)**2)/df)
   return b,se,A
  b,se,A=calc(x)
  if df<=0 or np.linalg.matrix_rank(A)<len(nm):continue
  pp=np.nan
  if perm:
   rng=np.random.default_rng(324)
   groups=list(v.groupby('forest').method.apply(lambda x:','.join(sorted(set(x)))).reindex(f.index).groupby(lambda i:','.join(sorted(set(v.loc[v.forest==i,'method'])))).indices.values())
   n=0
   for _ in range(perm):
    xp=x.copy()
    for g in groups:xp[g]=rng.permutation(x[g])
    bp,sp,_=calc(xp);n+=abs(bp[0]/sp[0])>=abs(b[0]/se[0])
   pp=(1+n)/(1+perm)
  full=np.c_[B,W@(S*x[idx,None])];pi=np.linalg.pinv(full);coef=pi@y
  err=np.linalg.norm(y-full@coef)/np.sqrt(df)
  for j,name in enumerate(nm):
   delta=t.ppf(.975,df)*se[j]
   results.append(dict(label=label,omit=omit,tree=tree,metric=z,term=name,forests=len(f),species=len(u),rows=len(v),shots=f.shots.sum(),df=df,main=coef[j] if not fixed else np.nan,mainSE=np.linalg.norm(pi[j])*err if not fixed else np.nan,b=b[j],lo=b[j]-delta,hi=b[j]+delta,p=2*t.sf(abs(b[j]/se[j]),df),p_shuffle=pp if j==0 else np.nan))
 return f.index
forests=fit('main',perm=1999)
for p in ['insects','acoustic','capture','fruit','aerial','animal_glean']:fit(p,panel=p,perm=999 if p=='insects' else 0)
for p in ['days','near','hq','mid','high','raised','height']:fit(p,profile=p)
fit('linear');fit('within');fit('fixed',fixed=True);fit('pooled',gear=False)
fit('bones',extra=['alloc']);fit('frequency',extra=['voice_low']);fit('full',extra=['alloc','voice_low','FA'])
for i in [.1,.9]:fit('lambda'+str(i),lam=i);fit('rho'+str(i),rho=i)
for i in range(20):fit('trees',tree=i)
for p in ['same10','same15','same20']:
 fit(p,profile=p,perm=999)
 for j in forests:fit(p+'drop',profile=p,omit=j)
fit('brief');fit('mid_test',profile='mid',perm=999)
for i in forests:fit('drop',omit=i)
r=pd.DataFrame(results);r.to_csv('effects.csv',index=False)
print('Completed',len(r))
