from prep import *
from scipy.linalg import block_diag,helmert
from scipy.stats import t
out=[];slopes=[];support=[]
def fit(label,profile='main',panel='all',wing=('ratio',),extra=(),perm=0,tree=-1,omit='',species='',within=True,fixed=False,scale=None,rich=False):
 nm=['short',*wing,'mass',*extra]
 d=c[c.bat.isin(keys)].dropna(subset=nm+['upper_share','foraging_group'])
 if panel=='insects':d=d[d.foraging_group.isin(['aerial','animal_glean'])&(d.diet_invertebrate_pct>=50)]
 elif panel in ('acoustic','capture'):d=d[d.method==panel]
 elif panel!='all':d=d[d.foraging_group==panel]
 if label=='brief':d=d[d.distance<=3.43]
 group=['forest','method']+(['foraging_group'] if within else [])
 v=d.merge(e[e.label==profile],on='forest',validate='many_to_one').sort_values(group+['bat'])
 v=v[(v.forest!=omit)&(v.bat!=species)]
 v=v[v.groupby(group).bat.transform('size')>=2]
 assert not v.duplicated(['forest','method','bat']).any()
 u=v.drop_duplicates('bat');f=v.drop_duplicates('forest').set_index('forest');idx=f.index.get_indexer(v.forest)
 met=['density','run','amount']
 if scale is None:scale=(u[nm].mean(),u[nm].std(ddof=0),f[met].mean(),f[met].std(ddof=0))
 mu,sig,m,s=scale
 S=((v[nm]-mu)/sig).values
 L=['short*'+j for j in wing]+nm
 D=np.c_[S[:,0,None]*S[:,1:1+len(wing)],S]
 if label=='guild_center':
  gu=u.groupby('foraging_group')[nm].mean().loc[v.foraging_group]
  D[:,0]=np.prod((v[nm].values[:,:2]-gu.values[:,:2])/sig.values[:2],axis=1)
 if label=='peak_control':
  D=np.c_[D,S[:,1]*S[:,3]];L+=['peak*ratio']
 if rich:
  D=np.c_[D,S[:,0]*S[:,2],S[:,1]*S[:,2],S[:,0]**2,S[:,1]**2]
  L+=['short*mass','ratio*mass','short2','ratio2']
 if not within and label!='all72':
  G=pd.get_dummies(v.foraging_group,drop_first=True,dtype=float)
  D=np.c_[D,G];L+=list(G.columns)
 if label in ['main','bones','aerial','insects','fruit','animal_glean','pooled','overlap']:
  v[['forest','method','bat','foraging_group','upper_share','distance','ratio','alloc','mass','density','run','shots']].to_csv(label+'_panel.csv',index=False)
  for i in [False,True]:
   for j in [False,True]:
    sub=v[((S[:,0]>0)==i)&((S[:,1]>0)==j)]
    support.append([label,i,j,len(sub),sub.bat.nunique(),sub.forest.nunique(),np.exp(-mu.short),np.exp(mu.iloc[1]),s.density,s.run])
 H=block_diag(*[helmert(len(i)) for _,i in v.groupby(group)])
 Z=H@np.eye(len(keys))[keys.get_indexer(v.bat)]
 V=.5*np.eye(len(H))+.5*Z@(.5*np.eye(len(keys))+.5*(C.mean(0) if tree<0 else C[tree]))@Z.T
 W=np.linalg.solve(np.linalg.cholesky(V),H)
 ac=v.method.eq('acoustic').values[:,None]*1.
 B=Z if fixed else W@D
 if ac.std()>0:B=np.c_[B,W@(D*(ac-ac.mean()))]
 Q,sv,_=np.linalg.svd(B,full_matrices=False);Q=Q[:,sv>1e-8]
 R=W-Q@(Q.T@W);y=R@v.upper_share.values
 df=len(y)-Q.shape[1]-len(L)
 if df<2:return
 sh=v.groupby('forest').method.apply(lambda x:tuple(sorted(set(x)))).reindex(f.index)
 rng=np.random.default_rng(943)
 ix=np.tile(np.arange(len(f)),(perm+1,1))
 for j in sh.groupby(sh).indices.values():ix[1:,j]=rng.permuted(ix[1:,j],axis=1)
 M=np.array([R@(D*(idx==i)[:,None]) for i in range(len(f))]).reshape(len(f),-1)
 for z in met:
  x=(f[z].values-m[z])/s[z]
  A=R@(D*x[idx,None])
  if label=='joint':
   if z=='amount':continue
   other='density' if z=='run' else 'run'
   A=np.c_[A,R@(D*((f[other].values-m[other])/s[other])[idx,None])]
   df=len(y)-Q.shape[1]-A.shape[1]
  if np.linalg.matrix_rank(A)<len(L):continue
  assert np.allclose(A[:,:len(L)],(x@M).reshape(len(y),len(L)))
  P=np.linalg.pinv(A);b=P@y;err=np.linalg.norm(y-A@b)/np.sqrt(df)
  se=np.linalg.norm(P,axis=1)*err;crit=t.ppf(.975,df)
  pp=np.full(len(L),np.nan)
  if perm and z!='amount':
   high=np.zeros(len(L));n=0
   for order in np.array_split(ix[1:],int(np.ceil(perm/80))):
    T=(x[order]@M).reshape(-1,*A.shape)
    inv=np.linalg.pinv(T);beta=inv@y
    ts=beta*np.sqrt(df)/(np.linalg.norm(inv,axis=2)*np.linalg.norm(y-(T@beta[:,:,None])[:,:,0],axis=1)[:,None])
    ok=np.isfinite(ts).all(1)
    high+=np.sum(abs(ts[ok])>=abs(b/se)-1e-10,axis=0);n+=ok.sum()
   pp=(high+1)/(n+1)
  for j,name in enumerate(L):
   out.append([label,omit,species,tree,z,name,len(f),len(u),len(v),f.shots.sum(),df,b[j],b[j]-crit*se[j],b[j]+crit*se[j],2*t.sf(abs(b[j]/se[j]),df),pp[j]])
  if not omit and not species and tree<0:
   for j,name in enumerate(wing):
    for h in [-1,0,1]:
     w=np.zeros(len(b));w[len(wing)]=1;w[j]=h
     de=crit*np.linalg.norm(w@P)*err
     slopes.append([label,z,name,h,np.exp(mu[name]+h*sig[name]),w@b,w@b-de,w@b+de])
 return f.index,u.bat,scale
def save():
 pd.DataFrame(out,columns='model omit species_out tree metric term forests species rows shots df beta lo hi p p_shuffle'.split()).to_csv('effects.csv',index=False,float_format='%.8g')
 pd.DataFrame(slopes,columns='model metric wing z value beta lo hi'.split()).to_csv('slopes.csv',index=False)
 pd.DataFrame(support,columns='model shorter higher_ratio rows species forests distance_center ratio_center density_sd run_sd'.split()).to_csv('support.csv',index=False)
if __name__=='__main__':
 ff,uu,sc=fit('main',perm=1999)
 fit('pooled',within=False)
 fit('bones',wing=['ratio','alloc'],perm=999)
 fit('segments',wing=['MC','PH'],perm=999)
 for p in ['aerial','insects','fruit','animal_glean','capture','acoustic']:fit(p,panel=p,perm=999 if p in ['aerial','insects','fruit','animal_glean'] else 0)
 save()
 for p in ['overlap','wide','mid','near','days','hq','ten','fifteen']:fit(p,profile=p)
 fit('fixed',fixed=True);fit('frequency',extra=['voice_low']);fit('full',wing=['ratio','alloc'],extra=['voice_low','FA']);fit('brief');fit('rich',rich=True)
 for i in range(20):fit('trees',tree=i,scale=sc)
 for i in ff:fit('drop',omit=i,scale=sc)
 for i in uu:fit('species',species=i,scale=sc)
 save()
