from common import *
a=pd.read_csv('world.csv',index_col=0)
w=np.load('world.npz');T=w['C'];T=T/T[:,0,0][:,None,None]
assert len(a)==369 and a.index.is_unique and np.allclose(a.dry,a.bio+a.eco+a.local)
assert np.allclose(a.voice_low,-np.log(a.freq))
a.groupby('dry_quartile').agg(n=('freq','size'),frequency=('freq','mean'),extra_m=('benefit','mean')).to_csv('weather.csv')
def cov(u):
 i=pd.Index(w['keys']).get_indexer(u.index);assert min(i)>=0
 return T[:,i][:,:,i]
def base(u,forest=False,fam=True):
 cols=['realm']+['family']*fam+['source']*forest
 B=np.c_[np.ones(len(u)),pd.get_dummies(u[cols],dtype=float),std(u[['mass']].values)]
 if forest:B=np.c_[B,u.rec,std(u[['FA']].values)]
 return orth(B)
# Climate as a predictor. Profile lambda separately by tree and full model.
records=[]
for label,u in [('all',a),('insect',a[a.insect]),('direct',a[a.direct==1]),('matched',a.dropna(subset=['aspect','loading']))]:
 n=len(u);B=base(u);l=np.arange(21)/20
 for j,Cj in enumerate(cov(u)):
  e,V=np.linalg.eigh(Cj);v=1+l[:,None]*(e-1)
  for model in ['dry','bio eco local','biomeRH humidity withinRH','dry open height lai','desert','bio eco local logsize']+(['bio eco local aspect loading'] if label=='matched' else []):
   cols=model.split();Y=V.T@std(u.voice_low.values);X=V.T@np.c_[B,std(u[cols].values)]
   k=X.shape[1];H=np.linalg.inv(X.T@(X[None,:,:]/v[:,:,None]))
   b=(H@(X.T@(Y/v).T).T[:,:,None])[:,:,0]
   ss=((Y-b@X.T)**2/v).sum(1);h=np.argmin(n*np.log(ss/n)+np.log(v).sum(1))
   for term in cols+(['eco-local'] if 'eco' in cols else []):
    z=np.zeros(k)
    if term=='eco-local':
     for col,sign in [('eco',1),('local',-1)]:z[B.shape[1]+cols.index(col)]=sign*u.dry.std()/u[col].std()
    else:z[B.shape[1]+cols.index(term)]=1
    val=z@b[h];se=np.sqrt(z@H[h]@z*ss[h]/(n-k))
    records.append([label,n,model,term,j,val,se,2*t.sf(abs(val/se),n-k),l[h]])
r=pd.DataFrame(records,columns='panel n model term tree beta se p lam'.split())
r.to_csv('profile.csv',index=False)
m=r.groupby(['panel','n','model','term'],sort=False).agg(beta=('beta','median'),minimum=('beta','min'),maximum=('beta','max'),p=('p','median'),lam=('lam','median')).reset_index()
m.to_csv('climate.csv',index=False)
# Climate as response, same procedure for all niche axes.
rows=[];tests=[];members=[];slopes=[];influence=[]
def compare(panel,u,wing,axes,forest=False,lam=.5,fam=True):
 n=len(u);B=base(u,forest,fam)
 W=np.linalg.inv(np.linalg.cholesky(lam*cov(u).mean(0)+(1-lam)*np.eye(n)))
 A=W@B;S=W@std(u[['voice_low','voice_long']].values);M=W@std(u[wing].values)
 Y=W@std(u[axes].values);X=np.c_[A,S,M];df=n-X.shape[1]
 assert np.linalg.matrix_rank(X)==X.shape[1]
 # For batched bootstrap, project onto nested orthonormal bases.
 Q=orth(A);Qs=orth(resid(A,S));Qm=orth(resid(A,M));Qx=orth(resid(A,np.c_[S,M]))
 def norm(q,y):return ((q.T@y)**2).sum(-2)
 def calc(y):
  den=((y-Q@(Q.T@y))**2).sum(-2)
  both=norm(Qx,y);e=den-both
  return np.stack([(both-norm(q,y))/den for q in (Qm,Qs)]),den,e
 U,den,e=calc(Y)
 beta=np.linalg.lstsq(X,Y,rcond=None)[0][-4:]
 se=np.sqrt(np.diag(np.linalg.inv(X.T@X))[-4:,None]*e/df)
 for i,key in enumerate(['voice_low','voice_long']+wing):
  for j,axis in enumerate(axes):
   slopes.append([panel,key,axis,beta[i,j],se[i,j],2*t.sf(abs(beta[i,j]/se[i,j]),df)])
 if panel in ['core','global']:
  idx=axes.index('upper' if forest else 'eco')
  # Delete one species from GLS using its conditional residual and precision.
  P=W.T@W; raw=np.linalg.solve(W,np.c_[Y[:,idx],X]);G=raw.T@P@raw
  for h,key in enumerate(u.index):
   v=P[h]@raw;gram=G-np.outer(v,v)/P[h,h]
   def loss(cols):
    q=gram[0,cols];return gram[0,0]-q@np.linalg.pinv(gram[np.ix_(cols,cols)])@q
   cols=np.arange(1,len(gram));q=loss(cols);base_loss=loss(cols[:-4])
   influence.append([panel,key,(loss(np.r_[cols[:-4],cols[-2:]])-q)/base_loss,(loss(cols[:-2])-q)/base_loss])
 for block,v in zip(['sonar','wing'],U):
  for name,b,p in zip(axes,v,f.sf(v*den/e*df/2,2,df)):rows.append([panel,n,df,block,name,b,p])
 members.extend([[panel,k] for k in u.index])
 pairs=[('eco','local'),('dry','open')]+([('humidity','upper'),('dry','upper'),('eco','upper'),('dry','plant_share'),('plant_share','upper')] if forest else [])
 R=resid(X,Y);L=np.linalg.cholesky(R.T@R/df);seed=np.random.default_rng(2314)
 boot=[]
 for _ in range(40):
  z=Y-R+seed.standard_normal((100,n,len(axes)))@L.T
  b=calc(z)[0];boot.append(b[0]-b[1])
 d=U[0]-U[1];b=np.concatenate(boot)
 for left,right in pairs:
  i,j=axes.index(left),axes.index(right)
  lo,hi=np.quantile(b[:,i]-b[:,j],[.025,.975])
  tests.append([panel,n,left,right,d[i],d[j],d[i]-d[j],lo,hi])
ar=['aspect','loading'];bones=['ratio','allocation']
axes=['dry','eco','local','open','humidity']
g=a.dropna(subset=ar)
compare('global',g,ar,axes)
compare('outside',g[~g.index.isin(D.index)],ar,axes)
compare('global_diet',g[g.diet_primary].dropna(subset=['plant_share']),ar,axes+['plant_share'])
compare('global_insect',g[g.insect],ar,axes)
for group,method in [('total','pooled'),('core','pooled'),('core','capture'),('strict','pooled')]:
 u=D[(D.group==group)&(D.method==method)].copy()
 u['allocation']=u.PH-u.MC
 u=u.drop(columns='dry').join(a[axes+ar],how='inner')
 assert np.allclose(a.loc[u.index,['mass','voice_low','voice_long']],u[['mass','voice_low','voice_long']])
 ys=axes+['plant_share','upper']
 if group=='total':compare('forest',u.dropna(subset=ar),ar,ys,True)
 else:
  tag=group if method=='pooled' else method
  compare(tag,u,bones,ys,True)
  if tag=='core':
   for l in [0,.95]:compare('lambda'+str(l),u,bones,ys,True,l)
   compare('no_family',u,bones,ys,True,fam=False)
   for name,v in [('bones41',bones),('wings41',ar)]:compare(name,u.dropna(subset=ar),v,ys,True)
b=pd.DataFrame(rows,columns='panel n df block axis unique p'.split())
b['q_panel']=b.groupby('panel').p.transform(bh);b.to_csv('blocks.csv',index=False)
pd.DataFrame(tests,columns='panel n left right gap_left gap_right contrast low high'.split()).to_csv('contrasts.csv',index=False)
pd.DataFrame(members,columns=['panel','species']).to_csv('sets.csv',index=False)

pd.DataFrame(slopes,columns='panel trait axis beta se p'.split()).to_csv('scale_slopes.csv',index=False)
pd.DataFrame(influence,columns='panel omitted sonar wing'.split()).to_csv('deletions.csv',index=False)
u=D.query("group=='core' and method=='pooled'").drop(columns='dry').join(a[axes+ar],how='inner').dropna(subset=ar)
u['allocation']=u.PH-u.MC
assert len(u)==41
W=np.linalg.inv(np.linalg.cholesky(.5*cov(u).mean(0)+.5*np.eye(len(u))))
B=W@base(u,True);Y=W@std(u[ys].values)
Z=W@std(u[['voice_low','voice_long']+ar+bones].values)
X=np.c_[B,Z];df=len(u)-X.shape[1]
assert np.linalg.matrix_rank(X)==X.shape[1]
e=rss(X,Y);r=[]
for i,label in enumerate(['sonar','wing','bones']):
 rem=rss(np.c_[B,np.delete(Z,[2*i,2*i+1],axis=1)],Y)
 for axis,b,p in zip(ys,(rem-e)/rss(B,Y),f.sf((rem/e-1)*df/2,2,df)):r.append([label,axis,b,p,df])
j=pd.DataFrame(r,columns='block axis unique p df'.split());j['q']=bh(j.p);j.to_csv('joint41.csv',index=False)
