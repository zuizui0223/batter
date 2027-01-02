import sys
sys.path.insert(0,'../joint')
from traits import *
from scipy.stats import t
C=pd.read_csv('../inputs/climate.csv').pivot(index='forest',columns='bat_key',values='climate_score').reindex(columns=ids).fillna(0)
pan=[];w=[];obs=[];aud=[]
for (f,m),h in raw.groupby(['cluster','method']):
 if f not in C.index:continue
 assert not h.bat.duplicated().any()
 a=C.loc[f].values*ids.isin(raw.loc[raw.method==m,'bat'])*np.isfinite(diet.diagonal())
 x=ids.isin(h.bat)&(a>0)
 pan.append((f,m));w.append(a);obs.append(x)
 aud.append([f,m,len(h),int((a>0).sum()),int(x.sum())])
w=np.array(w);obs=np.array(obs)
S=np.exp(-sound**2/2);joint=S*diet;high=(S>=.8)&(diet>=.8)
same=(g[:,None]==g[None,:])&(g[:,None]!='unclassified')
B=1999
def cells():
 for i,(f,m) in enumerate(pan):
  for guild in sorted(set(g[obs[i]])):
   yield i,m,guild,np.where((w[i]>0)&(g==guild))[0],int((obs[i]&(g==guild)).sum())
def draw(fixed,seed,weighted=True):
 rng=np.random.default_rng(seed);X=np.broadcast_to(obs,(B,*obs.shape)).copy()
 if not fixed:
  for i,m,s,k,n in cells():
   z=rng.gumbel(size=(B,len(k)))+np.log(w[i,k])
   ix=np.argpartition(-z,n-1,axis=1)[:,:n]
   X[:,i,k]=False;X[np.arange(B)[:,None],i,k[ix]]=True
 else:
  moves=[]
  for (i,m,s,k,n),(j,r,l,h,bn) in combinations(cells(),2):
   if m!=r or l!=s or n==len(k) or bn==len(h):continue
   a=np.intersect1d(k,h);a=a[obs[[v==m for _,v in pan]].sum(0)[a]>0]
   if len(a)>=2:moves.append((i,j,a))
  # symmetric proposal: pick one transferable species per row among discordant eligible columns
  for sweep in range(32):
   for ix in rng.permutation(len(moves)):
    i,j,a=moves[ix]
    p=X[:,i,a];q=X[:,j,a]
    h=p&~q;l=q&~p
    ok=np.where(h.any(1)&l.any(1))[0]
    if not len(ok):continue
    def pick(x):
     y=x[ok];return a[(y.cumsum(1)>rng.random((len(ok),1))*y.sum(1)[:,None]).argmax(1)]
    u=pick(h);v=pick(l)
    ratio=w[i,v]*w[j,u]/(w[i,u]*w[j,v]) if weighted else 1
    take=rng.random(len(ok))<.5*np.minimum(1,ratio)
    k,u,v=ok[take],u[take],v[take]
    X[k,i,u]=False;X[k,i,v]=True;X[k,j,u]=True;X[k,j,v]=False
   if sweep==15:yield 'half',X.copy()
  for m in ['capture','acoustic']:
   a=[v==m for _,v in pan];assert (X[:,a].sum(1)==obs[a].sum(0)).all()
 assert not (X&(w==0)).any()
 for i,m,s,k,n in cells():assert (X[:,i,k].sum(1)==n).all()
 yield 'final',X
rows=[]
for i,(f,m) in enumerate(pan):
 for a,b0 in combinations(np.where(w[i]>0)[0],2):
  if not same[a,b0]:continue
  rows.append([i,f,m,g[a],a,b0,ids[a],ids[b0],high[a,b0],joint[a,b0],diet[a,b0],S[a,b0],wing[a,b0],K[a,b0],mass[a,b0],obs[i,a] and obs[i,b0]])
d=pd.DataFrame(rows,columns='i forest method guild ia ib a b high joint diet sound wing kin size recorded'.split())
d['very']=(d.diet>=.9)&(d.sound>=.9)
d['near_clone']=(d.diet>=.95)&(d.sound>=.95)
d['similar_wing']=d.wing*(d.high.astype(float))
d['n']=d.groupby('i').recorded.transform('sum')
d['ng']=d.groupby(['i','guild']).recorded.transform('sum')
# Residualize pair similarity on phylogeny, body size difference and wing difference in candidate pairs
Z=np.c_[pd.get_dummies(d.guild,dtype=float),d[['kin','size','wing']]]
d['adjusted']=d.joint-Z@np.linalg.lstsq(Z,d.joint,rcond=None)[0]
Z=np.c_[pd.get_dummies(d.guild,dtype=float),d[['kin','size','diet','sound']]]
d['wing_residual']=(d.wing-Z@np.linalg.lstsq(Z,d.wing,rcond=None)[0])*d.high
out=[];by=[];uniq=[]
def stats(label,X):
 R=X[:,d.i,d.ia]&X[:,d.i,d.ib]
 if label.endswith('_final'):
  V=np.vstack([d.recorded.values,R])
  for metric in ['high','very','near_clone']:
   for tag,sel in [('similar',d[metric]),('other',~d[metric])]:
    k=np.where(sel)[0]
    codes=pd.factorize((d.a+'|'+d.b).iloc[k])[0]
    order=np.argsort(codes);start=np.r_[0,np.where(np.diff(codes[order]))[0]+1]
    ct=np.logical_or.reduceat(V[:,k[order]],start,axis=1).sum(1)
    uniq.append([label,metric,tag,len(k),len(start),ct[0],ct[1:].mean(),*np.quantile(ct[1:],[.025,.975]),(1+(ct[1:]<=ct[0]).sum())/(B+1),(1+(ct[1:]>=ct[0]).sum())/(B+1)])
 if label=='fixed_final':d['expected']=R.mean(0)
 for name,k in [('all',d.n>0),('capture',(d.method=='capture')&(d.n>0)),('acoustic',(d.method=='acoustic')&(d.n>0)),('fruit',(d.guild=='fruit')&(d.ng>0))]:
  v=d[k];h=R[:,k]
  mets=['high','joint','adjusted','diet','sound','very','near_clone','similar_wing','wing_residual']
  z=v[mets].to_numpy(float)
  wt=1/(v.ng if name=='fruit' else v.n)/v.groupby('forest').i.transform('nunique')/v.forest.nunique()
  y=np.vstack([v.recorded.values,h])@(z*wt.values[:,None])
  y[:,-2:]/=y[:,0:1]
  if name=='all':
   for tag,weights in [('pair_weighted',np.ones(len(v))/v.recorded.sum())]+[('omit_'+f,(wt*(v.forest!=f)*v.forest.nunique()/(v.forest.nunique()-1)).values) for f in sorted(v.forest.unique())]:
    yy=np.vstack([v.recorded.values,h])@(z*weights[:,None])
    yy[:,-2:]/=yy[:,0:1]
    for j in [0,5,6,7,8]:
     by.append([label,tag,mets[j],yy[0,j],yy[1:,j].mean(),yy[0,j]-yy[1:,j].mean()])
  for j,key in enumerate(mets):
   null=y[1:,j];a=y[0,j]
   out.append([label,name,key,v.forest.nunique(),v.i.nunique(),v.recorded.sum(),a,null.mean(),*np.quantile(null,[.025,.975]),(1+sum(null<=a+1e-10))/(1+B),(1+sum(null>=a-1e-10))/(1+B)])
for lab,fixed,weighted in [('fixed',True,True),('climate',False,True),('uniform',True,False)]:
 for step,X in draw(fixed,20270102,weighted):stats(lab+'_'+step,X)
pd.DataFrame(by,columns='null test metric observed expected diff'.split()).to_csv('sensitivity.csv',index=False)
pd.DataFrame(uniq,columns='null metric subset opportunities pairs observed expected lo hi p_lower p_upper'.split()).to_csv('unique.csv',index=False)
d.to_csv('opportunities.csv',index=False)
pd.DataFrame(aud,columns='forest method records candidates shared'.split()).to_csv('coverage.csv',index=False)
o=pd.DataFrame(out,columns='null subset metric forests panels records observed expected q025 q975 p_lower p_upper'.split())
o.to_csv('exclusion.csv',index=False)
print(o.query("subset=='all' or (null=='fixed_final' and metric=='high')").round(4).to_string(index=False))
print(len(d),len(d.drop_duplicates(['a','b'])),d.recorded.sum(),d[d.recorded].drop_duplicates(['a','b']).shape, d.groupby('i').expected.apply(lambda y:((y>0)&(y<1)).sum()))
