from prep import *
from scipy.linalg import null_space
from scipy.stats import t
from itertools import combinations
import os
R=[];P=[];stats=[]
def panel(profile='main',omit='',mode='',cut=0):
 v=c[c.bat.isin(keys)&(c.forest!=omit)&(c.n>=cut)].dropna(subset=['mass','ratio','short','guild']).merge(e[e.label==profile],on='forest')
 if mode=='bones':v=v.dropna(subset=['alloc'])
 if mode=='frequency':v=v.dropna(subset=['voice_low'])
 if mode=='insects':v=v[v.guild.isin(['aerial','animal_glean'])&(v.diet_invertebrate_pct>=50)]
 if mode in ['fruit','aerial','animal_glean']:v=v[v.guild==mode]
 if mode in ['capture','acoustic']:v=v[v.method==mode]
 if mode=='nonEU':v=v[~v.forest.isin(['Thayatal','Aargau','Bavarian'])]
 if mode=='three':v=v[v.groupby('id').forest.transform('size')>=3]
 if mode=='strict':
  while True:
   n=len(v);v=repeated(v);v=v[v.groupby(['site','guild']).bat.transform('size')>=2]
   if len(v)==n:break
 return repeated(v).sort_values(['id','forest']).reset_index(drop=True)
def permutations(v,perm):
 f=v.drop_duplicates('forest').set_index('forest')
 sh=v.groupby('forest').method.apply(lambda x:tuple(sorted(set(x)))).reindex(f.index)
 if os.getenv('REGION'):sh=sh.astype(str)+np.where(f.index.isin(['Thayatal','Aargau','Bavarian']),'eu','other')
 ix=np.tile(np.arange(len(f)),(perm+1,1));rng=np.random.default_rng(547)
 for g in sh.groupby(sh).indices.values():ix[1:,g]=rng.permuted(ix[1:,g],axis=1)
 return f,ix
def traits(v):
 u=v.drop_duplicates('bat').set_index('bat')
 z=u[['short','ratio','mass','voice_low','alloc']]
 z=(z-z.mean())/z.std(ddof=0)
 z['combo']=z.short*z.ratio
 return z
def species(v,label,metric='op',mode='',perm=0,tree=-1,omit=''):
 f,ix=permutations(v,perm)
 U=traits(v);s=U.loc[v.bat]
 M=['combo','short','ratio','mass']
 if mode=='bones':
  s['bone_combo']=s.short*s.alloc;M+=['alloc','bone_combo']
 if mode=='frequency':M+=['voice_low']
 F=pd.get_dummies(v.site+'|'+v.guild if mode=='strict' else v.site,dtype=float)
 Z=pd.get_dummies(v.id,dtype=float)
 H=null_space(np.c_[F,Z].T).T
 if H.shape[0]<len(M)+2:return
 Y=H@v.upper_share.values
 D=s[M].values
 if mode!='strict':
  G=pd.get_dummies(v.guild,dtype=float)
  D=np.c_[D,G]
 if mode=='gear':
  D=np.c_[D,s[['short','ratio','mass']].values*v.method.eq('acoustic').values[:,None]]
 keys2=keys.get_indexer(v.bat);B=np.eye(len(keys))[keys2]
 C0=C.mean(0) if tree<0 else C[tree]
 K=.5*np.eye(len(keys))+.5*C0
 mu=f[metric].mean();sd=f[metric].std(ddof=0)
 x=((f[metric]-mu)/sd).values
 j=f.index.get_indexer(v.forest)
 if label=='main':
  v[['forest','method','guild','bat','n','upper_share','distance','ratio','mass','alloc','op','sparse','run','density','shots']].to_csv('panel.csv',index=False)
 def calc(o):
  A=H@(D*o[:,None])
  Q=H@(B*o[:,None])
  V=np.eye(len(Y))+Q@K@Q.T
  W=np.linalg.inv(np.linalg.cholesky(V))
  X=W@A; y=W@Y
  pin=np.linalg.pinv(X);b=pin@y
  df=len(y)-np.linalg.matrix_rank(X)
  if df<=0:return None
  err=np.linalg.norm(y-X@b)/np.sqrt(df)
  se=np.linalg.norm(pin,axis=1)*err
  ok=np.diag(pin@X)[:len(M)]>1-1e-7
  return np.where(ok,b[:len(M)]/se[:len(M)],np.nan),b,se,df,pin*err
 a=calc(x[j])
 if a is None:return
 ts,b,se,df,cov=a
 pp=np.full(len(M),np.nan)
 if perm:
  sims=np.array([calc(x[k][j])[0] for k in ix[1:]])
  pp=(1+(abs(sims)>=abs(ts)-1e-10).sum(0))/(1+np.isfinite(sims).sum(0))
 for k,m in enumerate(M):
  if not np.isfinite(ts[k]):continue
  delta=t.ppf(.975,df)*se[k]
  R.append([label,metric,omit,tree,len(f),len(U),len(v),df,m,b[k],b[k]-delta,b[k]+delta,2*t.sf(abs(ts[k]),df),pp[k],sd])
def makepairs(v,same=True):
 v=v.reset_index(drop=True)
 j=v.reset_index().merge(v.reset_index(),on=['forest','method'],suffixes=('1','2'))
 j=j[j.bat1<j.bat2]
 if same:j=j[j.guild1==j.guild2]
 cols=['bat1','bat2','method']
 j=j[j.groupby(cols).forest.transform('size')>=2].copy()
 j['gap']=j.upper_share1-j.upper_share2
 h=j[cols+['forest','gap','index1','index2']].merge(j[cols+['forest','gap','index1','index2']],on=cols,suffixes=('A','B'))
 h=h[h.forestA<h.forestB].reset_index(drop=True)
 return h
def pairs(v,label,metric='op',perm=0,same=True,omit=''):
 h=makepairs(v,same)
 if len(h)<5:return
 f,ix=permutations(v,perm)
 A=f.index.get_indexer(h.forestA);B=f.index.get_indexer(h.forestB)
 p=h.gapA.values;q=h.gapB.values
 flip=(p*q<0).astype(float);ok=~np.isclose(p*q,0,atol=1e-14)
 ident=h.bat1+'|'+h.bat2+'|'+h.method
 U=traits(v);a=U.loc[h.bat1];b=U.loc[h.bat2]
 ia=keys.get_indexer(h.bat1);ib=keys.get_indexer(h.bat2)
 phy=1-C.mean(0)[ia,ib]
 xx=np.c_[np.abs(a[['combo','short','ratio','mass']].values-b[['combo','short','ratio','mass']].values),phy]
 if label=='bones' or os.getenv('SEGMENTS'):xx=np.c_[xx,abs((a.short*a.alloc).values-(b.short*b.alloc).values),abs(a.alloc.values-b.alloc.values)]
 x=f[metric].values;sd=x.std()
 delta=x[B]-x[A]
 if label=='main':
  h['opA']=x[A];h['opB']=x[B];h['reversed']=np.where(ok,flip,np.nan);h['change_abs_gap']=np.sign(delta)*(abs(q)-abs(p))
  h.to_csv('pairs.csv',index=False)
 for endpoint in ['reverse','width','stable_width','magnitude']:
  keep=ok if endpoint=='reverse' else (p*q>0 if endpoint=='stable_width' else np.ones(len(p),bool))
  if keep.sum()<10:continue
  ids=ident[keep];w=1/ids.map(ids.value_counts()).values;w=w/w.sum()
  X=xx[keep];m=w@X;X=(X-m)/np.maximum(np.sqrt(w@(X-m)**2),1e-9)
  X=np.c_[np.ones(len(w)),X]
  if endpoint=='reverse': y=flip[keep]
  elif endpoint=='magnitude':y=abs(abs(q)-abs(p))[keep]
  else:y=(abs(q)-abs(p))[keep]
  def fit(d):
   d=d[keep]/sd
   if endpoint in ['reverse','magnitude']:
    T=np.c_[X,X*abs(d[:,None])]
   else:T=X*d[:,None]
   return (np.linalg.pinv(T.T@(w[:,None]*T))@(T.T@(w*y)))[-X.shape[1]:]
  cf=fit(delta)
  pp=np.full(len(cf),np.nan)
  if perm:
   sim=np.array([fit(x[k[B]]-x[k[A]]) for k in ix[1:]])
   pp=(1+(abs(sim)>=abs(cf)-1e-10).sum(0))/(1+perm)
  obs=y*np.sign(delta[keep]) if endpoint in ['width','stable_width'] else y
  for i,term in enumerate(['mean','combo','short','ratio','mass','phylo','bone_combo','alloc'][:len(cf)]):
   P.append([label,metric,omit,endpoint,term,len(set(h.forestA[keep])|set(h.forestB[keep])),len(set(h.bat1[keep])|set(h.bat2[keep])),ids.nunique(),len(w),w@obs,obs.mean(),cf[i],pp[i],sd])
def save():
 pd.DataFrame(R,columns='label metric omit tree forests species rows df term beta lo hi p shuffle sd'.split()).to_csv('response.csv',index=False)
 pd.DataFrame(P,columns='label metric omit endpoint term forests species pairs comparisons pair_mean raw_mean beta shuffle sd'.split()).to_csv('pair_tests.csv',index=False)
if __name__=='__main__':
 v=panel()
 species(v,'main',perm=1999);pairs(v,'main',perm=1999);save()
 for metric in ['sparse','run','density']:
  species(v,metric,metric,perm=499);pairs(v,metric,metric,perm=499)
 for mode in ['nonEU','bones','frequency','gear','strict','insects','fruit','aerial','animal_glean','capture','acoustic','three']:
  d=panel(mode=mode)
  species(d,mode,mode=mode,perm=499)
  if mode in ['nonEU','bones','insects','fruit','capture','acoustic']:pairs(d,mode,perm=499)
 save()
 for prof in ['ten','fifteen','hq','near','overlap','days','wide']:
  d=panel(prof);species(d,prof);pairs(d,prof)
 for cut in [6,10,20]:
  d=panel(cut=cut);species(d,'n'+str(cut));pairs(d,'n'+str(cut))
 pairs(v,'allguilds',perm=999,same=False)
 for j in v.forest.unique():
  d=panel(omit=j);species(d,'drop',omit=j);pairs(d,'drop',omit=j)
 for i in range(20):species(v,'trees',tree=i)
 save()
