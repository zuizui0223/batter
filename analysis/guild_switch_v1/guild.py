from data import *
from scipy.linalg import helmert,block_diag,orth
from scipy.stats import f
from itertools import combinations
assert (d.forest.nunique(),d.bat.nunique(),len(d))==(31,149,397)
assert not s.duplicated(['bat','site']).any()
assert s.bat.nunique()==59 and s.upper_share.between(0,1).all()
s.to_csv('eligible.csv',index=False)
def counts(x):return x.groupby(['site','g']).size().unstack(fill_value=0).reindex(columns=list('FAG'),fill_value=0)
def select(x,gs,paired=True):
 x=x[x.g.isin(list(gs))]
 ok=counts(x)[list(gs)].ge(2).all(axis=1)
 if paired:x=x[x.site.isin(ok[ok].index)]
 return x[x.groupby(['site','g']).bat.transform('size')>=2].sort_values(['g','site','bat'])
counts(s).reindex(sorted(u.site.unique()),fill_value=0).to_csv('coverage.csv')
stats=[];contr=[];fits=[];support=[]
def model(x,gs,name,paired=True,rho=.5,lam=.5,tree=-1,boot=0,mass='vary',dual=False):
 v=select(x,gs,paired)
 if v.empty or v.g.nunique()!=len(gs):
  support.append([name,gs,'none',0,0,0,0,'no comparison']);return
 K=keys.get_indexer(v.bat);assert min(K)>=0
 H=block_diag(*[helmert(len(i)) for _,i in v.groupby(['g','site'],sort=True)])
 y=H@v.upper_share.to_numpy();Z=H@np.eye(len(keys))[K]
 T=C.mean(0) if tree<0 else C[tree]
 V=(1-rho)*np.eye(len(y))+rho*Z@((1-lam)*np.eye(len(keys))+lam*T)@Z.T
 L=np.linalg.cholesky(V);W=np.linalg.inv(L)
 t=['voice_low','ratio']+(['voice_long','allocation'] if dual else [])
 names=['mass']+t+(['FA'] if mass=='FA' else [])
 raw=v[names].to_numpy();sd=v.drop_duplicates('bat')[names].std(ddof=0).values
 if np.any(sd==0):return
 raw=(raw-raw.mean(0))/sd
 X=[];ind={};M=[];rows={};rk={}
 for g in gs:
  z=v.g.eq(g).to_numpy();j=np.abs(H[:,z]).sum(1)>0
  rows[g]=j;sp=v[z].bat.nunique()
  mat=H@(z[:,None]*raw);rk[g]=np.linalg.matrix_rank(Z[j])
  support.append([name,gs,g,v[z].forest.nunique(),sp,z.sum(),rk[g],','.join(sorted(v[z].site.unique()))])
  for h,key in enumerate(names):
   if key in ('mass','FA'):
    if mass=='common':continue
    M.append(len(X))
   ind[g,key]=len(X);X.append(mat[:,h])
 if mass=='common':M.append(len(X));X.append(H@raw[:,0])
 if mass=='source':
  for col in pd.get_dummies(v.source,drop_first=True,dtype=float).values.T:
   M.append(len(X));X.append(H@col)
 X=np.stack(X,axis=1);B=W@X;Y=W@y
 if np.linalg.matrix_rank(B)<B.shape[1] or len(y)<=len(X.T):return
 df=len(y)-B.shape[1];P=np.linalg.pinv(B);beta=P@Y;err=Y-B@beta;var=err@err/df
 D=np.eye(len(beta));R=np.array([D[ind[g,h]]-D[ind[gs[0],h]] for g in gs[1:] for h in t])
 F=(R@beta)@np.linalg.solve(R@P@P.T@R.T,R@beta)/len(R)/var
 fits.append([name,gs,len(v),v.forest.nunique(),v.bat.nunique(),df,F,f.sf(F,len(R),df),np.linalg.cond(B)])
 rng=np.random.default_rng(309)
 sims=y[:,None] if not boot else np.c_[y,(X@beta)[:,None]+L@rng.normal(size=(len(y),boot))*np.sqrt(var)]
 delta={}
 for g in gs:
  j=rows[g];w=np.linalg.inv(np.linalg.cholesky(V[np.ix_(j,j)]))
  A=w@X[j];q=w@sims[j]
  def loss(idx):
   U=orth(A[:,idx]);return ((q-U@(U.T@q))**2).sum(0)
  ids=[ind[g,h] for h in t];base=loss(M);full=loss(M+ids)
  with np.errstate(invalid='ignore',divide='ignore'):
   voice=(loss(M+ids[1::2])-full)/base;wing=(loss(M+ids[::2])-full)/base
  delta[g]=voice-wing
  stats.append([name,gs,g,beta[ids[0]],beta[ids[1]],voice[0],wing[0],delta[g][0],rk[g]-np.linalg.matrix_rank(A),np.sum(v.loc[v.g==g,'upper_share']==0)])
 for g,k in combinations(gs,2):
  z=delta[k]-delta[g]
  ci=np.quantile(z[1:],[.025,.975]) if boot else [np.nan,np.nan]
  contr.append([name,gs,k+'-'+g,z[0],*ci])
for gs in ['FAG','FA','AG','FG']:
 model(s,gs,'paired',boot=5000)
 for i in select(s,gs).forest.unique():model(s[s.forest!=i],gs,'omitForest_'+i)
 for i in select(s,gs).bat.unique():model(s[s.bat!=i],gs,'omitSpecies_'+i)
 for i in range(20):model(s,gs,'tree_'+str(i),tree=i)
 for r,l in [(.2,.5),(.8,.5),(.5,0),(.5,.95)]:model(s,gs,'cov_'+str(r)+'_'+str(l),rho=r,lam=l)
 for m in ['common','FA','source']:model(s,gs,m,mass=m)
 model(s[s.PH.notna()],gs,'segments')
 model(s[s.PH.notna()],gs,'two_by_two',dual=True)
 model(s[(s.g=='F')|(s.diet_invertebrate_pct>=90)],gs,'insect90')
 model(s[s.n>=10],gs,'n10')
 model(s[s.method=='capture'],gs,'capture')
 model(s[s.method=='acoustic'],gs,'acoustic')
model(s,'FAG','expanded',False,boot=5000)
model(s[s.PH.notna()],'FA','expanded_segments',False,dual=True,boot=5000)
for data,cols,path in [(support,'panel groups guild forests species records independent_species_contrasts sites','support'),(fits,'panel groups records forests species df F p condition','interactions'),(stats,'panel groups guild low_slope ratio_slope voice wing gap spare_species_contrasts zeros','effects'),(contr,'panel groups difference delta lo hi','switch')]:
 table=pd.DataFrame(data,columns=cols.split());table.to_csv(path+'.csv',index=False)
 print(table[table.panel.isin(['paired','expanded','expanded_segments','acoustic','insect90','segments','two_by_two'])].round(4).to_string(index=False))
