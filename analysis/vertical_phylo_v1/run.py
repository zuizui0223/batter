import numpy as np,pandas as pd,sqlite3,base64,io,zipfile,hashlib,sys
from pathlib import Path
from scipy.linalg import null_space,cho_solve,cho_factor
from scipy.optimize import minimize,minimize_scalar
from scipy.stats import t
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(parents=True,exist_ok=True)
src=here.parents[1]/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob=base64.b64decode(src.read_bytes()) if src.exists() else (here/'frozen.zip').read_bytes()
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z=zipfile.ZipFile(io.BytesIO(blob))
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql("select taxon_key,source_field,numeric_value,source_flag from trait_source_values where source='digits'",db)
a=pd.read_csv(z.open('pair_decisions_v09.csv')).query('count_total>=5 and effort_ratio>0').dropna(subset=['taxon_key'])
a=a.merge(x.pivot(index='taxon_key',columns='source_field',values='numeric_value')[['LD3','LD5','FL']].rename(columns=lambda k:'d'+k),on='taxon_key')
a=a.rename(columns={'landscape_id':'forest','panel_id':'panel','taxon_key':'sp'})
a['u']=a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
a['S']=np.log(a.dLD3/a.dLD5)
a['clean']=~a.sp.isin(x[x.source_flag.eq('suspect')].taxon_key)
def eligible(a,minimum=5):
 g=a.groupby('panel')
 return a[(g.sp.transform('size')>=minimum)&(g.u.transform('nunique')>=3)&(g.S.transform('nunique')>=3)].copy()
a=eligible(a.dropna(subset=['S']))
assert (len(a),a.sp.nunique(),a.forest.nunique(),a.panel.nunique())==(199,47,14,19)
p=np.load(here/'ages42.npz');names=pd.Index(p['names'])
C=1-p['ages']/p['height'][:,None,None]
assert np.allclose(C,C.transpose(0,2,1)) and np.allclose(C.diagonal(axis1=1,axis2=2),1) and np.linalg.eigvalsh(C).min()>-1e-9
v=np.load(io.BytesIO(z.read('phylogeny_JDF29_verified.npz')))
i=names.get_indexer(v['names'])
print('JDF overlap',sum(i>=0))
sel=i>=0
np.testing.assert_allclose(C[:,i[sel]][:,:,i[sel]],v['cov_draws'][:,sel][:,:,sel],atol=1e-10)
assert np.array_equal(p['draws'],v['draw_indices'])
a['mapped']=a.sp.isin(names)
a[['sp','genus','mapped','S','clean']].drop_duplicates().sort_values('sp').to_csv(out/'coverage.csv',index=False)
b=eligible(a[a.mapped]);K=C.mean(0)
assert b.sp.nunique()==42 and b.panel.nunique()==19
def normalize(v):return (v-v.mean())/v.std(ddof=0)
def rank(v):return normalize(v.rank())
def stage(d):
 g=d.groupby('panel')
 r=(g.S.transform(rank)*g.u.transform(rank)).groupby(d.panel).mean()
 w=(g.size()-3)/1.06
 f=g.forest.first()
 y=(np.arctanh(r.clip(-.99,.99))*w).groupby(f).sum()/w.groupby(f).sum()
 v=1/w.groupby(f).sum()
 def obj(t):
  w=1/(v+t)
  return np.log(v+t).sum()+np.log(w.sum())+w@((y-np.average(y,weights=w))**2)
 tau=min([0,minimize_scalar(obj,bounds=(0,30),method='bounded',options={'xatol':1e-10}).x],key=obj)
 return np.tanh(np.average(y,weights=1/(v+tau)))
print('original / matched rho',stage(a),stage(b))
assert round(stage(a),3)==.458
# Project out panel means and optional nuisance variables before REML.
def design(d,kind='log',cov=K):
 d=d.reset_index(drop=True)
 sp=pd.Index(sorted(d.sp.unique()));idx=names.get_indexer(sp)
 Z=np.eye(len(sp))[sp.get_indexer(d.sp)]
 R=pd.get_dummies(d.panel,dtype=float).values
 if kind in ['genus','rankgenus']:R=np.c_[R,pd.get_dummies(d.genus,dtype=float).values]
 if kind=='adjusted':R=np.c_[R,np.log(d.dFL),d.plant_diet_fraction]
 if kind in ['full','rankfull']:R=np.c_[R,np.log(d.dFL),d.plant_diet_fraction,np.log(d.AR),np.log(d.PF)]
 Q=null_space(R.T).T
 x=d.groupby('panel').S.transform(rank).values if kind in ['rank','rankgenus','rankfull'] else Z@normalize(d.drop_duplicates('sp').set_index('sp').loc[sp,'S']).values
 if kind=='global':x=Z@normalize(d.drop_duplicates('sp').set_index('sp').loc[sp,'S'].rank()).values
 y=d.groupby('panel').u.transform(rank).values
 Z=Q@Z
 W=Q@(pd.get_dummies(d.forest,dtype=float).values*x[:,None])
 return Q@x,Q@y,Z@Z.T,Z@cov[np.ix_(idx,idx)]@Z.T if min(idx)>=0 else None,W@W.T
def fit(data,mode='mix',null=False):
 x,y,I,P,F=data
 kernels={'ind':[I],'BM':[P],'mix':[I,P],'slope':[I,P,F]}[mode]
 def step(par,ret=False):
  V=np.eye(len(x))+sum(t*m for t,m in zip(par,kernels))
  cf=cho_factor(V,lower=True)
  u,w=cho_solve(cf,np.c_[x,y]).T
  info=x@u
  beta=0 if null else (x@w)/info
  e=y-beta*x;df=len(x)-int(not null)
  s2=e@(w-beta*u)/df
  if ret:return beta,np.sqrt(s2/info),s2*V
  return df*np.log(s2)+2*np.log(cf[0].diagonal()).sum()+(0 if null else np.log(info))
 res=min([minimize(step,np.full(len(kernels),start),method='L-BFGS-B',bounds=[(0,1000)]*len(kernels),options={'ftol':1e-11}) for start in [.1,2]],key=lambda r:r.fun)
 assert np.isfinite(res.fun) and max(res.x)<999
 beta,se,V=step(res.x,True)
 return beta,se,V,res.x
rows=[]
def measure(label,d,mode='mix',kind='log',cov=K):
 beta,se,V,r=fit(design(d,kind,cov),mode)
 quant=t.ppf(.975,d.forest.nunique()-1)
 rows.append([label,mode,kind,len(d),d.sp.nunique(),d.panel.nunique(),d.forest.nunique(),beta,se,beta-quant*se,beta+quant*se,*list(r)+[np.nan]*(3-len(r))])
for label,d in [('all',a),('matched',b)]:measure(label,d,'ind')
for mode in ['BM','mix','slope']:measure('matched',b,mode)
measure('panel_ranks',b,kind='rank')
measure('within_genus',b,kind='genus')
measure('capture',b[b.method=='capture'])
measure('no_flags',eligible(b[b.clean]))
measure('ten',eligible(b[b.count_total>=10]))
for kind,cols in [('adjusted',['dFL','plant_diet_fraction']),('full',['dFL','plant_diet_fraction','AR','PF'])]:
 d=eligible(b.dropna(subset=cols));measure(kind+'_base',d);measure(kind,d,kind=kind)
for i,c in zip(p['draws'],C):measure('tree_'+str(i),b,cov=c)
for f in sorted(b.forest.unique()):measure('forest_'+f,b[b.forest!=f])
for g in sorted(b.genus.unique()):measure('genus_'+g,eligible(b[b.genus!=g]))
tab=pd.DataFrame(rows,columns='sample model predictor rows taxa panels forests beta se low high var1 var2 var3'.split())
tab.to_csv(out/'models.csv',index=False)
print(tab.head(14).round(4).to_string(index=False))
for k in ['tree_','forest_','genus_']:
 r=tab[tab['sample'].str.startswith(k)]
 print(k,len(r),r.beta.min(),r.beta.max(),sum(r.low>0))
# Diagnostics after identifying leverage in the archived flagged observations.
flag='artibeus_lituratus'
safe=eligible(b[b.clean])
extra=[]
for label,d in [('all42',b),('unflagged',safe),('omit_Al',eligible(b[b.sp!=flag])),('retain_Al',eligible(b[b.clean|(b.sp==flag)])),('capture_only',eligible(b[b.method=='capture'])),('ten_min',eligible(b[b.count_total>=10])),('unflagged_capture',eligible(safe[safe.method=='capture'])),('unflagged_ten',eligible(safe[safe.count_total>=10]))]:
 for typ in ['rank','log','global','genus','rankgenus']:
  measure(label,d,kind=typ)
for i,c in zip(p['draws'],C):
 measure('ranktree_'+str(i),b,kind='rank',cov=c)
 measure('cleantree_'+str(i),safe,cov=c)
for f in sorted(b.forest.unique()):
 measure('rankforest_'+f,b[b.forest!=f],kind='rank')
for g in sorted(b.genus.unique()):
 measure('rankgenus_'+g,eligible(b[b.genus!=g]),kind='rank')
 measure('cleangenus_'+g,eligible(safe[safe.genus!=g]))
extra=pd.DataFrame(rows[len(tab):],columns=tab.columns)
extra.to_csv(out/'sensitivity.csv',index=False)
print(extra.iloc[:20,:11].round(3).to_string(index=False))
for k in ['ranktree_','cleantree_','rankforest_','rankgenus_','cleangenus_']:
 r=extra[extra['sample'].str.startswith(k)]
 print(k,len(r),r.beta.min(),r.beta.max(),sum(r.low>0))
# Direct test of mean panel Spearman rho, averaged equally across forests.
# Each null replicate draws a single shared trait for each species on one tree.
from scipy.stats import rankdata
rng=np.random.default_rng(273811)
def nr(x):
 y=rankdata(x,axis=1);y-=y.mean(axis=1,keepdims=True)
 return y/np.linalg.norm(y,axis=1,keepdims=True)
def project(d,mat):
 calc={}
 for (f,panel),v in d.groupby(['forest','panel']):
  j=names.get_indexer(v.sp)
  r=nr(mat[:,j])@nr(v.u.values[None,:])[0]
  calc.setdefault(f,[]).append(r)
 return np.mean([np.mean(vals,axis=0) for vals in calc.values()],axis=0)
v=b.drop_duplicates('sp').set_index('sp').loc[names,'S'].values
ans=[]
for lam in [0,.5,1]:
 sim=np.vstack([rng.normal(size=(1000,len(names)))@np.linalg.cholesky(lam*c+(1-lam)*np.eye(len(c))).T for c in C])
 for lab,d in [('all42',b),('unflagged',safe),('omit_Al',eligible(b[b.sp!=flag])),('capture_only',b[b.method=='capture']),('ten_min',eligible(b[b.count_total>=10]))]:
  stat=project(d,np.vstack([v,sim]))
  ans.append([lab,lam,len(d),d.sp.nunique(),d.forest.nunique(),stage(d),stat[0],*np.percentile(stat[1:],[2.5,97.5]),(1+sum(abs(stat[1:])>=abs(stat[0])-1e-12))/len(stat)])
nt=pd.DataFrame(ans,columns='sample lambda rows taxa forests reml_rho raw_rho null_lo null_hi p_two'.split())
nt.to_csv(out/'null.csv',index=False);print(nt.tail(5).round(4).to_string(index=False))
start=len(rows)
measure('rank_unrelated',b,'ind','rank')
measure('rank_BM',b,'BM','rank')
measure('rank_slope',b,'slope','rank')
d=eligible(b.dropna(subset=['dFL','plant_diet_fraction','AR','PF']))
measure('same_complete',d,kind='rank')
measure('adjust_complete',d,kind='rankfull')
# Calculate actual co-observed within-genus ordering, not a genus indicator regression.
from itertools import combinations
pairs=[]
for (f,pan,gen),v in b.groupby(['forest','panel','genus']):
 for i,j in combinations(v.sort_values('sp').itertuples(),2):
  pairs.append([f,pan,gen,i.sp,j.sp,np.sign(i.S-j.S)*np.sign(i.u-j.u),i.clean and j.clean])
co=pd.DataFrame(pairs,columns='forest panel genus first second concordance clean'.split())
co.to_csv(out/'congeners.csv',index=False)
for q in (co,co[co.clean]):
 print('within genus',q.genus.nunique(),q.forest.nunique(),len(q),q.concordance.value_counts().to_dict(),q.groupby(['first','second']).concordance.mean().value_counts().to_dict())
ct=pd.DataFrame(rows[start:],columns=tab.columns)
ct.to_csv(out/'rank_controls.csv',index=False);print(ct.iloc[:,:11].round(4).to_string(index=False))
