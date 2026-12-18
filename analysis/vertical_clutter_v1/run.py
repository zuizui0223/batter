import numpy as np,pandas as pd,sqlite3,base64,io,zipfile,hashlib,sys
from pathlib import Path
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(parents=True,exist_ok=True)
src=here.parents[1]/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob=base64.b64decode(src.read_bytes()) if src.exists() else (here/'frozen.zip').read_bytes()
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z=zipfile.ZipFile(io.BytesIO(blob))
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql('select * from trait_source_values',db)
x['k']=x.source+'_'+x.source_field
t=x.pivot(index='taxon_key',columns='k',values='numeric_value')
t['mass']=t.functional_analysis_mass_g.fillna(t['conenna_body.mass'])
a=pd.read_csv(z.open('pair_decisions_v09.csv')).query('count_total>=5 and effort_ratio>0').dropna(subset=['taxon_key','genus'])
a['u']=a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
a=a.rename(columns={'taxon_key':'sp','panel_id':'panel','landscape_id':'forest','count_total':'n'})
assert not a.duplicated(['panel','sp']).any()
a=a[['forest','panel','genus','method','sp','n','u','effort_ratio']]
t['AR']=t.functional_AR.fillna(t.jdf_AR).fillna(t['conenna_aspect.ratio'])
p=np.load(here/'ages.npz')
names=pd.Index(p['names'])
C=1-p['ages']/p['height'][:,None,None]
K=C.mean(0)
t['suspect']=t.index.isin(x[(x.source=='digits')&(x.source_flag=='suspect')].taxon_key)
cols=['digits_LD3','digits_LD4','digits_LD5','digits_FL','digits_n','AR','suspect']
d=a.join(t[cols],on='sp').dropna(subset=cols[:4]).copy()
from scipy.linalg import null_space,cho_factor,cho_solve,block_diag
from scipy.optimize import minimize
from scipy.stats import t as student
d=d[d.sp.isin(names)&~d.suspect.astype(bool)].sort_values(['panel','sp']).copy()
i,j,k,f=np.log(d[cols[:4]]).values.T
d['F']=f
d['L']=(i+j+k)/3-f
d['S']=i-k
d['B']=j-(i+k)/2
d['D34']=i-j
d['D45']=j-k
d['A']=np.log(d.AR)
for l,val in zip(['R3','R4','R5'],[i,j,k]):d[l]=val-f
assert np.allclose(d.S,d.D34+d.D45)
def eligible(b,n=2):
 g=b.groupby('panel')
 b=b[(g.u.transform('size')>=n)&(g.u.transform('nunique')>=2)].copy()
 g=b.groupby('panel')
 b['rank']=(g.u.rank()-1)/(g.u.transform('size')-1)-.5
 return b
def design(b,K,cols):
 Q=block_diag(*[null_space(np.ones((1,len(h)))).T for _,h in b.groupby('panel',sort=False)])
 Z=Q@np.eye(len(names))[names.get_indexer(b.sp)]
 return Q@b[cols].values,Q@b['rank'].values,[Z@Z.T,Z@K@Z.T]
def fit(X,y,D):
 N=null_space(X.T)
 u=N.T@y
 H=np.array([N.T@k@N for k in D])
 I=np.eye(len(u))
 def loss(r):
  V=I+np.einsum('i,ijk->jk',r,H)
  L=cho_factor(V)
  inv=cho_solve(L,I)
  w=inv@u
  s=w@u/len(u)
  return 2*np.log(np.diag(L[0])).sum()+len(u)*np.log(s),np.einsum('ij,kij->k',inv-np.outer(w,w)/s,H)
 opt=minimize(loss,[.1]*len(H),jac=True,bounds=[(0,None)]*len(H),method='L-BFGS-B')
 assert opt.success,opt.message
 V=np.eye(len(y))+sum(r*k for r,k in zip(opt.x,D))
 R=cho_solve(cho_factor(V),X)
 B=np.linalg.inv(X.T@R)
 beta=B@R.T@y
 e=y-X@beta
 s=e@np.linalg.solve(V,e)/len(u)
 return beta,B*s
main=eligible(d.dropna(subset=['A']))
stats=main.drop_duplicates('sp')[['F','L','S','B','D34','D45','A','R3','R4','R5']].agg(['mean','std'])
stats.to_csv(out/'scaling.csv')
for c in stats:d[c]=(d[c]-stats.loc['mean',c])/stats.loc['std',c]
main=eligible(d.dropna(subset=['A']))
main.to_csv(out/'main.csv',index=False)
import json
env=pd.read_sql("select * from forest_environment_sources where source='gedi'",db).set_index('landscape_id')
profile=np.array(env.pavd_profile.map(json.loads).tolist())
env['low']=profile[:,:2].mean(axis=1)
env['bottom']=profile[:,0]
env['mid']=profile[:,1]
env['upper']=profile[:,2:].sum(axis=1)*5
env['total']=env.pavd_integral
env['fraction']=env.low_0_10_fraction
assert np.allclose(env.low*10,env.total*env.fraction)
assert np.allclose(env.upper+10*env.low,env.total)
var=['low','bottom','mid','upper','total','fraction']
env=env[var+['min_count','support']]
env.to_csv(out/'gedi.csv')
def attach(b):
 return eligible(b[b.method=='capture'].join(env,on='forest',how='inner').sort_values(['panel','sp']))
b=attach(main)
e=env.loc[sorted(b.forest.unique())]
b.to_csv(out/'capture.csv',index=False)
print(b.groupby('forest').size(),b.sp.nunique(),b.panel.nunique(),e.low.min(),e.low.max())
print(e[var].corr().round(2))
base=['F','A','R3','R4','R5']
res=[]
def standard(h,k):
 return (h[k]-e[k].mean())/e[k].std()
def calc(h,k='low',label='main',outcome='lower',other=[],mat=K):
 h=h.copy()
 h['rank']=1-h.u if outcome=='lower' else -h['rank']
 h['interaction']=h.R5*standard(h,k)
 for c in other:
  h['x'+c]=h.R5*standard(h,c) if c in var else h[c]*standard(h,k)
 cs=[v for v in base if not(v=='A' and label=='noAR')]+['x'+c for c in other]+['interaction']
 X,y,D=design(h,mat,cs)
 Q=block_diag(*[null_space(np.ones((1,len(u)))).T for _,u in h.groupby('panel',sort=False)])
 W=Q@(pd.get_dummies(h.forest,dtype=float).values*h.R5.values[:,None])
 beta,V=fit(X,y,D+[W@W.T])
 j=cs.index('R5')
 for i,term in [(j,'R5'),(-1,'interaction')]:
  df=h.forest.nunique()-1
  se=V[i,i]**.5
  ci=student.ppf(.975,df)*se
  res.append([label,k,outcome,term,len(h),h.sp.nunique(),df+1,beta[i],beta[i]-ci,beta[i]+ci,2*student.sf(abs(beta[i]/se),df)])
for outcome in ['lower','rank']:
 for k in var:calc(b,k,outcome=outcome)
 for lab,h in [('n10',eligible(b[b.n>=10])),('multi',eligible(b[b.digits_n>=2])),('panel5',eligible(b,5)),('noAR',attach(d)),('allMethods',eligible(main.join(env,on='forest',how='inner').sort_values(['panel','sp']))),('noMadre',b[b.forest!='Madre_Selva']),('noRioDoce',b[b.forest!='RioDoce'])]:
  calc(h,label=lab,outcome=outcome)
 calc(b,label='upper_control',outcome=outcome,other=['upper'])
 calc(b,label='all_interactions',outcome=outcome,other=base[:-1])
 for f in e.index:calc(b[b.forest!=f],label='drop_'+f,outcome=outcome)
 for num,mat in zip(p['draws'],C):calc(b,label='tree_'+str(num),outcome=outcome,mat=mat)
r=pd.DataFrame(res,columns='sample exposure outcome term n species forests beta lo hi p'.split())
r.to_csv(out/'models.csv',index=False)
print(r[(r['sample']=='main')&((r.term=='interaction')|(r.exposure=='low'))].round(4).to_string(index=False))
rng=np.random.default_rng(9132)
within=[]
for lab,h in [('repeat',b),('balanced',b),('three',b),('no_pooled',b[~((b.forest=='Madre_Selva')&b.panel.str.contains('pooled'))]),('no_sparse',b[~b.forest.isin(['Madre_Selva','RioDoce'])])]:
 h=h[h.groupby('sp').forest.transform('nunique')>=(3 if lab=='three' else 2)]
 h=h[h.groupby('panel').sp.transform('size')>=2]
 h=h[h.groupby('sp').forest.transform('nunique')>=(3 if lab=='three' else 2)]
 w=np.ones(len(h)) if lab!='balanced' else 1/np.sqrt(h.groupby('forest').sp.transform('size').values)
 D=pd.get_dummies(h[['sp','panel']],dtype=float).values*w[:,None]
 Q=null_space(D.T).T*w
 Z=pd.get_dummies(h.forest,dtype=float)
 X=Q@(Z.values*h.R5.values[:,None])
 for k in ['low','total','fraction']:
  v=standard(e,k).loc[Z.columns].values
  draws=v[rng.random((49999,len(v))).argsort(axis=1)]
  x0=X@v
  for outcome,y0 in [('lower',1-h.u),('rank',-h['rank'])]:
   y=Q@y0.values
   beta=x0@y/(x0@x0)
   num=draws@(X.T@y)
   den=np.sqrt(np.sum((draws@(X.T@X))*draws,axis=1))
   obs=x0@y/np.linalg.norm(x0)
   pv=(1+sum(abs(num/den)>=abs(obs)-1e-10))/50000
   within.append([lab,k,outcome,len(h),h.sp.nunique(),h.forest.nunique(),beta,pv])
pd.DataFrame(within,columns='sample exposure outcome n species forests beta p_perm'.split()).to_csv(out/'within.csv',index=False)
e.assign(n=b.groupby('forest').size(),species=b.groupby('forest').sp.nunique(),panels=b.groupby('forest').panel.nunique()).to_csv(out/'support.csv')
cv=[]
for f,test in b.groupby('forest'):
 train=b[b.forest!=f].copy()
 for label,cs in [('base',base),('full',base+['int'])]:
  train['int']=train.R5*standard(train,'low')
  train['rank']=1-train.u
  X,y,D=design(train,K,cs)
  Q=block_diag(*[null_space(np.ones((1,len(u)))).T for _,u in train.groupby('panel',sort=False)])
  W=Q@(pd.get_dummies(train.forest,dtype=float).values*train.R5.values[:,None])
  beta,_=fit(X,y,D+[W@W.T])
  for panel,h in test.groupby('panel'):
   pred=h.assign(int=h.R5*standard(h,'low'))[cs].values@beta
   err=(1-h.u.values)-pred
   cv.append([f,panel,label,np.mean(abs(err-err.mean()))])
pd.DataFrame(cv,columns='forest panel model mae'.split()).to_csv(out/'cv.csv',index=False)
