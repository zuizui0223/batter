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
from scipy.special import entr
P=profile/profile.sum(1)[:,None]
H=np.arange(2.5,80,5)
assert np.allclose(P@H,env.foliage_centroid_m)
M=pd.DataFrame(profile,index=env.index,columns=[f'pavd_{j}' for j in range(0,80,5)])
M['height']=P@H
M['layers']=np.exp(entr(P).sum(1))
M['peak']=H[P.argmax(1)]
M['total']=profile.sum(1)*5
M['spread']=np.sqrt(P@(H**2)-(P@H)**2)
def trough(p):
 return (np.minimum(np.maximum.accumulate(p,1),np.maximum.accumulate(p[:,::-1],1)[:,::-1])-p).max(1)/P.max(1)
M['trough']=trough(P)
M['gap']=trough(np.where(P>=.01*P.max(1)[:,None],P,0))
M['mid_deficit']=((P[:,:2].sum(1)+P[:,4:6].sum(1))/2-P[:,2:4].sum(1))
keys=['height','layers','mid_deficit','peak','spread','total']
def sample(df):
 return eligible(df[(df.method=='capture')&df.forest.isin(M.index)].copy())
b=sample(main)
M['used']=M.index.isin(b.forest)
M.to_csv(out/'profiles.csv')
m=M.loc[M.used,keys]
print(M.iloc[:,16:].round(5).to_string(),flush=True)
m.corr().to_csv(out/'correlation.csv')
E=(m-m.mean())/m.std()
def attach(h):
 h=h.join(E,on='forest',how='inner').sort_values(['panel','sp'])
 for key in keys:h['x'+key]=h.S*h[key]
 return h
b=attach(b)
b.to_csv(out/'capture.csv',index=False)
b.groupby('forest').agg(rows=('sp','size'),species=('sp','nunique'),panels=('panel','nunique')).to_csv(out/'support.csv')
def model(h,cols):
 X,y,D=design(h,K,cols)
 Q=block_diag(*[null_space(np.ones((1,len(g)))).T for _,g in h.groupby('panel',sort=False)])
 W=Q@(pd.get_dummies(h.forest,dtype=float).values*h.S.values[:,None])
 return fit(X,y,D+[W@W.T])
def score(h,pr):
 h=h.assign(pr=pr)
 pairs=[];mae=[]
 for _,g in h.groupby('panel'):
  u=g['rank'].values
  v=g.pr.values-g.pr.mean()
  i,j=np.triu_indices(len(g),1)
  s=np.sign((v[i]-v[j])*(u[i]-u[j]))
  pairs.append(.5+.5*s[u[i]!=u[j]].mean())
  mae.append(abs(v-u).mean())
 return np.mean(pairs),np.mean(mae)
rows=[];cv=[]
for variant,h,ctrl in [('primary',b,['F','A']),('adjust_total',b,['F','A','xtotal']),('min10',eligible(b[b.n>=10]),['F','A']),('noAR',attach(sample(d)),['F']),('share',b.assign(rank=b.u),['F','A'])]:
 for key in ['base']+keys:
  if variant=='adjust_total' and key=='total':continue
  cols=ctrl+['S']+([] if key=='base' else ['x'+key])
  coef,V=model(h,cols)
  df=h.forest.nunique()-1
  r=coef[-1];se=np.sqrt(V[-1,-1]);ci=student.ppf(.975,df)*se
  rows.append([variant,key,len(h),h.sp.nunique(),df+1,r,r-ci,r+ci,2*student.sf(abs(r/se),df)])
  if variant=='primary':
   for f in m.index:
    tr=h[h.forest!=f];te=h[h.forest==f]
    c,_=model(tr,cols)
    cv.append([key,f,c[-1],*score(te,te[cols].values@c)])
pd.DataFrame(rows,columns='variant key rows species forests beta lo hi p'.split()).to_csv(out/'models.csv',index=False)
pd.DataFrame(cv,columns='key forest beta concordance mae'.split()).to_csv(out/'cv.csv',index=False)
h=b[b.groupby('sp').forest.transform('nunique')>=2]
Q=null_space(pd.get_dummies(h[['sp','panel']],dtype=float).values.T).T
Z=pd.get_dummies(h.forest,dtype=float)
X=Q@(Z.values*h.S.values[:,None]); y=Q@h['rank'].values
idx=np.random.default_rng(1218).random((49999,len(Z.columns))).argsort(axis=1)
res=[];tests=[]
for key in keys:
 v=E.loc[Z.columns,key].values
 draws=v[idx]; x0=X@v; beta=x0@y/(x0@x0); obs=x0@y/np.linalg.norm(x0)
 sims=draws@(X.T@y)/np.sqrt(np.sum((draws@(X.T@X))*draws,axis=1))
 assert np.isfinite(sims).all()
 tests.append(abs(sims))
 res.append([key,len(h),h.sp.nunique(),len(Z.columns),beta,obs,(1+(abs(sims)>=abs(obs)-1e-10).sum())/50000])
mx=np.max(tests,0)
for r in res:r.append((1+(mx>=abs(r[-2])-1e-10).sum())/50000)
pd.DataFrame(res,columns='key rows species forests beta score p maxP'.split()).to_csv(out/'within.csv',index=False)
extra=[]
for tag,h,cols in [('matched_noAR',b,['F','S']),('expanded_noAR',attach(sample(d)),['F','S']),('peak12_only',b[b.forest.isin(m.index[m.peak==12.5])],['F','A','S']),('control_peak',b,['F','A','S','xpeak'])]:
 c,V=model(h,cols+['xmid_deficit'])
 se=np.sqrt(V[-1,-1]);df=h.forest.nunique()-1
 extra.append([tag,len(h),df+1,c[-1],se,2*student.sf(abs(c[-1]/se),df)])
pd.DataFrame(extra,columns='variant rows forests beta se p'.split()).to_csv(out/'mid_checks.csv',index=False)
post=[]
for label,h,cols in [('matched',b,['F','A','S']),('expanded',attach(sample(d)),['F','S'])]:
 h=h[h.forest.isin(m.index[m.peak==12.5])]
 for f in ['none']+sorted(h.forest.unique()):
  train=h[h.forest!=f]
  c,V=model(train,cols+['xmid_deficit'])
  post.append([label,f,len(train),c[-1],np.sqrt(V[-1,-1])])
pd.DataFrame(post,columns='sample excluded rows beta se'.split()).to_csv(out/'posthoc.csv',index=False)
