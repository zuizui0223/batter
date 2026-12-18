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
t['mixed']=t.jdf_PF.fillna(t.functional_PF).fillna(t['conenna_peak.f'])
t['flag']=t.index.isin(x[x.source_flag.astype(str)=='True'].taxon_key)
t['AR']=t.functional_AR.fillna(t.jdf_AR).fillna(t['conenna_aspect.ratio'])
from scipy.linalg import null_space,cho_factor,cho_solve,block_diag
from scipy.optimize import minimize
from scipy.stats import t as student
p=np.load(here/'ages.npz')
C=1-p['ages']/p['height'][:,None,None]
names=pd.Index(p['names'])
assert np.linalg.eigvalsh(C).min()>-1e-8
v=np.load(io.BytesIO(z.read('phylogeny_JDF29_verified.npz')))
ix=names.get_indexer(v['names'])
sel=ix>=0
print("common",sel.sum())
np.testing.assert_allclose(C[:,ix[sel]][:,:,ix[sel]],v['cov_draws'][:,sel][:,:,sel],atol=1e-9)
assert np.array_equal(p['draws'],v['draw_indices'])
d=a.join(t[['AR','mixed','mass','flag','functional_AR','functional_PF','functional_det_fruit']],on='sp').dropna(subset=['AR','mixed','mass']).sort_values(['panel','sp']).reset_index(drop=True)
assert set(d.sp)==set(names)
for k,col in [('A','AR'),('P','mixed'),('M','mass')]:
 s=np.log(d.drop_duplicates('sp')[col])
 d[k]=(np.log(d[col])-s.mean())/s.std(ddof=0)
d['AP']=d.A*d.P
d['fruit']=d.functional_det_fruit/100
d['AA']=d.A**2
d['PP']=d.P**2
for k in ['A','P','M','AP']:d[k+'ac']=d[k]*(d.method=='acoustic')
def eligible(b,n=2):
 g=b.groupby('panel')
 b=b[(g.u.transform('size')>=n)&(g.u.transform('nunique')>=2)].copy()
 g=b.groupby('panel')
 b['rank']=(g.u.rank()-1)/(g.u.transform('size')-1)-.5
 return b
d=eligible(d)
assert len(d)==226
d.to_csv(out/'data.csv',index=False)
def design(b,K,cols):
 Q=block_diag(*[null_space(np.ones((1,len(h)))).T for _,h in b.groupby('panel',sort=False)])
 Z=Q@np.eye(len(names))[names.get_indexer(b.sp)]
 W=Q@(pd.get_dummies(b.forest,dtype=float).values*b.AP.values[:,None])
 return Q@b[cols].values,Q@b['rank'].values,[Z@Z.T,Z@K@Z.T,W@W.T]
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
 return beta,np.sqrt(np.diag(B)*s),opt.x*s
K=C.mean(0)
base=['M','A','P']
rows=[]
def estimate(label,b,mat=K,extra=[],no_phy=False):
 cols=base+extra+['AP']
 X,y,D=design(b,mat,cols)
 if no_phy:D.pop(1)
 beta,se,vars=fit(X,y,D)
 if no_phy:vars=np.insert(vars,1,0.)
 df=b.forest.nunique()-1
 ci=student.ppf(.975,df)*se[-1]
 rows.append([label,len(b),b.sp.nunique(),b.panel.nunique(),df+1,*beta[:3],*se[:3],beta[-1],se[-1],beta[-1]-ci,beta[-1]+ci,2*student.sf(abs(beta[-1]/se[-1]),df),*vars])
estimate('all',d)
estimate('no_phy',d,no_phy=True)
estimate('panel5',eligible(d,5))
estimate('n10',eligible(d[d.n>=10]))
estimate('capture',eligible(d[d.method=='capture']))
estimate('acoustic',eligible(d[d.method=='acoustic']))
estimate('functional',eligible(d.dropna(subset=['functional_AR','functional_PF']).query('functional_PF==mixed')))
estimate('fruit',eligible(d.dropna(subset=['fruit'])),extra=['fruit'])
estimate('quadratic',d,extra=['AA','PP'])
estimate('method_slopes',d,extra=['Aac','Pac','Mac'])
estimate('unflagged',eligible(d[~d.flag.astype(bool)]))
for num,k in zip(p['draws'],C):estimate('tree_'+str(num),d,k)
for g in d.genus.unique():estimate('genus_'+g,eligible(d[d.genus!=g]))
cv=[]
for f,h in d.groupby('forest'):
 b=d[d.forest!=f]
 estimate('forest_'+f,b)
 X,y,D=design(b,K,base+['AP'])
 for label,j in [('add',3),('interaction',4)]:
  beta=fit(X[:,:j],y,D)[0]
  for panel,a0 in h.groupby('panel'):
   pred=a0[base+['AP']].values[:,:j]@beta
   r=a0['rank'].values
   i,l=np.triu_indices(len(r),1)
   diff=(pred[i]-pred[l])*np.sign(r[i]-r[l])
   cv.append([f,panel,label,len(r),np.mean(abs(r)),np.mean(abs(r-pred+pred.mean())),np.mean((np.sign(diff[r[i]!=r[l]])+1)/2)])
res=pd.DataFrame(rows,columns='sample n species panels forests M A P seM seA seP AP se low high p species_var phy_var slope_var'.split())
res.to_csv(out/'models.csv',index=False)
c=pd.DataFrame(cv,columns='forest panel model n null_mae mae concordance'.split())
c.to_csv(out/'cv.csv',index=False)
print(res.head(11).round(4).to_string(index=False))
print(c.groupby(['model','forest'])[['mae','concordance']].mean().groupby(level=0).mean())
f=c.groupby(['forest','model'])[['mae','null_mae','concordance']].mean().unstack()
f.columns=['_'.join(k) for k in f.columns]
f.to_csv(out/'forests.csv')
print(f.mean())
print((f.mae_add>f.mae_interaction).sum(),(f.concordance_add<f.concordance_interaction).sum())
