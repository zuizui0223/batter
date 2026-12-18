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
from scipy.stats import rankdata
from itertools import permutations
sp=main.drop_duplicates('sp').set_index('sp').copy()
assert len(sp)==32
sp['WL']=t.functional_WL_N_m2.fillna(t['conenna_wing.loading'])
sp['functional']=t.functional_WL_N_m2.notna()
sp['mass']=t.mass
for k,c in [('W','WL'),('M','mass')]:
 v=np.log(sp[c])
 sp[k]=(v-v.mean())/v.std()
sp=sp[['digits_LD3','digits_LD4','digits_LD5','digits_FL','digits_n','F','S','R5','A','D45','WL','mass','functional','W','M']]
sp.to_csv(out/'species.csv')
e=pd.read_csv(here/'external.csv').join(sp,on='sp')
assert e.sp.nunique()==7 and e.R5.notna().all()
e.to_csv(out/'overlap.csv',index=False)
def rho(x,y):
 a=rankdata(x);b=rankdata(y)
 a-=a.mean();b-=b.mean()
 return a@b/(np.linalg.norm(a)*np.linalg.norm(b))
rows=[]
for lab,h in e.groupby('study'):
 for y in ['TSI','IFA']:
  sub=h.dropna(subset=[y])
  if len(sub)<3:continue
  for key in ['R5','S','D45','A','F']:
   v=sub[key].values
   r=rho(v,sub[y])
   null=[rho(v,s) for s in permutations(sub[y])]
   loo=[rho(sub.drop(i)[key],sub.drop(i)[y]) for i in sub.index]
   rows.append([lab,y,key,len(v),r,np.mean(abs(np.array(null))>=abs(r)-1e-8),min(loo),max(loo)])
rr=pd.DataFrame(rows,columns='study outcome term n rho p_exact loo_min loo_max'.split())
rr.to_csv(out/'external_tests.csv',index=False)
print(rr.round(3).to_string(index=False))
results=[]
def record(label,y,cs,beta,V,df,n,nsp):
 for k,b0,se in zip(cs,beta,np.sqrt(np.diag(V))):
  ci=student.ppf(.975,df)*se
  results.append([label,y,'+'.join(cs),n,nsp,k,b0,b0-ci,b0+ci,2*student.sf(abs(b0/se),df)])
for key in ['R5','S','D45']:
 for y,controls in [('A',['F']),('W',['M']),('W',['M','A'])]:
  cs=controls+[key]
  h=sp.dropna(subset=cs+[y])
  for label,b,lam in [('phy',h,1),('half',h,.5),('ols',h,0),('noMol',h[~h.index.str.startswith('molossus_')],1),('functional',h[h.functional],1)]:
   ix=names.get_indexer(b.index)
   X=np.column_stack([np.ones(len(b)),b[cs]])
   R=np.linalg.solve(lam*K[np.ix_(ix,ix)]+(1-lam)*np.eye(len(b)),X)
   B=np.linalg.inv(R.T@X)
   coef=B@R.T@b[y].values
   err=b[y].values-X@coef
   df=len(b)-len(coef)
   sig=err@np.linalg.solve(lam*K[np.ix_(ix,ix)]+(1-lam)*np.eye(len(b)),err)/df
   record(label,y,cs,coef[1:],B[1:,1:]*sig,df,len(b),len(b))
w=eligible(main.join(sp[['W','M']],on='sp').dropna(subset=['W','M']))
for key in ['R5','S','D45']:
 for cs in [['F','A',key],['F','A','W',key],['F','A','M','W',key]]:
  beta,V=fit(*design(w,K,cs))
  record('rank','rank',cs,beta,V,w.forest.nunique()-1,len(w),w.sp.nunique())
m=pd.DataFrame(results,columns='sample outcome model rows species term beta low high p'.split())
m.to_csv(out/'models.csv',index=False)
print(w.forest.nunique())
print(m.query('sample in ["phy","rank"] and term in ["R5","S","D45","W"]').round(3).to_string(index=False))
from scipy.optimize import minimize_scalar
audit=[]
for key in ['R5','S','D45']:
 for y,controls in [('A',['F']),('W',['M']),('W',['M','A'])]:
  cs=controls+[key]
  h=sp.dropna(subset=cs+[y])
  ix=names.get_indexer(h.index)
  X=np.column_stack([np.ones(len(h)),h[cs]])
  Y=h[y].values
  def prof(lam,report=False):
   R=lam*K[np.ix_(ix,ix)]+(1-lam)*np.eye(len(h))
   H=np.linalg.solve(R,X)
   B=np.linalg.inv(X.T@H)
   coef=B@H.T@Y
   err=Y-X@coef
   df=len(h)-len(coef)
   sig=err@np.linalg.solve(R,err)/df
   if report:
    se=np.sqrt(B[-1,-1]*sig)
    return [lam,coef[-1],se,2*student.sf(abs(coef[-1]/se),df)]
   return np.linalg.slogdet(R)[1]+np.linalg.slogdet(X.T@H)[1]+df*np.log(sig)
  best=min([0,1,minimize_scalar(prof,bounds=(0,1),method='bounded').x],key=prof)
  audit.append([y,'+'.join(cs),len(h),*prof(best,True)])
audit=pd.DataFrame(audit,columns='outcome model n lambda beta se p_approx'.split())
audit.to_csv(out/'lambda.csv',index=False)
