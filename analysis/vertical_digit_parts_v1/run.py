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
print(len(main),main.sp.nunique(),main.forest.nunique(),main.panel.nunique(),main.genus.nunique())
print(main.drop_duplicates('sp')[stats.columns].corr().round(2))
models={'ARonly':'A','Sonly':'S','AR':'F A','ratio':'F S','both':'F A S','shape':'F L S B','all':'F L A S B','adjacent':'F L A D34 D45','relative':'F A R3 R4 R5','noS':'F L A B','34':'F D34','45':'F D45','size':'F','R3':'F R3','R4':'F R4','R5':'F R5'}
rows=[];cv=[]
def estimate(label,b,m,mat=K,test=None):
 cs=models[m].split()
 X,y,D=design(b,mat,cs)
 beta,V=fit(X,y,D)
 df=b.forest.nunique()-1
 for key,z0,se in zip(cs,beta,np.sqrt(np.diag(V))):
  ci=student.ppf(.975,df)*se
  rows.append([label,m,key,len(b),b.sp.nunique(),b.forest.nunique(),z0,se,z0-ci,z0+ci,2*student.sf(abs(z0/se),df)])
 if test is not None:
  for panel,h in test.groupby('panel'):
   pred=h[cs].values@beta
   r=h['rank'].values
   i,j=np.triu_indices(len(h),1)
   s=np.sign(pred[i]-pred[j])*np.sign(r[i]-r[j])
   cv.append([label,panel,m,np.mean(abs(r-pred+pred.mean())),np.mean((s[r[i]!=r[j]]+1)/2)])
for m in models:estimate('main',main,m)
for lab,b in [('capture',main[main.method=='capture']),('multi',main[main.digits_n>=2]),('n10',main[main.n>=10]),('panel5',main)]:
 b=eligible(b,5 if lab=='panel5' else 2)
 for m in ['both','all','adjacent','shape','relative']:estimate(lab,b,m)
estimate('noAR_required',eligible(d),'shape')
for f,h in main.groupby('forest'):
 for m in models:estimate('forest_'+f,main[main.forest!=f],m,test=h)
for g in main.genus.unique():
 for m in ['both','all','adjacent','relative']:estimate('genus_'+g,eligible(main[main.genus!=g]),m)
for num,mat in zip(p['draws'],C):
 for m in ['both','all','adjacent','relative']:estimate('tree_'+str(num),main,m,mat)
r=pd.DataFrame(rows,columns='sample model term n species forests beta se low high p'.split())
r.to_csv(out/'models.csv',index=False)
c=pd.DataFrame(cv,columns='forest panel model mae concordance'.split())
c.to_csv(out/'cv.csv',index=False)
b=c.groupby(['forest','model'])[['mae','concordance']].mean()
b.to_csv(out/'forests.csv')
print(r[(r['sample']=='main')&(r.term!='F')].round(4).to_string(index=False))
print(b.groupby(level=1).mean())
rng=np.random.default_rng(218)
comparisons=[]
for val in ['mae','concordance']:
 wide=b[val].unstack()
 for m1,m2 in [('ratio','AR'),('Sonly','ARonly'),('ratio','R5'),('ratio','45'),('both','AR'),('all','noS')]:
  diff=(wide[m1]-wide[m2]).values*(1 if val=='concordance' else -1)
  l,h=np.quantile(rng.choice(diff,size=(20000,len(diff))).mean(axis=1),[.025,.975])
  comparisons.append([val,m1,m2,diff.mean(),l,h,sum(diff>1e-8),sum(diff< -1e-8)])
pd.DataFrame(comparisons,columns='metric first second gain lo hi wins losses'.split()).to_csv(out/'comparison.csv',index=False)
