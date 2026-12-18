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
# Two rigid links at fixed proximal orientation. No measured joint angles assumed.
ratio=(sp.digits_LD5/sp.digits_FL).values
def geometry(L,q,theta):
 a,b=L*q,L*(1-q)
 phi=np.deg2rad(theta)
 chord=np.sqrt(a*a+b*b+2*a*b*np.cos(phi))
 h=a*b*np.sin(phi)/chord
 return h/chord,h,b*np.sin(phi)
rows=[]
for q in [.4,.5,.6]:
 for deg in [10,20,30,40,50]:
  c,h,z=geometry(ratio,q,deg)
  assert np.ptp(c)<1e-12
  rows.append([q,deg,c.mean(),min(h),max(h),min(z),max(z)])
pd.DataFrame(rows,columns='proximal_share flexion_deg camber min_depth_FA max_depth_FA min_tip_FA max_tip_FA'.split()).to_csv(out/'geometry.csv',index=False)
rng=np.random.default_rng(521)
sens=[]
i0,j0=np.triu_indices(len(sp),1)
for spread in [0,2,5,10,15]:
 for dq in [0,.1]:
  ang=rng.uniform(30-spread,30+spread,(3000,len(sp)))
  q=rng.uniform(.5-dq,.5+dq,ang.shape)
  for name,v in zip(['camber','depth','tip'],geometry(ratio,q,ang)):
   if name=='camber' and not spread and not dq:continue
   win=((v[:,i0]-v[:,j0])*(ratio[i0]-ratio[j0])>0).mean(axis=1)
   sens.append([name,spread,dq,win.mean(),*np.quantile(win,[.025,.975])])
pd.DataFrame(sens,columns='quantity angle_half_width share_half_width concordance lo hi'.split()).to_csv(out/'scenarios.csv',index=False)
m=main.join(sp[['W','M']],on='sp')
rows=[];cv=[]
for lab,h in [('main',m),('matched',eligible(m.dropna(subset=['W','M']))),('with_WL',eligible(m.dropna(subset=['W','M']))),('capture',eligible(m[m.method=='capture'])),('multi',eligible(m[m.digits_n>=2]))]:
 base=['F','A','R3','R4']+(['M','W'] if lab=='with_WL' else [])
 for omit in ['none','R3','R4','R5']:
  cs=[k for k in base+['R5'] if k!=omit]
  X,y,D=design(h,K,cs)
  beta,V=fit(X,y,D)
  for k,b0,se in zip(cs,beta,np.sqrt(np.diag(V))):
   df=h.forest.nunique()-1
   ci=student.ppf(.975,df)*se
   rows.append([lab,omit,k,len(h),h.sp.nunique(),h.forest.nunique(),b0,b0-ci,b0+ci,2*student.sf(abs(b0/se),df)])
  if lab not in ['main','with_WL','matched']:continue
  for f,u in h.groupby('forest'):
   co,_=fit(*design(h[h.forest!=f],K,cs))
   for panel,v in u.groupby('panel'):
    pred=v[cs].values@co
    r=v['rank'].values
    i,j=np.triu_indices(len(v),1)
    sc=np.sign(pred[i]-pred[j])*np.sign(r[i]-r[j])
    cv.append([lab,omit,f,panel,abs(pred-pred.mean()-r).mean(),(1+sc[r[i]!=r[j]].mean())/2])
res=pd.DataFrame(rows,columns='sample omitted term n species forests beta lo hi p'.split())
res.to_csv(out/'models.csv',index=False)
c=pd.DataFrame(cv,columns='sample omitted forest panel mae concordance'.split())
c.to_csv(out/'cv.csv',index=False)
tab=[]
for lab,h in c.groupby('sample'):
 for metric in ['mae','concordance']:
  v=h.groupby(['forest','omitted'])[metric].mean().unstack()
  for k in ['R3','R4','R5']:
   gain=(v.none-v[k])*(1 if metric=='concordance' else -1)
   tab.append([lab,metric,k,v[k].mean(),v.none.mean(),gain.mean(),*np.quantile(rng.choice(gain,(20000,len(gain))).mean(axis=1),[.025,.975]),sum(gain>1e-8),sum(gain< -1e-8)])
pd.DataFrame(tab,columns='sample metric added without full gain lo hi wins losses'.split()).to_csv(out/'gain.csv',index=False)
