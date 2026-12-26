"""Forest expansion; all height profiles retain native sampled range. Not seven absolute layers."""
from pathlib import Path
import json,itertools,hashlib
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent
N=O.parent/'vertical_niche_v1'; G=O.parent/'gedi_niche_response_v1'
F=['finger','peak','band','mass']
C=pd.read_csv(O/'candidates.csv')
env0=pd.read_csv(G/'environment.csv').query("support=='primary'")
# New metrics: same 5-km and quality rules; upper PAVD means in native physical units.
rows=[]
for s in C.itertuples():
 f=O/(s.forest+'.csv.gz')
 if not f.exists():continue
 d=pd.read_csv(f,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 p=d[['pavd_z_'+str(i) for i in range(1,8)]]
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 ok=(d.l2b_quality_flag_rel3==1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&p.notna().all(axis=1)&p.ge(0).all(axis=1)&(p.sum(axis=1)>0)
 for lab,mask in [('primary',ok&(dist<=5)),('near',ok&(dist<=2)),('early',ok&(dist<=5)&(d.time<19723)),('highQ',ok&(dist<=5)&(d.sensitivity>=.95)),('tall',ok&(dist<=5)&(d.rh_99>=20))]:
  h=d[mask];v=p.loc[mask].to_numpy()
  rows.append(dict(forest=s.forest,support=lab,raw=len(d),shots=len(h),days=h.time.nunique(),upper25=v[:,5].mean() if len(h) else np.nan,upper30=v[:,6].mean() if len(h) else np.nan,pgap=h.pgap_theta.mean(),eligible=len(h)>=30 and h.time.nunique()>=2,raw_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),**{f'd{i*5}':v[:,i].mean() if len(h) else np.nan for i in range(7)}))
new=pd.DataFrame(rows);new.to_csv(O/'new_environment.csv',index=False)
env=pd.concat([env0[['forest','shots','upper25','upper30']],new.query("support=='primary' and eligible")[['forest','shots','upper25','upper30']]],ignore_index=True)
assert not env.forest.duplicated().any()
for c in ('upper25','upper30'):
 env[c+'_z']=(env[c]-env[c].mean())/env[c].std()
env.to_csv(O/'environment_combined.csv',index=False)
a=pd.read_csv(N/'profiles.csv')
a=a[(a.n>=10)&(a.order=='db_order')&~a.source.str.startswith('A2:bdffp_2020')].dropna(subset=F).copy()
# San Rafael original four equal-size concurrently exposed nets. Exposure equality by study design,
# not independently logged net-hours; retain separate flag. Pedras lower and upper sampled different years.
a['effort_basis']=np.where(a.effort,'db_effort','missing')
a.loc[a.source=='B:san_rafael_4','effort_basis']='simultaneous_equal_design'
for i,r in a[a.source=='A2:southern_three_layers:PedrasGrandes'].iterrows():
 p=np.asarray(json.loads(r.profile))/np.asarray([26910,26460,26460]);p/=p.sum()
 z=np.linspace(0,1,len(p));mu=z@p
 a.loc[i,['center','width','entropy']]=[mu,np.sqrt(((z-mu)**2)@p),-sum(p[p>0]*np.log(p[p>0]))]
 a.at[i,'profile']=json.dumps(p.tolist())
 a.at[i,'effort_basis']='published_nonconcurrent'
a=a[a.groupby('block').key.transform('size')>=4]
a=a.merge(env,on='forest',how='left',indicator=True)
a['matched']=a._merge.eq('both');a.drop(columns='_merge',inplace=True)
a.to_csv(O/'profile_gate.csv',index=False)
gate=a.groupby(['forest','method','effort_basis','matched'],as_index=False).agg(profiles=('key','size'),species=('key','nunique'),panels=('block','nunique'))
gate.to_csv(O/'coverage.csv',index=False)
# Pair overlap only within the native same sampling panel. No rebinning interpolated heights.
def pairs(a):
 out=[]
 for block,h in a.groupby('block'):
  for l,r in itertools.combinations(h.itertuples(),2):
   x,y=np.asarray(json.loads(l.profile)),np.asarray(json.loads(r.profile))
   assert x.shape==y.shape
   row=dict(forest=l.forest,block=block,key=l.key+'|'+r.key,overlap=np.minimum(x,y).sum(),spacing=abs(l.center-r.center),upper30_z=l.upper30_z)
   row.update({c:abs(getattr(l,c)-getattr(r,c)) for c in F})
   out.append(row)
 return pd.DataFrame(out)
def mat(h,terms,outcome):
 X=np.column_stack([h[c] if ':' not in c else h[c.split(':')[0]]*h[c.split(':')[1]] for c in terms])
 X=pd.DataFrame(X,index=h.index).groupby(h.block).transform(lambda v:v-v.mean()).to_numpy()
 y=(h[outcome]-h.groupby('block')[outcome].transform('mean')).to_numpy()
 w=1/np.sqrt(h.groupby('forest').key.transform('size').to_numpy())
 return X*w[:,None],y*w
def fit(h,terms,y):
 x,v=mat(h,terms,y)
 if np.linalg.matrix_rank(x)<len(terms):return None
 return np.linalg.lstsq(x,v,rcond=None)[0]
results=[];cv=[];samples=[]
for lab,h in [('db_effort',a[a.matched&a.effort]),('effort_design',a[a.matched&a.effort_basis.isin(['db_effort','simultaneous_equal_design'])]),('all_exploratory',a[a.matched]),('capture_only',a[a.matched&(a.method=='capture')])]:
 samples.append(dict(sample=lab,forests=h.forest.nunique(),species=h.key.nunique(),profiles=len(h),forest_names='|'.join(sorted(h.forest.unique()))))
 if h.forest.nunique()<4:continue
 for y,z in [('center',h),('width',h),('overlap',pairs(h)),('spacing',pairs(h))]:
  for name,terms in [('base',F),('peak',F+['peak:upper30_z']),('band',F+['band:upper30_z']),('joint',F+['peak:upper30_z','band:upper30_z'])]:
   b=fit(z,terms,y)
   if b is None:continue
   for k,v in zip(terms,b):results.append([lab,y,name,k,v,z.forest.nunique(),len(z)])
   for f in sorted(z.forest.unique()):
    tr=z[z.forest!=f];te=z[z.forest==f];b1=fit(tr,terms,y)
    if b1 is None:continue
    X,Y=mat(te,terms,y);cv.append([lab,y,name,f,float(np.sum((Y-X@b1)**2)),float(np.sum(Y**2))])
pd.DataFrame(samples).to_csv(O/'samples.csv',index=False)
pd.DataFrame(results,columns=['sample','outcome','model','term','beta','forests','rows']).to_csv(O/'effects.csv',index=False)
v=pd.DataFrame(cv,columns=['sample','outcome','model','forest','mse','zero']);v.to_csv(O/'holdout.csv',index=False)
if len(v):
 v=v[v.groupby(['sample','outcome','forest']).model.transform('nunique')==4]
 v.groupby(['sample','outcome','model']).agg(folds=('forest','nunique'),mse=('mse','mean'),zero=('zero','mean')).reset_index().to_csv(O/'summary.csv',index=False)
# Binary upper share extension: capture-only and same prior inclusion criteria; no full-distribution claim.
b=pd.read_csv(N/'binary_profiles.csv').query("n>=10 and method=='capture'").dropna(subset=F+['center'])
b=b[b.groupby('block').key.transform('size')>=4].groupby(['forest','method','key'],as_index=False).agg(**{c:(c,'mean') for c in F+['center','n']},genus=('genus','first'))
b=b.merge(env,on='forest');b['block']=b.forest+'|'+b.method;b=b[b.groupby('block').key.transform('size')>=4]
b.to_csv(O/'binary_matched.csv',index=False)
cv=[]
for f in sorted(b.forest.unique()):
 tr=b[b.forest!=f];te=b[b.forest==f]
 for lab,terms in [('base',F),('peak',F+['peak:upper30_z']),('band',F+['band:upper30_z']),('joint',F+['peak:upper30_z','band:upper30_z'])]:
  beta=fit(tr,terms,'center')
  if beta is None:continue
  X,Y=mat(te,terms,'center');cv.append([f,lab,float(np.sum((Y-X@beta)**2)),float(np.sum(Y**2))])
pd.DataFrame(cv,columns=['forest','model','mse','zero']).to_csv(O/'binary_holdout.csv',index=False)
rows=[]
for f in sorted(b.forest.unique()):
 te=b[b.forest==f];tr=b[b.forest!=f];tr=tr[~tr.genus.isin(te.genus)];tr=tr[tr.groupby('block').key.transform('size')>=2]
 if tr.forest.nunique()<3:continue
 for name,terms in [('base',F),('peak',F+['peak:upper30_z']),('band',F+['band:upper30_z']),('joint',F+['peak:upper30_z','band:upper30_z'])]:
  beta=fit(tr,terms,'center')
  if beta is None:continue
  X,Y=mat(te,terms,'center');rows.append([f,name,tr.forest.nunique(),float(np.sum((Y-X@beta)**2)),float(np.sum(Y**2))])
pd.DataFrame(rows,columns=['forest','model','train_forests','mse','zero']).to_csv(O/'binary_genus_holdout.csv',index=False)
terms=F+['peak:upper30_z','band:upper30_z']
pd.DataFrame({'term':terms,'beta':fit(b,terms,'center')}).to_csv(O/'binary_effects.csv',index=False)
rows=[];co=[]
for sample,h in [('all',b),('without_nonconcurrent',b[b.forest!='PedrasGrandes']),('without_nonconcurrent_unknown',b[~b.forest.isin(['PedrasGrandes','Pakitza'])])]:
 for f in sorted(h.forest.unique()):
  te=h[h.forest==f];tr=h[h.forest!=f]
  for mode in ['forest','forest_genus']:
   q=tr if mode=='forest' else tr[~tr.genus.isin(te.genus)]
   q=q[q.groupby('block').key.transform('size')>=2]
   if q.forest.nunique()<3:continue
   for name,terms in [('base',F),('peak',F+['peak:upper30_z']),('band',F+['band:upper30_z']),('joint',F+['peak:upper30_z','band:upper30_z'])]:
    beta=fit(q,terms,'center')
    if beta is None:continue
    X,Y=mat(te,terms,'center');rows.append([sample,mode,f,name,float(np.sum((Y-X@beta)**2)),float(np.sum(Y**2))])
 # Forest and species fixed effects among repeating taxa, distribution of leave-one-forest coefficient.
 r=h[h.groupby('key').forest.transform('nunique')>=2];r=r[r.groupby('block').key.transform('size')>=2]
 for omitted in ['none']+sorted(r.forest.unique()):
  q=r if omitted=='none' else r[r.forest!=omitted]
  q=q[q.groupby('key').forest.transform('nunique')>=2];q=q[q.groupby('block').key.transform('size')>=2]
  w=1/np.sqrt(q.groupby('forest').key.transform('size').to_numpy())
  C=np.c_[pd.get_dummies(q.block,dtype=float),pd.get_dummies(q.key,dtype=float)]*w[:,None]
  X=q[['finger','peak','band']].to_numpy()*q.upper30_z.to_numpy()[:,None]*w[:,None]
  Y=q.center.to_numpy()*w
  X-=C@np.linalg.lstsq(C,X,rcond=None)[0];Y-=C@np.linalg.lstsq(C,Y,rcond=None)[0]
  if np.linalg.matrix_rank(X)<3:continue
  co.append([sample,omitted,len(q),q.forest.nunique(),q.key.nunique(),*np.linalg.lstsq(X,Y,rcond=None)[0]])
v=pd.DataFrame(rows,columns=['sample','holdout','forest','model','mse','zero'])
v.to_csv(O/'binary_sensitivity_folds.csv',index=False)
v=v[v.groupby(['sample','holdout','forest']).model.transform('nunique')==4]
v.groupby(['sample','holdout','model']).agg(folds=('forest','nunique'),mse=('mse','mean'),zero=('zero','mean')).reset_index().to_csv(O/'binary_sensitivity.csv',index=False)
pd.DataFrame(co,columns=['sample','omitted','rows','forests','species','wing','peak','band']).to_csv(O/'binary_repeat_species.csv',index=False)
