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
t['wing']=(t.digits_LD3/t.digits_LD5).mask(t.index.isin(x[(x.source=='digits')&(x.source_flag=='suspect')].taxon_key))
t['pf']=1/t.jdf_PF
a=pd.read_csv(z.open('pair_decisions_v09.csv')).query('count_total>=5 and effort_ratio>0').dropna(subset=['taxon_key','genus'])
a['u']=a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
a=a.rename(columns={'taxon_key':'sp','panel_id':'panel','landscape_id':'forest','count_total':'n'})
assert not a.duplicated(['panel','sp']).any()
a=a[['forest','panel','genus','method','sp','n','u','effort_ratio']]
b=a.merge(a,on=['forest','panel','genus','method'],suffixes=('1','2')).query('sp1<sp2').copy()
assert np.allclose(b.effort_ratio1,b.effort_ratio2)
b['pair']=b.sp1+'|'+b.sp2
b['gap']=b.u2-b.u1
for k in ['mass','wing','pf']:
 b[k]=np.log(b.sp2.map(t[k])/b.sp1.map(t[k]))
b['pct']=100*np.expm1(abs(b.wing))
t['mixed']=t.jdf_PF.fillna(t.functional_PF).fillna(t['conenna_peak.f'])
t['flag']=t.index.isin(x[x.source_flag.astype(str)=='True'].taxon_key)
for k in ['mixed','functional_PF']:
 b[k]=np.log(b.sp1.map(t[k])/b.sp2.map(t[k]))
b['flag']=b.sp1.map(t.flag).astype("boolean").fillna(True)|b.sp2.map(t.flag).astype("boolean").fillna(True)
d=b.dropna(subset=['mixed','mass']).copy()
assert len(d)==129 and d.pair.nunique()==50
t['guild']=x[x.source_field=='guild'].set_index('taxon_key').value
t['fruit']=t.functional_det_fruit/100
t['inv']=t.functional_det_inv/100
t['AR']=t.functional_AR.fillna(t.jdf_AR).fillna(t['conenna_aspect.ratio'])
t['WL']=t.functional_WL_N_m2
keys=['guild','fruit','inv','AR','WL','wing']
t.loc[sorted(set(d.sp1)|set(d.sp2)),keys+['mixed','mass']].to_csv(out/'species.csv')
for k in keys:
 v,w=d.sp1.map(t[k]),d.sp2.map(t[k])
 if k=='guild':d[k]=v.where(v==w)
 else:
  d[k]=(v+w)/2
  d['diff_'+k]=w-v
d['hit']=np.sign(d.mixed*d.gap)
d.to_csv(out/'data.csv',index=False)
from scipy.special import expit
from scipy.optimize import minimize
import collections
def weights(h):
 keys=list(zip(h.genus,h.pair,h.forest))
 n=collections.Counter(keys)
 f=collections.Counter(p for g,p,l in n)
 g=collections.Counter(p.split('_')[0] for p in f)
 return np.array([1/(n[i,p,l]*f[p]*g[i]) for i,p,l in keys])
h=d[d.hit!=0].copy()
assert len(h)==124
h['y']=(h.hit>0).astype(float)
h['diet']=np.select([h.fruit>=.5,h.inv>=.5],['fruit','invert'],'other')
h['orient']=np.sign(h.mixed)
h['massL']=h.mass*h.orient
h['acoustic']=(h.method=='acoustic').astype(float)
h['dist']=abs(h.mixed)
groups=[]
for mode,s in [('all',h),('capture',h[h.method=='capture']),('acoustic',h[h.method=='acoustic']),('noArt',h[h.genus!='artibeus'])]:
 for k in ['diet','guild','genus']:
  for label,u in s.groupby(k):
   groups.append([mode,k,label,len(u),u.pair.nunique(),u.genus.nunique(),u.y.sum(),np.average(u.y,weights=weights(u)),','.join(sorted(u.genus.unique()))])
pd.DataFrame(groups,columns='mode trait label n pairs genera wins balanced taxa'.split()).to_csv(out/'groups.csv',index=False)
# Orientation towards lower frequency makes the moderator a PF-direction interaction.
def model(train,test,cols,pen):
 w=weights(train)
 X=train[cols].values
 mu=np.average(X,axis=0,weights=w)
 sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
 ok=sd>1e-9
 def design(data):
  return np.column_stack([np.ones(len(data)),((data[cols].values-mu)[:,ok]/sd[ok])])
 X=design(train)
 def obj(c):
  z=X@c
  return (w@(np.logaddexp(0,z)-train.y.values*z)+pen*(c[1:]@c[1:])/2,X.T@(w*(expit(z)-train.y.values))+pen*np.r_[0,c[1:]])
 r=minimize(obj,np.zeros(X.shape[1]),jac=True,method='BFGS')
 assert np.max(abs(r.jac))<1e-4
 return expit(design(test)@r.x),dict(zip(np.array(cols)[ok],r.x[1:]))
results=[];preds=[]
for k in ['fruit','inv','AR','WL','wing','guild']:
 u=h.dropna(subset=[k]).copy()
 cols=['massL','acoustic','dist']
 if k=='guild':
  extra=['EA','OA']
  for j in extra:u[j]=(u.guild==j).astype(float)
 else:
  u['diff']=u['diff_'+k]*u.orient
  cols+=['diff']
  extra=[k]
 for mode,pen in [('main',1),('weak',.1),('strong',10),('noArt',1),('capture',1),('joint',1),('noMol',1),('repeat',1)]:
  a=u.copy()
  if mode in ['noMol','repeat'] and k!='AR':continue
  if mode=='noMol':a=a[a.genus!='molossus']
  if mode=='repeat':a=a[a.groupby('genus').pair.transform('nunique')>=2]
  if mode=='noArt':a=a[a.genus!='artibeus']
  if mode=='capture':a=a[a.method=='capture']
  if a.genus.nunique()<4 or a[k].nunique()<2:continue
  _,co=model(a,a,cols+extra,pen)
  for (g,f),v in a.groupby(['genus',a.forest if mode=='joint' else a.genus]):
   tr=a[(a.genus!=g)&((mode!='joint')|(a.forest!=f))]
   for j,c in [('base',cols),('full',cols+extra)]:
    a.loc[v.index,j]=model(tr,v,c,pen)[0]
  for j in ['base','full']:a[j+'_err']=(a[j]-a.y)**2
  w=weights(a)
  base,full=np.average(a[['base_err','full_err']],axis=0,weights=w)
  delta=a.groupby(['genus','pair','forest'])[['base_err','full_err']].mean().groupby(level=[0,1]).mean().groupby(level=0).mean()
  results.append([k,mode,len(a),a.pair.nunique(),a.genus.nunique(),co.get(k),base,full,base-full,sum(delta.base_err>delta.full_err)])
  preds.append(a[['pair','forest','panel','genus','y','base','full']].assign(trait=k,mode=mode))
pd.concat(preds).to_csv(out/'predictions.csv',index=False)
pd.DataFrame(results,columns='trait mode n pairs genera beta base full improvement better_genera'.split()).to_csv(out/'models.csv',index=False)
stats=[]
for k in ['fruit','inv','AR','WL','wing']:
 u=h.dropna(subset=[k])
 p=u.groupby(['genus','pair','forest'])[[k,'hit']].mean().groupby(level=[0,1]).mean()
 for g,v in p.groupby(level=0):
  if v[k].round(10).nunique()<2:continue
  stats.append([k,g,len(v),np.mean((v[k]-v[k].mean())*v.hit)])
pd.DataFrame(stats,columns=['trait','genus','pairs','within_cov']).to_csv(out/'within.csv',index=False)
