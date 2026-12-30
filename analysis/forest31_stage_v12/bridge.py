import numpy as np,pandas as pd
from pathlib import Path
P=Path('../forest31_stage_v11');D=Path('../../database/tables')
v=pd.read_csv(P/'community.csv').query("method=='capture' and diet_fruit_pct>=50 and not rank_only").dropna(subset=['digit3_over_digit5','mass_g'])
u=pd.read_csv(P/'food_units.csv')
l=pd.read_csv(D/'food_links.csv.gz').rename(columns={'accepted_key':'bat'})
l['plant']=l.food.str.lower().str.replace('_',' ').str.strip()
l['pg']=l.plant.str.split().str[0]
f=pd.read_csv('fig_crops.csv')
d=l.query("food_kind=='plant, fruit'").merge(f,on='plant').drop_duplicates(['bat','plant'])
d['focal']=d.bat.isin(v.bat);d.to_csv('fig_diet.csv',index=False)
r=pd.read_csv(D/'resources.csv.gz').query("kind=='fruiting plants'").rename(columns={'taxon':'pg'})
r.to_csv('amana_supply.csv',index=False)
key=r[['pg','layer']].drop_duplicates();key['high']=key.layer.eq('high').astype(float)
s=l[l.source.eq('seed-dispersal networks (B64C)')].drop_duplicates(['bat','plant']).merge(key[['pg','high']])
p=s.groupby('bat').agg(y=('high','mean'),size=('plant','size')).reset_index()
p['panel']='guild4'
profiles=pd.concat([u.groupby(['panel','bat']).agg(y=('y','mean'),size=('unit','nunique')).reset_index(),p])
profiles.to_csv('profiles.csv',index=False)
rng=np.random.default_rng(1201)
rows=[];cohorts=[];local=[]
for name,g in profiles.groupby('panel'):
 for minimum in [1,2]:
  q=v.merge(g[g['size']>=minimum],on='bat')
  q=q[q.groupby('forest').bat.transform('size')>=3]
  if q.bat.nunique()<5:continue
  q=q.copy();q['logD']=np.log(q.digit3_over_digit5);q['logM']=np.log(q.mass_g)
  cohorts.append(q.assign(minimum=minimum))
  for a,b in [('logD','y'),('logD','upper_share'),('y','upper_share')]:
   for forest,z in q.groupby('forest'):
    if z[a].nunique()>1 and z[b].nunique()>1:local.append([name,minimum,a,b,forest,len(z),z[a].corr(z[b],method='spearman')])
  sp=q.drop_duplicates('bat').reset_index(drop=True);idx=sp.set_index('bat').index.get_indexer(q.bat)
  weights=1/np.sqrt(q.groupby('forest').bat.transform('size').values)
  free=np.argsort(rng.random((len(sp),9999)),axis=0)
  within=np.tile(np.arange(len(sp))[:,None],(1,9999))
  for ids in sp.groupby('genus').indices.values():within[ids]=ids[np.argsort(rng.random((len(ids),9999)),axis=0)]
  for a,b,c in [('logD','y',[]),('logD','upper_share',[]),('y','upper_share',[]),('y','upper_share',['logD']),('logD','upper_share',['y'])]:
   for adj in ['forest','mass','mass_genus']:
    C=pd.get_dummies(q.forest,dtype=float).values
    if adj!='forest':C=np.c_[C,q.logM]
    if adj=='mass_genus':C=np.c_[C,pd.get_dummies(q.genus,dtype=float)]
    if c:C=np.c_[C,q[c].values]
    C=C*weights[:,None]
    R=(np.eye(len(q))-C@np.linalg.pinv(C))*weights[None,:];V=R@q[b].values;Z=R@np.eye(len(sp))[idx]
    A=sp[a].values
    def score(x):
     h=Z@x
     return (V@h)/(np.linalg.norm(V)*np.maximum(np.linalg.norm(h,axis=0),1e-10))
    obs=score(A)
    def test(i):
     r=score(A[i]);return (1+sum(abs(r-r.mean())>=abs(obs-r.mean())-1e-10))/10000
    rows.append([name,minimum,a,b,'+'.join(c) or '-',adj,len(sp),sp.genus.nunique(),q.forest.nunique(),len(q),obs,test(free),test(within)])
pd.concat(cohorts).to_csv('membership.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(rows,columns='panel minimum predictor outcome other adjust bats genera forests cases partial_r p_free p_genus'.split()).to_csv('bridge.csv',index=False)
pd.DataFrame(local,columns='panel minimum predictor outcome forest n rho'.split()).to_csv('local.csv',index=False)
print(d.groupby('focal').agg({'bat':'nunique','plant':'nunique','study':'size'}))
