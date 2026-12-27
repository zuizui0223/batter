from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
O=Path(__file__).resolve().parent; R=O.parents[1]
p=pd.read_csv(R/'analysis/niche_center_shape_v2/profiles.csv')
F=['finger','peak','band','mass']
assert p.groupby('key')[F].nunique().max().max()<=1
traits=p.groupby('key')[F].first()
q=pd.read_csv(O/'loja_counts.csv')
assert q.iloc[:,2:].sum().tolist()==[66,11,79,30,14,70]
assert len(q)==19
rows=[]; native=[]
for s in ['SAF','ST']:
 for a in q.itertuples(index=False):
  counts=np.array([getattr(a,s+'_'+k) for k in ['lower','middle','upper']]); n=counts.sum()
  for z0,c in enumerate(counts): native.append(['Loja_2014',s,a.original_name,a.key,z0,3,int(c),90720,'m2_net_hours','boundary_only'])
  if not n: continue
  z=np.array([0,.5,1]); prob=counts/n; mu=prob@z
  rows.append([s,a.original_name,a.key,n,mu,np.sqrt(prob@((z-mu)**2)),*counts])
pd.DataFrame(native,columns=['source_id','panel','original_name','accepted_key','layer_rank','n_layers','count','effort','effort_unit','eligibility']).to_csv(O/'native_layer_records.csv',index=False)
d=pd.DataFrame(rows,columns=['system','original_name','key','n','center','width','lower','middle','upper']).join(traits,on='key')
d.to_csv(O/'external_profiles.csv',index=False)
train=p[(p.method=='capture')&p.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])].copy()
train['block']=train[['forest','source','panel']].astype(str).agg('|'.join,axis=1)
models={'finger_mass':['finger','mass'],'peak_mass':['peak','mass'],'band_mass':['band','mass'],'joint':F}
out=[]; coverage=[]; coef=[]
def center(a,cols,block):
 return a[cols]-a.groupby(block)[cols].transform('mean')
for min_n in [10,5]:
 for spec,C in models.items():
  tr=train.dropna(subset=C); tr=tr[tr.groupby('block').key.transform('size')>=2]
  for system,te0 in d[d.n>=min_n].groupby('system'):
   te=te0.dropna(subset=C)
   coverage.append([min_n,spec,system,len(tr),tr.forest.nunique(),tr.key.nunique(),len(te0),len(te)])
   if len(te)<3: continue
   for y in ['center','width']:
    for mod,cols in [('mass',['mass']), (spec,C)]:
     x=center(tr,cols,'block').to_numpy(); yy=center(tr,[y],'block').to_numpy().ravel()
     w=1/np.sqrt(tr.groupby('forest').key.transform('size').to_numpy())
     if np.linalg.matrix_rank(x*w[:,None])<len(cols): continue
     b=np.linalg.lstsq(x*w[:,None],yy*w,rcond=None)[0]
     pred=(te[cols]-te[cols].mean()).to_numpy()@b; obs=(te[y]-te[y].mean()).to_numpy()
     rho=spearmanr(pred,obs).statistic if np.std(pred)>0 and np.std(obs)>0 else np.nan
     out.append([min_n,spec,system,y,mod,len(te),np.sqrt(np.mean((pred-obs)**2)),rho,np.sqrt(np.mean(obs**2))])
     for c,v in zip(cols,b):coef.append([min_n,spec,system,y,mod,c,v])
pd.DataFrame(coverage,columns=['min_n','spec','system','train_rows','train_forests','train_species','test_all_species','test_complete_species']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(out,columns=['min_n','spec','system','outcome','model','n','rmse','rho','null_rmse']).to_csv(O/'transfer.csv',index=False)
pd.DataFrame(coef,columns=['min_n','spec','system','outcome','model','term','beta']).to_csv(O/'coefficients.csv',index=False)
pairs=[]
for n in [10,5]:
 a=d[(d.system=='SAF')&(d.n>=n)].set_index('original_name'); b=d[(d.system=='ST')&(d.n>=n)].set_index('original_name'); common=a.index.intersection(b.index)
 for i,j in itertools.combinations(common,2):
  x=a.loc[i,'center']-a.loc[j,'center']; y=b.loc[i,'center']-b.loc[j,'center']
  pairs.append([n,i,j,x,y,abs(y)-abs(x),x*y>0 if x*y!=0 else np.nan])
pd.DataFrame(pairs,columns=['min_n','species_1','species_2','gap_SAF','gap_ST','abs_gap_change','rank_preserved']).to_csv(O/'pairs.csv',index=False)
# Audit both primary and nonprimary rows, not assuming they may be pooled.
l=pd.read_csv(R/'database/tables/layer_records.csv.gz',low_memory=False)
l=l[l.n_layers.ge(3)]
g=l.groupby(['primary_representation','method','landscape_id','source_id','panel'],dropna=False).agg(rows=('record_id','size'),species=('accepted_key','nunique'),layers=('layer_rank','nunique'),counts=('count','count'),efforts=('effort','count')).reset_index()
g.to_csv(O/'db_multilayer_gate.csv',index=False)
print(pd.read_csv(O/'coverage.csv').to_string(index=False))
print(pd.read_csv(O/'transfer.csv').to_string(index=False))
print(pd.read_csv(O/'pairs.csv').groupby('min_n').agg(pairs=('rank_preserved','size'),rank=('rank_preserved','mean'),abs_gap_change=('abs_gap_change','mean')))
