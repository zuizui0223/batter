"""Independent arithmetic replay of saved primary held predictions, summaries and fold exclusions."""
from pathlib import Path
import hashlib,json,math,itertools
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent;O=P/'results';root=P.parent
r=pd.read_csv(O/'primary_predictions.csv',float_precision='round_trip');s=pd.read_csv(O/'panel_scores.csv',float_precision='round_trip');f=pd.read_csv(O/'forest_scores.csv',float_precision='round_trip');su=pd.read_csv(O/'summary.csv',float_precision='round_trip');g=pd.read_csv(O/'gains.csv',float_precision='round_trip');pairs=pd.read_csv(O/'l2o_pairs.csv',float_precision='round_trip');u=pd.read_csv(O/'l2o_within_species.csv',float_precision='round_trip');c=pd.read_csv(O/'fold_coefficients.csv');supp=pd.read_csv(O/'support.csv');tr=pd.read_csv(root/'fd2/results/species.csv').set_index('species')
# Independent frozen 280-species scaling from original strict physical CSV (no shared FD7 functions)
from zipfile import ZipFile
import io
with ZipFile('/mnt/data/crane-physical-lsa-crosswalk.zip') as z:
 b=z.read('primary_LSA_physical.csv');assert hashlib.sha256(b).hexdigest()=='99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b';x=pd.read_csv(io.BytesIO(b))
x['species']=x['scientificName.iucn'].str.lower().str.replace(' ','_');x=x.set_index('species');x=np.log(x[['AR','WL_N_m2','mass_g_physical']]);x=(x-x.mean())/x.std(ddof=0)
checks=0;mx=0.
def chk(a,b,t=1e-9):
 global checks,mx
 a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float);d=float(np.max(np.abs(a-b)));checks+=a.size;mx=max(mx,d);assert d<t,(a,b,d)
def direct(J,z):
 a=J.sum(1);w=J.sum(0);n=len(a);d=[[math.dist(z[i],z[j]) for j in range(n)] for i in range(n)];ga=sum(a[i]*a[j]*d[i][j] for i,j in itertools.product(range(n),repeat=2));ql=[sum(J[i,h]*J[j,h]*d[i][j] for i,j in itertools.product(range(n),repeat=2))/w[h]**2 for h in range(2)];be=ga-sum(w[h]*ql[h] for h in range(2));cw=np.array([sum(J[i,1]*z[i,j]/w[1]-J[i,0]*z[i,j]/w[0] for i in range(n)) for j in range(3)]);return be/ga,ga,be,np.array(ql),cw
for (model,forest,condition),a in r.groupby(['model','forest','condition']):
 j=a[['p_low','p_high']].to_numpy();y=a[['obs_low','obs_high']].to_numpy();z=x.loc[a.species].to_numpy();chk(j.sum(),1.);chk(y.sum(),1.);assert (j>0).all() and (y>=0).all();m=j.sum(1);q=j/m[:,None];yi=y.sum(1);k=yi>0;oc=y[k]/yi[k,None];v=direct(j,z);o=direct(y[k],z[k]);co=direct(q[k]/k.sum(),z[k]);row=s.query("setting=='primary' and baseline=='R0' and lam==.1 and model==@model and forest==@forest and condition==@condition").iloc[0];calc=dict(joint_nll=-np.sum(y*np.log(j)),horiz_nll=-sum(yi*np.log(m)),vert_nll=-np.sum(y*np.log(q)),upper_mae=np.mean(abs(q[k,1]-oc[:,1])),predicted_beta=v[0],observed_beta=o[0],beta_mae=abs(v[0]-o[0]),conditional_beta=co[0],conditional_beta_mae=abs(co[0]-o[0]),beta_absolute_mae=abs(v[2]-o[2]),gamma_mae=abs(v[1]-o[1]),CWM_MSE=np.mean((v[4]-o[4])**2),Rao_MAE=np.mean(abs(v[3]-o[3])));chk(list(calc.values()),[row[k] for k in calc]);
keys=['setting','baseline','lam','model'];mets=[k for k in f.columns if k not in keys+['forest']];a=s.groupby(keys+['forest'])[mets].mean().sort_index();b=f.set_index(keys+['forest'])[mets].sort_index();assert a.index.equals(b.index);chk(a,b)
a=f.groupby(keys)[mets].mean().sort_index();b=su.set_index(keys)[mets].sort_index();assert a.index.equals(b.index);chk(a,b)
for t in g.itertuples():
 a=f.query('setting==@t.setting and baseline==@t.baseline and lam==@t.lam').pivot(index='forest',columns='model',values=t.metric);d=a[t.base]-a[t.model];chk([d.mean(),sum(d>1e-12),min((d.sum()-d)/(len(d)-1))],[t.gain,t.wins,t.min_omit])
for a in [pairs,u]:
 v=np.where(abs(a.predicted_diff)<1e-12,.5,(np.sign(a.predicted_diff)==np.sign(a.observed_diff)).astype(float));chk(v,a.concordance)
for t in su.query("baseline=='R0' and lam==.1").itertuples():
 a=pairs.query('setting==@t.setting and model==@t.model');b=u.query('setting==@t.setting and model==@t.model');chk([a.concordance.mean(),b.groupby(['forest1','forest2']).concordance.mean().mean(),len(b)],[t.rank_concordance,t.within_species_concordance,t.within_pairs])
for t in c.itertuples():
 a=supp.query('setting==@t.setting').drop_duplicates('forest').set_index('forest');train=t.train_forests.split(';');assert t.forest not in train and all(a.loc[f,'block']!=a.loc[t.forest,'block'] for f in train);checks+=len(train)
res={'status':'PASS','checks':checks,'max_error':mx,'scope':'independent direct pair enumeration and saved prediction/aggregate/split replay, not independent field replication or independent optimization'};(O/'audit.json').write_text(json.dumps(res,indent=2));print(res)
