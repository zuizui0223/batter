"""Independent aggregation and profile arithmetic verification of archived outputs."""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.spatial.distance import cdist
p=Path(__file__).resolve().parent/'results';r=pd.read_csv(p/'held_group_scores.csv');s=pd.read_csv(p/'summary.csv');checks=0;err=0.
def check(a,b):
 global checks,err
 a,b=np.array(a,float),np.array(b,float);assert a.shape==b.shape;d=float(np.max(abs(a-b))) if a.size else 0;assert d<1e-10,d;checks+=a.size;err=max(err,d)
keys=['source','primer','split','min_test','min_train'];cols=[x for x in r if x.endswith(('_H2','_TV'))]
for _,u in s.iterrows():
 g=r.copy()
 for k in keys:g=g[g[k]==u[k]]
 assert len(g)==u.groups and int(g.test_samples.sum())==u.test_samples
 f=g.groupby('site')[cols].mean() if u.split in ('site','colony') else g.groupby(['context','site'])[cols].mean().groupby('context').mean()
 assert len(f)==u.folds and int((f.N_H2>f.S_H2).sum())==u.positive_folds
 check(f.mean().values,u[cols].astype(float).values);check([(f.N_H2.mean()-f.S_H2.mean())/f.N_H2.mean()],[u.relative_gain])
D=pd.read_csv(p/'madagascar_profiles.csv');C=pd.read_csv(p/'madagascar_support.csv');rec=json.load(open(p/'new_sources_receipt.json'))['madagascar'];assert len(C)==15 and C.total_samples.sum()==454 and (C.dry_samples+C.wet_samples==C.total_samples).all()
for a in rec['results']:
 c=C if a['label']=='all_profiles_descriptive' else C[(C.dry_samples>=int(a['label'][3:]))&(C.wet_samples>=int(a['label'][3:]))]
 if len(c)<3:continue
 x=D[D.season=='dry'].pivot(index='species',columns='order',values='wpoo_fraction').loc[c.species].to_numpy();y=D[D.season=='wet'].pivot(index='species',columns='order',values='wpoo_fraction').loc[c.species].to_numpy();check(x.sum(1),np.ones(len(c)));check(y.sum(1),np.ones(len(c)));d=cdist(np.sqrt(x)/np.sqrt(2),np.sqrt(y)/np.sqrt(2));off=~np.eye(len(c),dtype=bool);check([d.diagonal().mean(),d[off].mean()],[a['within_H'],a['between_H']]);check([np.mean(d.diagonal()**2)],[a['dry_to_wet']['own_H2']]);
result={'status':'PASS_ARCHIVED_ARITHMETIC_NOT_INDEPENDENT_BIOLOGICAL_VALIDATION','checks':checks,'max_error':err};(p/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
