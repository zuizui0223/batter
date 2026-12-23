"""Append archived horizontal observations to the hierarchical registry, never vertical tiers."""
import sys, sqlite3, shutil, json, pathlib, collections
import numpy as np

src,dst=map(pathlib.Path,sys.argv[1:3]); dst.parent.mkdir(parents=True,exist_ok=True)
assert src.resolve()!=dst.resolve()
shutil.copyfile(src,dst)
c=sqlite3.connect(dst); c.row_factory=sqlite3.Row
def query(q,params=()): return c.execute(q,params).fetchall()
def rows(q,params=()): return [tuple(r) for r in query(q,params)]
registry='int_hierarchical_site_registry_v25'
before=rows('select * from '+registry)
assert len(before)==132 and len(set(r[:3] for r in before))==132
c.executescript("""
CREATE TABLE int_horizontal_observation_v27 (
 landscape TEXT NOT NULL, study_block TEXT NOT NULL, site_key TEXT NOT NULL,
 sampling_period TEXT NOT NULL, condition TEXT NOT NULL, native_taxon_code TEXT NOT NULL,
 source_value INTEGER NOT NULL CHECK(source_value>=0), metric TEXT NOT NULL,
 source_table TEXT NOT NULL, source_doi TEXT NOT NULL,
 PRIMARY KEY(landscape,study_block,site_key,sampling_period,condition,native_taxon_code));
CREATE TABLE int_horizontal_site_features_v27 (
 landscape TEXT NOT NULL, study_block TEXT NOT NULL, site_key TEXT NOT NULL,
 habitat TEXT NOT NULL, features_json TEXT NOT NULL, source_table TEXT NOT NULL,
 source_doi TEXT NOT NULL, PRIMARY KEY(landscape,study_block,site_key));
CREATE TABLE int_horizontal_intake_v27 (
 landscape TEXT, study_block TEXT, site_key TEXT, status TEXT, reason TEXT,
 PRIMARY KEY(landscape,study_block,site_key));
CREATE TABLE int_kili_holdout_v27 (
 plot TEXT, habitat TEXT, model TEXT, bray_curtis REAL, cross_entropy REAL,
 PRIMARY KEY(plot,model));
""")
def register(l,b,s,qual,doi,hab,features,table):
 c.execute('insert into '+registry+' values(?,?,?,?,?,?,?,?)',(l,b,s,l,'forest_plot','horizontal_composition_structure' if features else 'horizontal_composition',qual,doi))
 c.execute('insert into int_horizontal_site_features_v27 values(?,?,?,?,?,?,?)',(l,b,s,hab,json.dumps(features,ensure_ascii=False,allow_nan=False),table,doi))
 intake(l,b,s,'included',qual)
def intake(l,b,s,status,reason):
 c.execute('insert into int_horizontal_intake_v27 values(?,?,?,?,?)',(l,b,s,status,reason))
def obs(l,b,s,p,k,t,n,metric,table,doi):
 assert n is not None and n>=0 and int(n)==n
 c.execute('insert into int_horizontal_observation_v27 values(?,?,?,?,?,?,?,?,?,?)',(l,b,s,p,k,t,int(n),metric,table,doi))
l,b,doi='SAFE_Borneo','Yoh_2023','10.5281/zenodo.7740421'
tab='int_yoh_site_covariates_v20'
safe={}
for r in query('select * from '+tab):
 s=r['location']; hab=r['habitat']
 if hab not in ('Heavily logged forest','Logged forest','Old-growth forest'):
  intake(l,b,s,'excluded','nonforest habitat: '+hab); continue
 fs={k:r[k] for k in r.keys() if k not in ('location','habitat')}
 if fs.get('covariate_conflict'): fs={k:None for k in fs if k!='covariate_conflict'}|{'covariate_conflict':1}
 register(l,b,s,'horizontal positive acoustic archive; no validated effort or zero nights',doi,hab,fs,tab); safe[s]=hab
assert len(safe)==41, safe
tab='int_yoh_site_date_phonic_v20'
for r in query('select * from '+tab):
 if r['location'] in safe:
  assert r['habitat']==safe[r['location']]
  obs(l,b,r['location'],r['date'],r['habitat'],r['phonic_code'],r['archived_events'],'archived classified events',tab,doi)
l,b,doi='Kilimanjaro','Kilimanjaro_v16','10.6084/m9.figshare.14958312'
tab='int_kilimanjaro_plot_v16'; kili={}
for r in query('select * from '+tab):
 s=r['plot']; hab=r['habitat']
 if hab not in {'fer','flm','foc','fod','fpd','fpo'}:
  intake(l,b,s,'excluded','not forest habitat code: '+hab);continue
 fs={k:r[k] for k in r.keys() if k not in ('plot','habitat','scope','source_doi')}
 register(l,b,s,'horizontal source sonotype activity matrix; explicit zero cells',doi,hab,fs,tab); kili[s]=(hab,fs)
assert len(kili)==30
assert set(collections.Counter(v[0] for v in kili.values()).values())=={5}
tab='int_kilimanjaro_community_v16'; counts=collections.defaultdict(dict)
for r in query('select * from '+tab):
 s=r['plot']
 if s in kili:
  assert r['Sonotype'] not in counts[s]
  counts[s][r['Sonotype']]=r['source_activity_count']
  obs(l,b,s,'source_pooled','',r['Sonotype'],r['source_activity_count'],'source sonotype activity count',tab,doi)
assert len(counts)==30 and set(map(len,counts.values()))=={20}
l,b,doi='Cansiglio','Cansiglio_v20','10.5281/zenodo.21808015'
tab='int_cansiglio_site_date_phonic_v20'
clear={'10C','12D','12G','14F','15C','17E','19F','9A','C1','C2','C3','C4','C5','C6'}
seen={r[0] for r in query('select distinct SITE from '+tab)}
assert clear<=seen
for s in sorted(seen):
 if s not in clear: intake(l,b,s,'excluded','ambiguous composite site label');continue
 register(l,b,s,'horizontal positive acoustic events; treatments not separate forest sites; effort unverified',doi,'forest',{},tab)
for r in query('select * from '+tab):
 if r['SITE'] in clear:
  obs(l,b,r['SITE'],r['DATE'],r['TREATMENT'],r['SPECIES'],r['archived_events'],'archived classified events',tab,doi)
# Leave entire forest habitat out; sonotype composition, not individuals or vertical structure.
sites=sorted(kili); codes=sorted(counts[sites[0]])
assert all(set(counts[s])==set(codes) for s in sites)
Y=np.array([[counts[s][t] for t in codes] for s in sites],float)
zero_sites=[s for s,y in zip(sites,Y) if y.sum()==0]
positive=Y.sum(1)>0
sites=[s for s,ok in zip(sites,positive) if ok];Y=Y[positive]
P=Y/Y.sum(1,keepdims=True)
Z=np.log(Y+.5);Z-=Z.mean(1,keepdims=True)
H=np.array([kili[s][0] for s in sites])
X=np.array([[kili[s][1][k] for k in ('cHeight','cClosure','vegHet')] for s in sites],float)
assert np.isfinite(X).all()
for h in sorted(set(H)):
 tr=H!=h; te=~tr
 # equal weight per training site; covariate standardized strictly within training fold
 smooth=(Y[tr]+.5)/(Y[tr]+.5).sum(1,keepdims=True)
 baseline=np.tile(smooth.mean(0),(sum(te),1))
 mu=X[tr].mean(0);sd=X[tr].std(0);sd[sd==0]=1
 xt=(X[tr]-mu)/sd; xv=(X[te]-mu)/sd
 zm=Z[tr].mean(0)
 beta=np.linalg.solve(xt.T@xt+10*np.eye(xt.shape[1]),xt.T@(Z[tr]-zm))
 pred=zm+xv@beta; pred=np.exp(pred-pred.max(1,keepdims=True));pred/=pred.sum(1,keepdims=True)
 for name,Q in [('training_mean',baseline),('forest_structure_ridge',pred)]:
  for s,p,q in zip(np.array(sites)[te],P[te],Q):
   c.execute('insert into int_kili_holdout_v27 values(?,?,?,?,?)',(str(s),str(h),name,float(np.abs(p-q).sum()/2),float(-(p*np.log(np.maximum(q,1e-15))).sum())))
after=rows('select * from '+registry)
assert set(before)<=set(after) and len(after)==217
assert len(set(r[:3] for r in after))==217
assert all(r[5].startswith('horizontal') for r in set(after)-set(before))
stats=rows('select landscape,count(distinct site_key),count(*),sum(source_value) from int_horizontal_observation_v27 group by landscape')
assert sum(x[1] for x in stats)==85
metrics=rows('select model,count(*),avg(bray_curtis),avg(cross_entropy) from int_kili_holdout_v27 group by model')
blocks=rows('select habitat,model,avg(bray_curtis),avg(cross_entropy) from int_kili_holdout_v27 group by habitat,model')
integrity=c.execute('pragma integrity_check').fetchone()[0];assert integrity=='ok'
c.commit(); c.close()
out={'prior_registered_locations':132,'new_horizontal_locations':85,'distinct_registered_locations':217,'africa_asia_new':71,'tier_A_landscape':31,'vertical_quantitative_sites':10,'strict_vertical_sites':3,'BDFFP_observed_points_added':0,'source_counts':stats,'kili_zero_activity_sites_excluded_from_conditional_composition':zero_sites,'kili_holdout_summary':metrics,'kili_holdout_by_habitat':blocks,'excluded':{'SAFE':4,'Kilimanjaro':34,'Cansiglio':len(seen-clear)},'integrity':integrity}
dst.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
