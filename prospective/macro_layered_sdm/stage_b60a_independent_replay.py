"""Replay B60A exported results without importing the production analysis.

Usage: python stage_b60a_independent_replay.py ARTIFACT_DIR REPORT_JSON [--archive ZIP]
The archive defaults to ARTIFACT_DIR/b60a.zip. The frozen Monte Carlo draws are
re-ranked; this audit does not generate a new hypothesis test or new draws.
"""
from pathlib import Path
import argparse,hashlib,json,itertools,math,zipfile
import numpy as np,pandas as pd
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('artifact_dir',type=Path)
parser.add_argument('report_json',type=Path)
parser.add_argument('--archive',type=Path)
args=parser.parse_args()
root=args.artifact_dir
archive=args.archive or root/'b60a.zip'
pin='aa3859809cfa68cc96dc73bd3e2f7c4601925b31c2f638b34ab0225e5c083bd2'
digest=hashlib.sha256(archive.read_bytes()).hexdigest()
assert digest==pin,('B60A artifact ZIP SHA256',digest)
archive_members={}
with zipfile.ZipFile(archive) as z:
 assert z.testzip() is None,'B60A artifact ZIP CRC'
 for name in ['result.json','primary_mapped_pairs.csv.gz','joint_trait_source_catalogue.csv','primary_null.csv','primary_cell_joint_FD.csv.gz']:
  candidates=[n for n in z.namelist() if n==name or n.endswith('/'+name)]
  assert len(candidates)==1,('unique artifact member',name)
  raw=z.read(candidates[0]);assert raw==(root/name).read_bytes(),('extracted member bytes',name)
  archive_members[name]=hashlib.sha256(raw).hexdigest()
res=json.loads((root/'result.json').read_text());e=res['arms']['primary']
cat=pd.read_csv(root/'joint_trait_source_catalogue.csv').set_index('species')
cat['profile']=cat.coarse_profile.map(lambda s:tuple(json.loads(s)))
pairs=pd.read_csv(root/'primary_mapped_pairs.csv.gz'); assert not pairs.duplicated(['scope','species_a','species_b']).any()
p=pairs.loc[pairs.scope.eq('all')].copy();errors={}
def chk(k,a,b):
 a,b=np.asarray(a,float),np.asarray(b,float);er=float(np.max(abs(a-b),initial=0))
 assert a.shape==b.shape and er<2e-11,(k,er);errors[k]=er
def dist(cols,s,t):return sum((cat.loc[s,c]-cat.loc[t,c])**2 for c in cols)
wc=['AR_z','WL_z'];ac=['EO_z','CD_z']
p['W']=[dist(wc,s,t) for s,t in zip(p.species_a,p.species_b)]
p['A']=[dist(ac,s,t) for s,t in zip(p.species_a,p.species_b)]
chk('wing_distances',p.W,p.wing_distance);chk('sound_distances',p.A,p.sound_distance)
same=np.array([cat.loc[s,'profile']==cat.loc[t,'profile'] for s,t in zip(p.species_a,p.species_b)])
assert np.array_equal(same,p.same_coarse)
q=p.loc[same].copy()
q['group']=[(tuple(sorted((fa,fb))),cat.loc[s,'profile']) for fa,fb,s in zip(q.family_a,q.family_b,q.species_a)]
mass=q.pair_mass.sum();cov=vx=vy=0.;nv=0;coef={};strata=[]
for key,g in q.groupby('group'):
 m=g.pair_mass.sum();wx=sum(g.pair_mass*g.W);wy=sum(g.pair_mass*g.A)
 cc=sum(g.pair_mass*g.W*g.A)-wx*wy/m
 xx=sum(g.pair_mass*g.W*g.W)-wx*wx/m
 yy=sum(g.pair_mass*g.A*g.A)-wy*wy/m
 cov+=cc/mass;vx+=xx/mass;vy+=yy/mass;nv+=int(xx>1e-12 and yy>1e-12)
 for row in g.itertuples():coef[row.species_a,row.species_b]=row.pair_mass*(row.W-wx/m)/mass
 strata.append({'family_pair':key[0],'profile':key[1],'pairs':len(g),'covariance_contribution':cc/mass})
r=cov/math.sqrt(vx*vy)
chk('conditional_covariance',cov,e['conditional']['covariance']);chk('conditional_r',r,e['conditional']['r']);chk('within_variances',[vx,vy],[e['conditional']['var_W'],e['conditional']['var_A']])
assert nv==e['conditional']['nondegenerate_groups']
draws=pd.read_csv(root/'primary_null.csv').covariance.to_numpy();mu=e['null']['exact_expected_covariance']
exc=int(np.sum(abs(draws-mu)>=abs(cov-mu)-1e-12));pv=(1+exc)/(1+len(draws))
chk('p_two_sided',pv,e['null']['p_two_sided']);chk('null_summary',[draws.mean(),draws.std(),*np.quantile(draws,[.025,.975])],[e['null']['null_mean'],e['null']['null_sd'],*e['null']['null_interval']])
qa=sum(q.pair_mass*q.A);nm=sum(q.loc[q.near,'pair_mass']);nq=sum(q.loc[q.near,'pair_mass']*q.loc[q.near,'A'])
hidden={'near_mass_fraction':nm/mass,'near_acoustic_Q_fraction':nq/qa,'near_vs_all_mean_acoustic_distance':(nq/nm)/(qa/mass),'near_and_acoustic_high_mass_fraction_of_near':sum(q.loc[q.near&q.acoustic_high,'pair_mass'])/nm}
for k,v in hidden.items():chk(k,v,e['hidden'][k])
sp=[]
for s,t in itertools.combinations(cat.index,2):
 if cat.loc[s,'profile']!=cat.loc[t,'profile']:continue
 c='BF' if cat.loc[s,'family']!=cat.loc[t,'family'] else 'BG' if cat.loc[s,'genus']!=cat.loc[t,'genus'] else 'WG'
 sp.append((s,t,c,dist(wc,s,t),dist(ac,s,t)))
sp=pd.DataFrame(sp,columns=['a','b','class','W','A']);assert len(sp)==res['source']['same_coarse_source_pairs']
thresholds={}
for c,g in sp.groupby('class'):
 w,a=np.quantile(g.W,.25),np.quantile(g.A,.75);known=res['source']['thresholds'][c]
 chk(c+'_thresholds',[w,a],[known['wing_q25'],known['acoustic_q75']]);assert len(g)==known['pairs'];thresholds[c]=[w,a]
 chk(c+'_reference_counts',[(g.W<=w+1e-12).sum(),(g.A>=a-1e-12).sum()],[known['wing_near_pairs'],known['acoustic_high_pairs']])
for _,row in q.iterrows():
 w,a=thresholds[row['class']]
 assert bool(row.near)==bool(row.W<=w+1e-12);assert bool(row.acoustic_high)==bool(row.A>=a-1e-12)
active=cat.loc[cat.active_primary].copy()
involved=set(sum(([s,t] for (s,t),v in coef.items() if abs(v)>1e-14),[]));nz=sum(abs(v)>1e-14 for v in coef.values());support={}
for byref in [False,True]:
 keys=['family','profile']+(['acoustic_references'] if byref else []);mov=[];E=0.;groups={};members={}
 for key,g in active.groupby(keys):
  for n in g.index:groups[n]=key
  members[key]=list(g.index)
  if len(g)>1 and len(g[ac].drop_duplicates())>1 and involved.intersection(g.index):mov.append(list(g.index))
 for (s,t),v in coef.items():
  vals=[dist(ac,a,b) for a in members[groups[s]] for b in members[groups[t]] if a!=b];E+=v*sum(vals)/len(vals)
 name='reference_null' if byref else 'null'
 info={'movable_blocks':len(mov),'movable_taxa':sum(map(len,mov)),'nonzero_coefficients':nz,'expected_covariance':E}
 chk(name+'_support',[info[k] for k in ['movable_blocks','movable_taxa','nonzero_coefficients']],[e[name][k] for k in ['movable_blocks','movable_taxa','nonzero_coefficients']]);chk(name+'_expected',E,e[name]['exact_expected_covariance']);support[name]=info
cells=pd.read_csv(root/'primary_cell_joint_FD.csv.gz')
chk('cell_weight_sum',sum(cells.weight),1.)
chk('region_weight_sums',cells.groupby('region').weight.sum(),[1/3]*3)
chk('cell_pair_Q_closures',[sum(cells.weight*cells.wing_Q),sum(cells.weight*cells.sensory_Q),sum(cells.weight*cells.same_code_sensory_Q),sum(cells.weight*cells.wing_near_sensory_Q)],[sum(p.pair_mass*p.W),sum(p.pair_mass*p.A),qa,nq])
bs=cells.assign(block=[(rr//8,c//8) for rr,c in zip(cells.row,cells.col)]).groupby(['region','block']).weight.sum()
for region,g in bs.groupby(level=0):chk(region+'_equal_blocks',g,np.repeat(1/3/len(g),len(g)))
report={'status':'PASS','scope':'Independent algebraic replay from exported pair, cell, species and null CSVs; no raw source/range ZIP re-ingestion','artifact_sha256':digest,'member_sha256':archive_members,'recomputed':['pair distances from standardized species catalogue','literal same-profile membership and family-pair/profile groups','weighted conditional covariance and r using group moments','hidden fractions and full-source same-profile quartiles','active permutation block support and analytic null expectations','equal-region and equal-block weight totals','pair-to-cell weighted Rao closures'],'stored_draw_checks':['two-sided primary p from the archived 1999 draws','null mean, SD, and 2.5/97.5 percentiles from the archived draws'],'not_recomputed':['raw source trait standardization','range incidence-to-pair mass reconstruction','Monte Carlo acoustic assignments','source archives other than the pinned B60A output ZIP'],'covariance':cov,'r':r,'p_two_sided':pv,'null_exceedances':exc,'null_draws':len(draws),'same_code_pairs':len(q),'same_code_species':len(set(q.species_a)|set(q.species_b)),'active_primary_species':len(active),'pair_strata':len(strata),'nondegenerate_strata':nv,'support':support,'hidden':hidden,'source_thresholds':thresholds,'max_abs_error':max(errors.values()),'checks':errors,'strata_by_contribution':sorted(strata,key=lambda d:abs(d['covariance_contribution']),reverse=True)}
def convert(x):
 if isinstance(x,np.generic):return x.item()
 raise TypeError(str(type(x)))
args.report_json.parent.mkdir(parents=True,exist_ok=True)
args.report_json.write_text(json.dumps(report,indent=2,default=convert)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['checks','strata_by_contribution']},indent=2,default=convert))
print('largest_strata',json.dumps(report['strata_by_contribution'][:3],default=convert))

