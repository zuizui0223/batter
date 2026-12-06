"""Audit acoustic fits via explicit GLS; no optimizer/model/runner import.

The already fitted variance components are held fixed. This independently
rebuilds raw-count y/v, all predictors, phylogenetic covariance components,
forest fixed intercepts, the restricted-likelihood score and permutation map.
"""
from pathlib import Path
from hashlib import sha256
from itertools import permutations,product
import json
import numpy as np
import pandas as pd
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
BASE=HERE
OUT=BASE/'outputs'
panel=pd.read_csv(BASE/'inputs/panel.csv')
lock=json.loads((BASE/'source_lock.json').read_text())
observed=json.loads((OUT/'observed_fits.json').read_text())
permuted=json.loads((OUT/'permutation_fits.json').read_text())
manifest=json.loads((OUT/'manifest.json').read_text())
freeze=json.loads((BASE/'before_fit_freeze.json').read_text())
checks=[]
def check(label,ok,**detail):
    checks.append({'label':label,'passed':bool(ok),**detail})
def diff(a,b):return float(np.max(np.abs(np.asarray(a,float)-np.asarray(b,float))))

for rel,h in freeze['files'].items():check('frozen file '+rel,sha256((REPO/rel).read_bytes()).hexdigest()==h)
with np.load(REPO/lock['sources']['node_ages']['path'],allow_pickle=False) as z:
    names=z['names'].astype(str);ages=z['ages_ma']
    K=(1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
tipmap={name:i for i,name in enumerate(names)}

def reconstruct(rows,cap,adjusted):
    rows=rows.sort_values(['forest','condition','species']).reset_index(drop=True)
    H=rows.high.to_numpy(float);L=rows.low.to_numpy(float);N=H+L
    neff=N if cap is None else np.minimum(N,cap)
    hh=.5+H*neff/N;ll=.5+L*neff/N
    y=np.log(hh)-np.log(ll)-np.log(rows.effort_ratio.to_numpy(float))
    v=1/hh+1/ll
    T=rows[['zlog_mass_species','zlog_AR_species','zlog_PF_species']].to_numpy(float)
    u=rows.zU_forests.to_numpy(float)
    X=np.column_stack([T,T*u[:,None]])
    if adjusted:X=np.column_stack([X,T*rows.region.eq('Europe').to_numpy()[:,None]])
    group=rows.forest+'|'+rows.condition
    F=pd.get_dummies(group,dtype=float).to_numpy()
    W=np.column_stack([F,X])
    tips=rows.species.map(tipmap).to_numpy(int)
    related=K[np.ix_(tips,tips)]
    same=(rows.forest+'|'+rows.species).to_numpy()
    kernels=np.stack([related,related*np.outer(u,u),np.equal.outer(same,same).astype(float)])
    return rows,y,v,F,X,W,kernels

def audit_one(label,rows,cap,adjusted,saved):
    rows,y,v,F,X,W,kernels=reconstruct(rows,cap,adjusted)
    q=F.shape[1];n=len(rows);p=X.shape[1]
    theta=np.asarray(saved['theta'])
    C=np.diag(v)+np.einsum('k,kij->ij',theta,kernels)
    Ci=np.linalg.inv(C)
    info=W.T@Ci@W
    cov=np.linalg.inv(info)
    beta=cov@W.T@Ci@y
    b=beta[q:];bcov=cov[q:,q:];se=np.sqrt(np.diag(bcov));z=b/se;pv=2*ndtr(-np.abs(z))
    P=Ci-Ci@W@cov@W.T@Ci
    a=P@y
    # Undo the nonorthonormal forest dummy-volume constant to compare with
    # likelihood in orthonormal contrast space.
    obj=.5*(np.linalg.slogdet(C)[1]+np.linalg.slogdet(info)[1]-np.linalg.slogdet(F.T@F)[1]+y@P@y+(n-q-p)*np.log(2*np.pi))
    grad=np.array([.5*(np.trace(P@k)-a@k@a) for k in kernels])
    boundary=theta<=saved['boundary_tolerance']
    projected=np.where(boundary,np.minimum(grad,0),grad)
    maxpg=float(np.max(np.abs(projected)))
    result={'label':label,'rows':n,'fixed_trait_columns':p,
            'beta_max_difference':diff(b,saved['beta']),
            'beta_covariance_max_difference':diff(bcov,saved['beta_covariance']),
            'se_max_difference':diff(se,saved['se']),
            'wald_z_max_difference':diff(z,saved['wald_z']),
            'wald_p_max_difference':diff(pv,saved['wald_p']),
            'objective_difference':obj-saved['objective'],
            'gradient_max_difference':diff(grad,saved['gradient']),
            'independent_gradient':grad.tolist(),'independent_max_projected_gradient':maxpg,
            'variance_components':saved['variance_components'],
            'call_by_vegetation':{'beta':float(b[5]),'se':float(se[5]),'z':float(z[5]),'wald_p':float(pv[5])}}
    pass_numeric=max(result[k] for k in ['beta_max_difference','beta_covariance_max_difference','se_max_difference','wald_z_max_difference','wald_p_max_difference','gradient_max_difference'])<1e-8 and abs(result['objective_difference'])<1e-8
    check('independent GLS and score '+label,pass_numeric and maxpg<=saved['kkt_tolerance'],**{k:result[k] for k in ['beta_max_difference','se_max_difference','gradient_max_difference','independent_max_projected_gradient']})
    # Predictor-only partial regression and fixed-variance influence geometry.
    target=F.shape[1]+5
    nuisance=np.delete(W,target,axis=1)
    residual=W[:,target]-nuisance@np.linalg.lstsq(nuisance,W[:,target],rcond=None)[0]
    influence=(cov@W.T@Ci)[target]
    geometry={'residualized_target_squared_norm_by_region':{reg:float(np.sum(residual[rows.region.eq(reg)]**2)) for reg in rows.region.unique()},
              'fixed_variance_target_influence_squared_norm_by_region':{reg:float(np.sum(influence[rows.region.eq(reg)]**2)) for reg in rows.region.unique()},
              'residualized_target_squared_norm_by_forest':{f:float(np.sum(residual[rows.forest.eq(f)]**2)) for f in rows.forest.unique()},
              'fixed_variance_target_influence_max_abs_by_forest':{f:float(np.max(np.abs(influence[rows.forest.eq(f)]))) for f in rows.forest.unique()}}
    return result,geometry

observed_results=[];geometries={}
with threadpool_limits(limits=1):
    for label,rec in observed.items():
        rows=panel.copy();cap=None if label.startswith('uncapped') else 30;adjusted=label!='primary'
        if label.startswith('omit_forest_'):
            forest=label[len('omit_forest_'):-len('_region_adjusted')]
            rows=rows[rows.forest.ne(forest)]
        elif label=='new_forests_only_region_adjusted':rows=rows[~rows.forest.isin(['Amana','BDFFP'])]
        result,geo=audit_one(label,rows,cap,adjusted,rec['fit']);observed_results.append(result);geometries[label]=geo

    groups=[('Aargau','Bavarian'),('Amana','BDFFP','Nouragues')]
    forests=sum(groups,());u=panel.drop_duplicates('forest').set_index('forest').zU_forests.to_dict()
    maps=[]
    for pieces in product(*(permutations(group) for group in groups)):
        donors=sum(pieces,());maps.append(dict(zip(forests,donors)))
    check('twelve unique region-preserving assignments',len(maps)==12 and len({tuple(m[f] for f in forests) for m in maps})==12)
    assignment_table=pd.read_csv(OUT/'permutation_assignments.csv')
    check('all assignment table records present',len(assignment_table)==60)
    permutation_results=[]
    for rec in permuted:
        idx=rec['assignment'];mapping=maps[idx]
        check('permutation donor mapping '+str(idx)+' '+rec['variant'],mapping==rec['vegetation_donors'])
        identity=all(f==mapping[f] for f in forests)
        check('permutation identity flag '+str(idx)+' '+rec['variant'],identity==rec['identity'])
        table=assignment_table[assignment_table.assignment.eq(idx)].set_index('forest')
        for forest in forests:
            check('assignment CSV '+str(idx)+' '+forest,table.loc[forest,'vegetation_donor_forest']==mapping[forest] and abs(table.loc[forest,'assigned_zU_forests']-u[mapping[forest]])<1e-12)
        changed=panel.copy();changed['zU_forests']=changed.forest.map({f:u[mapping[f]] for f in forests})
        result,_=audit_one('permutation_'+str(idx)+'_'+rec['variant'],changed,30,rec['variant']=='region_adjusted',rec['result']['fit'])
        result.update(assignment=idx,variant=rec['variant'],identity=identity)
        permutation_results.append(result)
        if identity:
            check('identity returns observed '+rec['variant'],diff(rec['result']['fit']['beta'],observed[rec['variant']]['fit']['beta'])<1e-12)

summary=pd.read_csv(OUT/'permutation_summary.csv');recounts=[]
for variant in ['primary','region_adjusted']:
    zi=next(r['call_by_vegetation']['z'] for r in observed_results if r['label']==variant)
    pz=np.array([r['call_by_vegetation']['z'] for r in permutation_results if r['variant']==variant])
    for statistic,mask in [('negative_wald_z',pz<=zi+1e-10),('absolute_wald_z_descriptive',np.abs(pz)>=abs(zi)-1e-10)]:
        n=int(mask.sum());pv=n/12;s=summary[(summary.analysis==variant)&(summary.statistic==statistic)].iloc[0]
        check('permutation recount '+variant+' '+statistic,n==s.exceedances_converged and abs(pv-s.permutation_p)<1e-12)
        recounts.append({'analysis':variant,'statistic':statistic,'exceedances':n,'assignments':12,'p':pv,'identity_included':True})

a=observed['omit_forest_Aargau_region_adjusted']['fit'];b=observed['omit_forest_Bavarian_region_adjusted']['fit']
repeat={'first_six_beta_max_difference':diff(a['beta'][:6],b['beta'][:6]),
        'first_six_beta_covariance_max_difference':diff(np.array(a['beta_covariance'])[:6,:6],np.array(b['beta_covariance'])[:6,:6]),
        'both_all_variance_components_zero':bool(np.all(np.asarray(a['theta'])==0) and np.all(np.asarray(b['theta'])==0)),
        'geometries':{label:geometries[label] for label in ['omit_forest_Aargau_region_adjusted','omit_forest_Bavarian_region_adjusted']},
        'explanation':'After dropping either European forest, only one European U remains; regional trait slopes absorb its entire interaction contribution. With fitted variance components all zero, common interaction coefficients and covariance come solely from the same unchanged Neotropical data, so their equality is expected.'}
newgeo=geometries['new_forests_only_region_adjusted']
report={'status':'PASS' if all(c['passed'] for c in checks) else 'FAIL','optimizer_refitted':False,'imported_model_or_runner':False,
        'method':'Explicit full-data forest-intercept GLS and REML score at saved variance components; independently rebuilt response, covariance kernels and permutation assignments.',
        'n_observed_checked':len(observed_results),'n_permutation_fits_checked':len(permutation_results),'n_checks':len(checks),
        'checks':checks,'observed_results':observed_results,'permutation_results':permutation_results,'permutation_recounts':recounts,
        'identical_leaveout_results':repeat,'new_forests_only_design_geometry':newgeo,
        'new_forests_only_interpretation':'19rows,15species,3forests comprise two European forests and one Neotropical forest. After regional trait baselines, the Neotropical forest contains no within-region vegetation contrast. Its target-design residual and fixed-variance target influence are numerically zero; the interaction is identified by the two European forests. This is not three independent forest contrasts or confirmation across both regions.',
        'input_hashes':{str(p.relative_to(REPO)):sha256(p.read_bytes()).hexdigest() for p in [BASE/'inputs/panel.csv',BASE/'source_lock.json',BASE/'before_fit_freeze.json',OUT/'observed_fits.json',OUT/'permutation_fits.json',OUT/'permutation_summary.csv',OUT/'permutation_assignments.csv']}}
(HERE/'audits/independent_numeric_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
print(json.dumps({'status':report['status'],'checks':len(checks),'max_beta_error':max(r['beta_max_difference'] for r in observed_results+permutation_results),'max_score_error':max(r['gradient_max_difference'] for r in observed_results+permutation_results),'recounts':recounts,'new_forest_geometry':newgeo,'repeat_max_beta_error':repeat['first_six_beta_max_difference']},indent=2))
assert report['status']=='PASS'
