#!/usr/bin/env python3
"""Frozen BatVerticalDB beta-binomial M0-M4 fits and actual grouped holdouts."""
from __future__ import annotations
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MKL_NUM_THREADS','1')
import argparse, collections, csv, hashlib, json, math, pathlib, time, platform
import numpy as np
import scipy
from scipy.special import expit
from scipy.stats import betabinom
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
import jax.scipy.special as jsp
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS, init_to_median
from numpyro.infer.util import log_density
import arviz as az

HERE=pathlib.Path(__file__).resolve().parent
SOURCE_SHA=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
TRAITS=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
PINS={
 'capture_gedi_core_n5.csv':'e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d',
 'fold_membership_and_train_scaling.json':'a3df3737feb1dd5f50dc29ba9cda763f1f89d83882e7d72f6303926d2bf9fc24',
 'fold_support.csv':'02dd59cc63b8774820a24d22d8ac0fdba4f8c739a96fefd8d3f3df8f3c366b85',
 'MODEL_SPEC.md':'2d5e99558d002a7af6da8c6bdf7819df3b9a49d5ffaf337880a18fb5a4bb6e13'}
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def dump(path,x):
    temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');temp.replace(path)
def check(x,msg):
    if not x:raise ValueError(msg)
def seed(label):return int.from_bytes(hashlib.sha256(('BatV10|'+label).encode()).digest()[:4],'little')%2147483647
def emit(**x):print(json.dumps(x,allow_nan=False),flush=True)
def readcsv(p):return list(csv.DictReader(p.open()))
def beta_binomial_logpmf(U,N,aa,bb):
    # Direct log-gamma formula avoids JAX 0.6.2 betaln's ~7e-7 approximation.
    def lb(x,y):return jsp.gammaln(x)+jsp.gammaln(y)-jsp.gammaln(x+y)
    return jsp.gammaln(N+1)-jsp.gammaln(U+1)-jsp.gammaln(N-U+1)+lb(U+aa,N-U+bb)-lb(aa,bb)

def load_inputs(inp):
    for name,h in PINS.items():check(sha(inp/name)==h,'input pin '+name)
    rows=readcsv(inp/'capture_gedi_core_n5.csv');check(len(rows)==99,'99-row core')
    ids=[r['pair_id'] for r in rows];check(len(set(ids))==99,'unique pairs')
    keys=sorted({r['taxon_key'] for r in rows});forests=sorted({r['landscape_id'] for r in rows})
    z=np.load(inp/'phylogeny_JDF29_verified.npz',allow_pickle=False)
    names=[str(x) for x in z['names']];K=np.asarray(z['cov'],dtype=float)
    check(names==keys and len(keys)==29 and len(forests)==9,'exact matrix roster')
    check(hashlib.sha256(np.asarray(K,dtype='<f8').tobytes()).hexdigest()=='0f7718ee2c996f7849101aced9d0e9a7f7a46ab4d7983cc21c223a8a2a266320','covariance semantic hash')
    check(np.max(abs(K-K.T))<1e-12 and np.min(np.linalg.eigvalsh(K))>0,'positive definite K')
    U=np.array([int(float(r['upper_count'])) for r in rows]);L=np.array([int(float(r['lower_count'])) for r in rows])
    x=np.array([[float(r[t]) for t in TRAITS] for r in rows]);f=np.array([float(r['foliage_centroid_m']) for r in rows])
    return dict(rows=rows,ids=ids,keys=keys,forests=forests,U=U,N=U+L,x=x,f=f,
        offset=np.array([float(r['log_effort_offset']) for r in rows]),
        si=np.array([keys.index(r['taxon_key']) for r in rows],dtype=np.int32),
        fi=np.array([forests.index(r['landscape_id']) for r in rows],dtype=np.int32),
        chol=np.linalg.cholesky(K),K=K)

def transform(data,train_ids):
    idx=[data['ids'].index(x) for x in train_ids];rows=[data['rows'][i] for i in idx]
    kt=sorted({r['taxon_key'] for r in rows});ft=sorted({r['landscape_id'] for r in rows})
    ki=[next(i for i,r in enumerate(data['rows']) if r['taxon_key']==k) for k in kt]
    fi=[next(i for i,r in enumerate(data['rows']) if r['landscape_id']==f) for f in ft]
    mean=data['x'][ki].mean(0);sd=data['x'][ki].std(0);fm=data['f'][fi].mean();fs=data['f'][fi].std()
    check(np.all(sd>1e-10) and fs>1e-10,'constant training predictor')
    mask=np.zeros(99,dtype=bool);mask[idx]=True
    scaler=dict(trait_mean=mean.tolist(),trait_sd=sd.tolist(),forest_mean=float(fm),forest_sd=float(fs),
        trait_scaling_keys=kt,forest_scaling_landscapes=ft)
    # Physically replace all held-out outcomes/denominators before passing to sampler.
    args=((data['x']-mean)/sd,(data['f']-fm)/fs,data['offset'],np.where(mask,data['N'],0),
          np.where(mask,data['U'],0),mask,data['si'],data['fi'],data['chol'])
    return tuple(jnp.asarray(v) for v in args),scaler

def make_model(m):
    def model(X,F,offset,N,U,mask,si,fi,chol):
        alpha=numpyro.sample('alpha',dist.Normal(0,2))
        sl=numpyro.sample('sigma_landscape',dist.HalfNormal(1))
        zl=numpyro.sample('z_landscape',dist.Normal(0,1).expand([9]).to_event(1))
        eta=offset+alpha+sl*zl[fi]
        if m>=1:
            sp=numpyro.sample('sigma_phylo',dist.HalfNormal(1))
            ss=numpyro.sample('sigma_species',dist.HalfNormal(1))
            zp=numpyro.sample('z_phylo',dist.Normal(0,1).expand([29]).to_event(1))
            zs=numpyro.sample('z_species',dist.Normal(0,1).expand([29]).to_event(1))
            eta=eta+(sp*(chol@zp)+ss*zs)[si]
        if m>=2:
            beta=numpyro.sample('beta',dist.Normal(0,1).expand([5]).to_event(1));eta=eta+X@beta
        if m>=3:
            gamma=numpyro.sample('gamma',dist.Normal(0,1));eta=eta+gamma*F
        if m>=4:
            delta=numpyro.sample('delta',dist.Normal(0,.5));eta=eta+delta*X[:,2]*F
        rho=numpyro.sample('rho',dist.Beta(1,4))
        logk=jnp.log1p(-rho)-jnp.log(rho)
        aa=jnp.exp(jax.nn.log_sigmoid(eta)+logk)
        bb=jnp.exp(jax.nn.log_sigmoid(-eta)+logk)
        numpyro.deterministic('eta',eta)
        numpyro.deterministic('p',jax.nn.sigmoid(eta))
        numpyro.factor('obs',jnp.sum(jnp.where(mask,beta_binomial_logpmf(U,N,aa,bb),0.)))
    return model

def implementation_checks(data):
    check(abs(expit(math.log(.25))-.2)<1e-14,'offset orientation')
    N=np.array([5,20,100,30]);U=np.array([0,5,100,19]);p=np.array([.1,.3,.9,.5]);rho=np.array([.1,.2,.05,.4]);k=(1-rho)/rho
    d=dist.BetaBinomial(jnp.array(p*k),jnp.array((1-p)*k),total_count=jnp.array(N))
    builtin_error=float(np.max(abs(np.asarray(d.log_prob(jnp.array(U)))-betabinom.logpmf(U,N,p*k,(1-p)*k))))
    err=float(np.max(abs(np.asarray(beta_binomial_logpmf(jnp.array(U),jnp.array(N),jnp.array(p*k),jnp.array((1-p)*k)))-betabinom.logpmf(U,N,p*k,(1-p)*k))))
    check(err<1e-9,'independent logpmf')
    check(np.allclose(np.array(d.mean),N*p) and np.allclose(np.array(d.variance),N*p*(1-p)*(1+(N-1)*rho)),'BB moments')
    rng=np.random.default_rng(20261214);q=rng.beta(p*k,(1-p)*k,size=(100000,4));sim=rng.binomial(N,q)
    mean_error=float(np.max(abs(sim.mean(0)-N*p)/np.sqrt(sim.var(0)/len(sim))))
    var_error=float(np.max(abs(sim.var(0)/(N*p*(1-p)*(1+(N-1)*rho))-1)))
    check(mean_error<6 and var_error<.04,'simulation moments')
    train=[r['pair_id'] for r in data['rows'] if r['landscape_id']!='Amana'];args,_=transform(data,train)
    theta=dict(alpha=.2,sigma_landscape=.5,z_landscape=jnp.linspace(-.4,.4,9),
        sigma_phylo=.6,sigma_species=.3,z_phylo=jnp.linspace(-.2,.2,29),z_species=jnp.linspace(-.3,.3,29),
        beta=jnp.array([.1,-.2,.3,-.1,.2]),gamma=.15,delta=-.1,rho=.2)
    a=list(args);a[3]=jnp.asarray(data['N']);a[4]=jnp.asarray(data['U'])
    b=list(a);b[4]=jnp.where(a[5],a[4],a[3]-a[4])
    la,_=log_density(make_model(4),tuple(a),{},theta);lb,_=log_density(make_model(4),tuple(b),{},theta)
    leak=float(abs(la-lb));check(leak==0,'held outcomes affect train density')
    return dict(offset_orientation=True,max_logpmf_error=err,unused_builtin_logpmf_error=builtin_error,analytic_moments=True,
        simulated_mean_max_standard_errors=mean_error,simulated_variance_max_relative_error=var_error,
        heldout_outcome_logdensity_change=leak,passed=True)

def prior_predictive(data,out,contract_hash):
    args,scaler=transform(data,data['ids']);X=np.array(args[0]);F=np.array(args[1]);rng=np.random.default_rng(20261214)
    D=6000;alpha=rng.normal(0,2,D);sl=abs(rng.normal(size=D));zl=rng.normal(size=(D,9))
    sp=abs(rng.normal(size=D));ss=abs(rng.normal(size=D));zp=rng.normal(size=(D,29));zs=rng.normal(size=(D,29))
    beta=rng.normal(size=(D,5));gamma=rng.normal(size=D);delta=rng.normal(0,.5,D);rho=rng.beta(1,4,D);k=(1-rho)/rho
    base=data['offset'][None,:]+alpha[:,None]+(sl[:,None]*zl)[:,data['fi']]
    summaries=[]
    for m in range(5):
        eta=base.copy()
        if m>=1:eta+=(sp[:,None]*(zp@data['chol'].T)+ss[:,None]*zs)[:,data['si']]
        if m>=2:eta+=beta@X.T
        if m>=3:eta+=gamma[:,None]*F
        if m>=4:eta+=delta[:,None]*(X[:,2]*F)
        p=expit(eta);pc=np.clip(p,np.finfo(float).eps,1-np.finfo(float).eps)
        q=rng.beta(pc*k[:,None],(1-pc)*k[:,None]);u=rng.binomial(data['N'],q)
        check(np.isfinite(p).all() and np.all((u>=0)&(u<=data['N'])),'prior range')
        summaries.append(dict(model='M'+str(m),draws=D,probability_quantiles=np.quantile(p,[.005,.025,.5,.975,.995]).tolist(),
            probability_below_001=float((p<.001).mean()),probability_above_999=float((p>.999).mean()),
            all_lower_fraction=float((u==0).mean()),all_upper_fraction=float((u==data['N']).mean()),
            per_draw_mean_fraction_quantiles=np.quantile((u/data['N']).mean(1),[.025,.5,.975]).tolist(),finite=True))
    result=dict(status='PASSED_NUMERICAL_AND_BROAD_PRIOR_SUPPORT',prior_amended=False,contract_sha256=contract_hash,
        source_code_sha256=SOURCE_SHA,
        implementation_checks=implementation_checks(data),models=summaries,
        assessment='Priors intentionally permit strong stratum imbalance and extra-binomial variation; broad support is not empirical calibration.',
        observed_upper_counts_used_for_prior_tuning=False,seed=20261214)
    dump(out/'prior_predictive.json',result);emit(event='PRIOR_COMPLETE',result=result)

def diagnostics(samples,extras):
    latent={k:v for k,v in samples.items() if k not in ['p','eta']}
    idata=az.from_dict(posterior=latent,sample_stats={'energy':extras['energy'],'diverging':extras['diverging']})
    rr=az.rhat(idata,method='rank');eb=az.ess(idata,method='bulk');et=az.ess(idata,method='tail')
    pred=az.from_dict(posterior={'eta':samples['eta']})
    p_r=az.rhat(pred)['eta'];p_b=az.ess(pred,method='bulk')['eta'];p_t=az.ess(pred,method='tail')['eta']
    bf=np.asarray(az.bfmi(idata));div=int(np.asarray(extras['diverging']).sum());tree=int((np.asarray(extras['num_steps'])>=4095).sum())
    arrays=[np.asarray(v) for d in [rr,eb,et] for v in d.data_vars.values()]+[np.asarray(p_r),np.asarray(p_b),np.asarray(p_t),bf]
    if not all(np.isfinite(x).all() for x in arrays):
        return dict(passed=False,failure_reasons=['nonfinite_diagnostic'],divergences=div,max_treedepth_count=tree)
    rh=max(float(v.max()) for v in rr.data_vars.values());bulk=min(float(v.min()) for v in eb.data_vars.values());tail=min(float(v.min()) for v in et.data_vars.values())
    pr=float(p_r.max());pb=float(p_b.min());pt=float(p_t.min())
    reasons=[]
    if not np.isfinite([rh,bulk,tail,pr,pb,pt,*bf]).all():reasons.append('nonfinite_diagnostic')
    if max(rh,pr)>=1.01:reasons.append('rhat_at_least_1.01')
    if min(bulk,pb)<400:reasons.append('bulk_ess_below_400')
    if min(tail,pt)<400:reasons.append('tail_ess_below_400')
    if div:reasons.append('divergences')
    if bf.min()<.3:reasons.append('bfmi_below_0.3')
    return dict(passed=not reasons,failure_reasons=reasons,max_rhat=rh,min_bulk_ess=bulk,min_tail_ess=tail,
        predictive_max_rhat=pr,predictive_min_bulk_ess=pb,predictive_min_tail_ess=pt,
        predictive_diagnostic_scale='eta_logit_before_sigmoid_rounding',sigmoid_saturated_draw_cells=int(((samples['p']==0)|(samples['p']==1)).sum()),
        divergences=div,bfmi_by_chain=bf.tolist(),max_treedepth_count=tree,
        mean_accept_prob=float(np.asarray(extras['accept_prob']).mean()))

def build_jobs(inp,data):
    ff=json.loads((inp/'fold_membership_and_train_scaling.json').read_text())
    fs={r['fold_id']:r for r in readcsv(inp/'fold_support.csv')}
    groups={};unsupported=[]
    for f in ff:
        if fs[f['fold_id']]['cohort']!='capture_gedi_core_n5':continue
        if not f['support_eligible']:unsupported.append(fs[f['fold_id']]);continue
        train=sorted(f['train_pair_ids']);tag=hashlib.sha256(('\n'.join(train)+'\n').encode()).hexdigest()[:16]
        if tag not in groups:groups[tag]=dict(tag=tag,train_pair_ids=train,test_pair_ids=set(),fold_ids=[],modes=set())
        g=groups[tag];g['test_pair_ids'].update(f['test_pair_ids']);g['fold_ids'].append(f['fold_id']);g['modes'].add(fs[f['fold_id']]['mode'])
        args,sc=transform(data,train);target=f['scaling']
        check(sc['trait_scaling_keys']==target['trait_scaling_keys'] and sc['forest_scaling_landscapes']==target['forest_scaling_landscapes'],'scaler keys')
        for key in ['trait_mean','trait_sd','forest_mean','forest_sd']:check(np.allclose(sc[key],target[key],rtol=1e-12,atol=1e-12),'frozen scaler '+key)
    jobs=[]
    for tag,g in groups.items():
        g['test_pair_ids']=sorted(g['test_pair_ids']);g['modes']=sorted(g['modes']);g['fold_ids'].sort();jobs.append(g)
    jobs.sort(key=lambda g:(0 if 'leave_landscape' in g['modes'] else 1,g['tag']))
    return jobs,unsupported

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input-dir',type=pathlib.Path,required=True);ap.add_argument('--result-dir',type=pathlib.Path,required=True)
    ap.add_argument('--stage',choices=['prior','full','cv','all'],default='all');ap.add_argument('--models',default='0,1,2,3,4')
    ap.add_argument('--cv-mode',choices=['all','landscape','strict'],default='all');a=ap.parse_args()
    out=a.result_dir.resolve();out.mkdir(parents=True,exist_ok=True);(out/'fits').mkdir(exist_ok=True)
    contract=json.loads((HERE/'CONTRACT.json').read_text());ch=sha(HERE/'CONTRACT.json');data=load_inputs(a.input_dir)
    versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,jax=jax.__version__,numpyro=numpyro.__version__,arviz=az.__version__,x64=bool(jax.config.jax_enable_x64))
    dump(out/'runtime.json',versions);emit(event='RUNTIME',**versions)
    if (out/'prior_predictive.json').exists():
        oldprior=json.loads((out/'prior_predictive.json').read_text())
        if oldprior.get('source_code_sha256')!=SOURCE_SHA:
            check(not list((out/'fits').glob('*.json')),'source changed after fits; explicit new version required')
            (out/'prior_predictive.json').replace(out/('prior_predictive_superseded_'+str(int(time.time()))+'.json'))
    if not(out/'prior_predictive.json').exists():prior_predictive(data,out,ch)
    prior=json.loads((out/'prior_predictive.json').read_text());check(prior['contract_sha256']==ch and prior['implementation_checks']['passed'],'prior gate')
    if a.stage=='prior':return
    jobs,unsupported=build_jobs(a.input_dir,data);dump(out/'job_manifest.json',dict(unique_cv_training_sets=len(jobs),jobs=jobs,unsupported_folds=unsupported,contract_sha256=ch))
    samplers={}
    def run(m,job,kind):
        key=kind+'_M'+str(m)+'_'+job['tag'];path=out/'fits'/(key+'.json')
        if path.exists():
            old=json.loads(path.read_text());check(old['contract_sha256']==ch,'changed contract on resume')
            check(old['source_code_sha256']==SOURCE_SHA,'changed source on resume')
            check((out/'fits'/old['posterior_npz']).exists() and sha(out/'fits'/old['posterior_npz'])==old['posterior_npz_sha256'],'posterior missing or changed')
            emit(event='FIT_RESUME',fit_key=key,passed=old['diagnostics']['passed']);return old['diagnostics']['passed']
        args,scale=transform(data,job['train_pair_ids']);testidx=[data['ids'].index(x) for x in job['test_pair_ids']]
        attempts=[];last=None;last_extra=None
        for attempt,config in enumerate(contract['sampling_schedule']):
            cache=(m,attempt)
            if cache not in samplers:
                kernel=NUTS(make_model(m),target_accept_prob=config['target_accept'],max_tree_depth=12,init_strategy=init_to_median(num_samples=15))
                samplers[cache]=MCMC(kernel,num_warmup=config['warmup'],num_samples=config['draws'],num_chains=4,
                    chain_method='vectorized',progress_bar=False,jit_model_args=True)
            mc=samplers[cache];mc.post_warmup_state=None
            sd=seed(key+'|attempt'+str(attempt));emit(event='FIT_START',fit_key=key,attempt=attempt+1,seed=sd,config=config)
            start=time.time();mc.run(jax.random.PRNGKey(sd),*args,extra_fields=('energy','diverging','num_steps','accept_prob'))
            ss={k:np.asarray(v) for k,v in mc.get_samples(group_by_chain=True).items()};ee={k:np.asarray(v) for k,v in mc.get_extra_fields(group_by_chain=True).items()}
            check(all(np.isfinite(v).all() for v in ss.values()),'nonfinite posterior')
            diag=diagnostics(ss,ee);elapsed=time.time()-start
            attempts.append(dict(attempt=attempt+1,seed=sd,config=config,elapsed_seconds=elapsed,diagnostics=diag))
            emit(event='FIT_DIAGNOSTICS',fit_key=key,attempt=attempt+1,seconds=round(elapsed,2),diagnostics=diag)
            last,last_extra=ss,ee
            if diag['passed']:break
        mainnames=[x for x in ['alpha','sigma_landscape','sigma_phylo','sigma_species','beta','gamma','delta','rho'] if x in last]
        saved={k:last[k] for k in mainnames};saved['p']=last['p'][:,:,testidx];saved['eta']=last['eta'][:,:,testidx];saved['test_pair_ids']=np.array(job['test_pair_ids'])
        if kind=='full':saved.update({k:v for k,v in last.items() if k not in ['p','eta']})
        saved.update(energy=last_extra['energy'],diverging=last_extra['diverging'])
        np.savez_compressed(out/'fits'/(key+'.npz'),**saved)
        meta=dict(model='M'+str(m),kind=kind,fit_key=key,state='completed',train_pair_ids=job['train_pair_ids'],test_pair_ids=job['test_pair_ids'],
            fold_ids=job['fold_ids'],modes=job.get('modes',[]),posterior_npz=key+'.npz',main_parameter_names=mainnames,
            diagnostics=diag,attempts=attempts,scaling=scale,contract_sha256=ch,source_code_sha256=SOURCE_SHA,
            posterior_npz_sha256=sha(out/'fits'/(key+'.npz')),
            all_29_latent_species=True,shared_landscape_effect=True,heldout_outcomes_physically_replaced_by_zero=True,
            fresh_warmup=True,versions=versions)
        dump(path,meta);emit(event='FIT_DONE',fit_key=key,passed=diag['passed']);return diag['passed']
    models=[int(x) for x in a.models.split(',')];full=dict(tag='all99',train_pair_ids=data['ids'],test_pair_ids=data['ids'],fold_ids=[],modes=[])
    if a.stage in ['full','all']:
        results=[run(m,full,'full') for m in models]
        if not all(results):emit(event='FULL_DIAGNOSTIC_GATE_FAILED');return
    if a.stage in ['cv','all']:
        for m in models:
            fp=out/'fits'/('full_M'+str(m)+'_all99.json')
            check(fp.exists() and json.loads(fp.read_text())['diagnostics']['passed'],'full gate before CV M'+str(m))
        for job in jobs:
            is_land='leave_landscape' in job['modes']
            if a.cv_mode=='landscape' and not is_land:continue
            if a.cv_mode=='strict' and is_land:continue
            for m in models:run(m,job,'cv')
    emit(event='REQUESTED_STAGE_COMPLETED',stage=a.stage,cv_mode=a.cv_mode)

if __name__=='__main__':main()
