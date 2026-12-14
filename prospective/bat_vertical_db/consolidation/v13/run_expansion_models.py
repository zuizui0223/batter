#!/usr/bin/env python3
"""Frozen four-model diet/trait comparison on the expanded 109-row cohort.

All outcome fits are new. The v10 likelihood, priors, NUTS schedule and
diagnostics are retained; the unchanged indexed K24 is used across 13 forests.
The unused GEDI-availability restriction is removed, with no GEDI imputation.
"""
from __future__ import annotations
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
import argparse, csv, hashlib, importlib.util, json, platform, time
from pathlib import Path
import numpy as np
import scipy
from scipy.special import expit
from scipy.stats import betabinom
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS, init_to_median
from numpyro.infer.util import log_density
import arviz as az

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / 'v10'
SOURCE_SHA = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
TRAITS = ['log_FL', 'log_LD3_FL', 'log_LD5_FL', 'log_AR', 'log_PF']
DIET = ['det_inv', 'det_vend', 'det_vect', 'det_vfish', 'det_vunk',
        'det_scav', 'det_fruit', 'det_nect', 'det_seed', 'det_plantother']
MODELS = {'B': (False, False), 'T': (True, False),
          'D': (False, True), 'TD': (True, True)}

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + '\n')
    tmp.replace(path)

def emit(**obj):
    print(json.dumps(obj, ensure_ascii=False, allow_nan=False), flush=True)

def seed(label):
    return int.from_bytes(hashlib.sha256(('BatV13|' + label).encode()).digest()[:4], 'little') % 2147483647

def readcsv(path):
    with Path(path).open(newline='') as stream:
        return list(csv.DictReader(stream))

def load_base(contract):
    require(sha(BASE / 'run_models.py') == contract['v10_source_code_sha256'], 'v10 producer pin differs')
    require(sha(BASE / 'CONTRACT.json') == contract['v10_contract_sha256'], 'v10 contract pin differs')
    spec = importlib.util.spec_from_file_location('batv13_base', BASE / 'run_models.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def load_data(inp, design):
    inp = Path(inp)
    if not (inp / 'pair_decisions_v09.csv').is_file():
        matches = list(inp.rglob('pair_decisions_v09.csv'))
        require(len(matches) == 1, 'Expected one exact diet input')
        inp = matches[0].parent
    for name, pin in design['input_pins'].items():
        require(Path(name).name == name and sha(inp / name) == pin, 'Input pin differs: ' + name)
    archive_rows = readcsv(inp / 'pair_decisions_v09.csv')
    by_id = {r['pair_id']: r for r in archive_rows}
    require(len(by_id) == len(archive_rows) == 729, 'Original pair universe changed')
    requested = design['numerical_universe']['pair_ids']
    require(requested == sorted(set(requested)) and set(requested) <= set(by_id), 'Expanded roster invalid')
    rows = [by_id[p] for p in requested]
    ids = [r['pair_id'] for r in rows]
    keys = sorted({r['taxon_key'] for r in rows})
    forests = sorted({r['landscape_id'] for r in rows})
    require(len(rows) == len(set(ids)) == 109 and len(keys) == 24 and len(forests) == 13,
            'Expected frozen 109 rows / 24 keys / 13 forests')
    universe = design['numerical_universe']
    require(ids == universe['pair_ids'] and keys == universe['taxon_keys']
            and forests == universe['landscapes']
            and universe['latent_species_count'] == 24 and universe['latent_landscape_count'] == 13,
            'Numerical universe identities differ from frozen design')
    archive = np.load(inp / 'phylogeny_JDF29_verified.npz', allow_pickle=False)
    names = [str(x) for x in archive['names']]
    matrix = np.asarray(archive['cov'], dtype=np.float64)
    require(len(names) == len(set(names)) == 29 and set(keys) <= set(names), 'K29 index differs')
    require(hashlib.sha256(np.asarray(matrix, dtype='<f8').tobytes()).hexdigest() ==
            '0f7718ee2c996f7849101aced9d0e9a7f7a46ab4d7983cc21c223a8a2a266320', 'K29 semantic pin')
    index = [names.index(k) for k in keys]
    K = matrix[np.ix_(index, index)]
    require(np.isfinite(K).all() and np.max(abs(K-K.T)) < 1e-12 and
            np.min(np.linalg.eigvalsh(K)) > 0 and np.allclose(np.diag(K), 1), 'Invalid K24')
    counts = np.array([[float(r['upper_count']), float(r['lower_count'])] for r in rows])
    require(np.isfinite(counts).all() and (counts >= 0).all() and (counts == np.floor(counts)).all(), 'Invalid counts')
    U, L = counts.astype(np.int64).T
    require(((U+L) >= 5).all(), 'Count threshold changed')
    x = np.array([[float(r[t]) for t in TRAITS] for r in rows])
    plant = np.array([float(r['plant_diet_fraction']) for r in rows])
    diet = np.array([[float(r[t]) for t in DIET] for r in rows])
    require(np.isfinite(diet).all() and (diet >= 0).all() and (diet <= 100).all()
            and np.allclose(diet.sum(1), 100, atol=1e-10, rtol=0), 'Invalid diet composition')
    require(np.allclose(plant, diet[:, 6:10].sum(1)/100, atol=1e-12, rtol=0), 'Diet contrast mismatch')
    require(np.isfinite(x).all(), 'Nonfinite trait')
    offset = np.array([float(r['log_effort_offset']) for r in rows])
    require(np.isfinite(offset).all(), 'Invalid effort offset')
    for key in keys:
        ix = [i for i, r in enumerate(rows) if r['taxon_key'] == key]
        require(np.all(x[ix] == x[ix[0]]) and np.all(diet[ix] == diet[ix[0]]), 'Within-key features differ: ' + key)
    return dict(rows=rows, ids=ids, keys=keys, forests=forests, x=x, plant=plant,
                U=U, N=U+L, offset=offset, K=K, chol=np.linalg.cholesky(K),
                si=np.array([keys.index(r['taxon_key']) for r in rows], dtype=np.int32),
                fi=np.array([forests.index(r['landscape_id']) for r in rows], dtype=np.int32))

def transform(data, train_ids):
    require(len(train_ids) == len(set(train_ids)) and set(train_ids) <= set(data['ids']), 'Invalid training roster')
    ix = [data['ids'].index(p) for p in train_ids]
    rows = [data['rows'][i] for i in ix]
    keys = sorted({r['taxon_key'] for r in rows})
    forests = sorted({r['landscape_id'] for r in rows})
    unique = [next(i for i in ix if data['rows'][i]['taxon_key'] == key) for key in keys]
    mean, sd = data['x'][unique].mean(0), data['x'][unique].std(0)
    pm, ps = float(data['plant'][unique].mean()), float(data['plant'][unique].std())
    require((sd > 1e-10).all() and ps > 1e-10, 'Constant training feature')
    mask = np.zeros(len(data['ids']), dtype=bool)
    mask[ix] = True
    scaler = dict(trait_mean=mean.tolist(), trait_sd=sd.tolist(),
                  plant_fraction_mean=pm, plant_fraction_sd=ps,
                  trait_scaling_keys=keys, forest_scaling_landscapes=forests)
    # Test counts AND test totals are physically zero before sampler entry.
    args = ((data['x']-mean)/sd, (data['plant']-pm)/ps, data['offset'],
            np.where(mask, data['N'], 0), np.where(mask, data['U'], 0), mask,
            data['si'], data['fi'], data['chol'])
    return tuple(jnp.asarray(v) for v in args), scaler

def make_model(label, base):
    use_traits, use_diet = MODELS[label]
    def model(X, P, offset, N, U, mask, si, fi, chol):
        alpha = numpyro.sample('alpha', dist.Normal(0, 2))
        sl = numpyro.sample('sigma_landscape', dist.HalfNormal(1))
        zl = numpyro.sample('z_landscape', dist.Normal(0, 1).expand([13]).to_event(1))
        sp = numpyro.sample('sigma_phylo', dist.HalfNormal(1))
        ss = numpyro.sample('sigma_species', dist.HalfNormal(1))
        zp = numpyro.sample('z_phylo', dist.Normal(0, 1).expand([24]).to_event(1))
        zs = numpyro.sample('z_species', dist.Normal(0, 1).expand([24]).to_event(1))
        eta = offset + alpha + sl*zl[fi] + (sp*(chol@zp) + ss*zs)[si]
        if use_traits:
            beta = numpyro.sample('beta', dist.Normal(0, 1).expand([5]).to_event(1))
            eta = eta + X@beta
        if use_diet:
            theta = numpyro.sample('theta_diet', dist.Normal(0, 1))
            eta = eta + theta*P
        rho = numpyro.sample('rho', dist.Beta(1, 4))
        logk = jnp.log1p(-rho) - jnp.log(rho)
        aa = jnp.exp(jax.nn.log_sigmoid(eta) + logk)
        bb = jnp.exp(jax.nn.log_sigmoid(-eta) + logk)
        numpyro.deterministic('eta', eta)
        numpyro.deterministic('p', jax.nn.sigmoid(eta))
        numpyro.factor('obs', jnp.sum(jnp.where(mask, base.beta_binomial_logpmf(U, N, aa, bb), 0.)))
    return model

def validate_jobs(data, design):
    folds = {f['fold_id']: f for f in design['folds']}
    require(len(folds) == len(design['folds']), 'Duplicate folds')
    allowed_modes = {'leave_landscape', 'leave_landscape_and_panel_species',
                     'leave_landscape_and_panel_genera'}
    for fold in folds.values():
        require(type(fold['support_eligible']) is bool, 'Fold support flag is not boolean')
        require(fold['mode'] in allowed_modes, 'Unknown holdout mode')
        require(fold['cohort'] == 'capture_jdf_diet_n5', 'Unexpected cohort')
        require(fold['fold_id'] == '|'.join([fold['cohort'], fold['mode'], fold['test_panel']]),
                'Fold identity differs from its cohort/mode/panel')
    supported = {f['fold_id'] for f in folds.values() if f['support_eligible']}
    require(len({j['tag'] for j in design['jobs']}) == len(design['jobs']), 'Duplicate job tags')
    mapped = []
    for job in design['jobs']:
        train = job['train_pair_ids']
        require(train == sorted(set(train)), 'Noncanonical train IDs')
        require(job['test_pair_ids'] == sorted(set(job['test_pair_ids']))
                and set(job['test_pair_ids']) <= set(data['ids']), 'Noncanonical or unknown test IDs')
        require(job['fold_ids'] == sorted(set(job['fold_ids'])) and bool(job['fold_ids']),
                'Noncanonical or missing fold IDs')
        require(all(fid in folds for fid in job['fold_ids']), 'Job references an unknown fold')
        require(job['modes'] == sorted({folds[fid]['mode'] for fid in job['fold_ids']}),
                'Job modes differ from served folds')
        require(job['tag'] == hashlib.sha256(('\n'.join(train)+'\n').encode()).hexdigest()[:16], 'Training hash differs')
        require(not set(train) & set(job['test_pair_ids']), 'Train/test overlap')
        args, sc = transform(data, train)
        require((np.asarray(args[3])[~np.asarray(args[5])] == 0).all() and
                (np.asarray(args[4])[~np.asarray(args[5])] == 0).all(), 'Outcome masking failed')
        test_union = set()
        for fid in job['fold_ids']:
            f = folds[fid]
            require(f['support_eligible'] and set(f['train_pair_ids']) == set(train), 'Fold/train ownership mismatch')
            target = [r for r in data['rows'] if r['pair_id'] in set(f['test_pair_ids'])]
            require(len({r['taxon_key'] for r in target}) >= 2, 'Test support floor')
            require(len({r['panel_id'] for r in target}) == 1, 'Test is not one focal panel')
            panel = target[0]['panel_id']
            forest = target[0]['landscape_id']
            require(panel == f['test_panel'] and forest == f['held_landscape']
                    and {r['landscape_id'] for r in target} == {forest},
                    'Fold panel/landscape metadata differs from its observations')
            require(set(f['test_pair_ids']) == {r['pair_id'] for r in data['rows'] if r['panel_id'] == panel}, 'Incomplete test panel')
            expected = [r for r in data['rows'] if r['landscape_id'] != forest]
            if f['mode'].endswith('_species'):
                held = {r['taxon_key'] for r in target}
                expected = [r for r in expected if r['taxon_key'] not in held]
            elif f['mode'].endswith('_genera'):
                held = {r['genus'] for r in target}
                expected = [r for r in expected if r['genus'] not in held]
            counts = {p: len({r['taxon_key'] for r in expected if r['panel_id'] == p}) for p in {r['panel_id'] for r in expected}}
            expected = [r for r in expected if counts[r['panel_id']] >= 2]
            require(set(train) == {r['pair_id'] for r in expected}, 'Incorrect whole-panel purge')
            require(len({r['landscape_id'] for r in expected}) >= 5 and len({r['taxon_key'] for r in expected}) >= 8
                    and len({r['genus'] for r in expected}) >= 5, 'Training support floor')
            for name in ['trait_mean', 'trait_sd', 'plant_fraction_mean', 'plant_fraction_sd']:
                require(np.allclose(sc[name], f['scaling'][name], rtol=1e-12, atol=1e-12), 'Frozen scaling differs: ' + name)
            require(sc['trait_scaling_keys'] == f['scaling']['trait_scaling_keys'], 'Scaling key roster differs')
            require(sc['forest_scaling_landscapes'] == f['scaling']['forest_scaling_landscapes'],
                    'Training forest roster differs')
            test_union.update(f['test_pair_ids'])
            mapped.append(fid)
        require(test_union == set(job['test_pair_ids']), 'Union test roster differs')
    require(len(mapped) == len(set(mapped)) and set(mapped) == supported, 'Supported fold ownership incomplete')

def implementation_checks(data, base):
    y = np.array([0, 5, 100, 19]); n = np.array([5, 20, 100, 30])
    p = np.array([.1, .3, .9, .5]); rho = np.array([.1, .2, .05, .4]); k = (1-rho)/rho
    calculated = np.asarray(base.beta_binomial_logpmf(jnp.asarray(y), jnp.asarray(n), jnp.asarray(p*k), jnp.asarray((1-p)*k)))
    err = float(np.max(abs(calculated - betabinom.logpmf(y, n, p*k, (1-p)*k))))
    require(err < 1e-9, 'Beta-binomial log-PMF implementation')
    train = [r['pair_id'] for r in data['rows'] if r['landscape_id'] != 'Amana']
    args, _ = transform(data, train)
    common = dict(alpha=.2, sigma_landscape=.5, z_landscape=jnp.linspace(-.4, .4, 13),
                  sigma_phylo=.6, sigma_species=.3, z_phylo=jnp.linspace(-.2, .2, 24),
                  z_species=jnp.linspace(-.3, .3, 24), rho=.2)
    leakage = {}
    nesting = {}
    for name, (tr, di) in MODELS.items():
        theta = dict(common)
        if tr: theta['beta'] = jnp.zeros(5)
        if di: theta['theta_diet'] = 0.
        aa = list(args); aa[3] = jnp.asarray(data['N']); aa[4] = jnp.asarray(data['U'])
        bb = list(aa); bb[3] = jnp.where(aa[5], aa[3], aa[3]+3)
        bb[4] = jnp.where(aa[5], aa[4], 0)
        la, trace = log_density(make_model(name, base), tuple(aa), {}, theta)
        lb, _ = log_density(make_model(name, base), tuple(bb), {}, theta)
        delta = float(abs(la-lb)); require(delta == 0, 'Held counts/totals affect training density: ' + name)
        leakage[name] = delta
        nesting[name] = np.asarray(trace['eta']['value'])
    nesting_error = max(float(np.max(abs(v-nesting['B']))) for v in nesting.values())
    require(nesting_error == 0, 'Models do not nest at zero added coefficients')
    require(abs(expit(np.log(.25))-.2) < 1e-14, 'Offset orientation')
    return dict(passed=True, max_logpmf_error=err, heldout_count_and_total_logdensity_changes=leakage,
                zero_added_effect_max_eta_difference=nesting_error, effort_offset_orientation=True)

def prior_predictive(data, base, pins):
    args, _ = transform(data, data['ids'])
    X, P = np.asarray(args[0]), np.asarray(args[1])
    rng = np.random.default_rng(20261214)
    draws = 6000
    alpha = rng.normal(0, 2, draws)
    sl, sp, ss = abs(rng.normal(size=(3, draws)))
    zl = rng.normal(size=(draws, 13)); zp = rng.normal(size=(draws, 24)); zs = rng.normal(size=(draws, 24))
    beta = rng.normal(size=(draws, 5)); theta = rng.normal(size=draws)
    rho = rng.beta(1, 4, draws); kappa = (1-rho)/rho
    origin = data['offset'] + alpha[:, None] + (sl[:, None]*zl)[:, data['fi']] + (sp[:, None]*(zp@data['chol'].T)+ss[:, None]*zs)[:, data['si']]
    records = []
    for name, (tr, di) in MODELS.items():
        eta = origin.copy()
        if tr: eta += beta@X.T
        if di: eta += theta[:, None]*P
        p = expit(eta)
        aa = np.exp(-np.logaddexp(0., -eta) + np.log(kappa)[:, None])
        bb = np.exp(-np.logaddexp(0., eta) + np.log(kappa)[:, None])
        q = rng.beta(aa, bb); u = rng.binomial(data['N'], q)
        require(np.isfinite(p).all() and (u >= 0).all() and (u <= data['N']).all(), 'Invalid prior predictive')
        records.append(dict(model=name, draws=draws,
                            probability_quantiles=np.quantile(p, [.005, .025, .5, .975, .995]).tolist(),
                            probability_below_001=float((p < .001).mean()), probability_above_999=float((p > .999).mean()),
                            all_lower_fraction=float((u == 0).mean()), all_upper_fraction=float((u == data['N']).mean()),
                            finite=True))
    return dict(status='PASSED_NUMERICAL_AND_BROAD_PRIOR_SUPPORT', models=records,
                implementation_checks=implementation_checks(data, base), **pins,
                prior_amended=False, observed_upper_counts_used_for_prior_tuning=False,
                assessment='Broad prior support retained from v10; not empirical calibration.', seed=20261214)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--design-manifest', type=Path, default=HERE/'design_manifest.json')
    ap.add_argument('--result-dir', type=Path, required=True)
    ap.add_argument('--stage', choices=['prior', 'full', 'cv', 'all'], default='all')
    ap.add_argument('--models', default='B,T,D,TD')
    ap.add_argument('--shard', type=int, default=0)
    ap.add_argument('--shards', type=int, default=1)
    ap.add_argument('--full-prerequisite-dir', type=Path)
    a = ap.parse_args()
    require(0 <= a.shard < a.shards, 'Invalid shard')
    contract = json.loads((HERE/'CONTRACT.json').read_text())
    require(sha(Path(__file__)) == contract['source_code_sha256'], 'Frozen v13 model implementation changed')
    require(sha(a.design_manifest) == contract['design_manifest_sha256'], 'Frozen v13 design changed')
    design = json.loads(a.design_manifest.read_text())
    base = load_base(contract)
    data = load_data(a.input_dir, design)
    validate_jobs(data, design)
    pins = dict(source_code_sha256=SOURCE_SHA, contract_sha256=sha(HERE/'CONTRACT.json'),
                design_manifest_sha256=sha(a.design_manifest))
    versions = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    jax=jax.__version__, numpyro=numpyro.__version__, arviz=az.__version__, x64=bool(jax.config.jax_enable_x64))
    require(all(versions[k] == v for k, v in contract['runtime_versions'].items()), 'Frozen runtime differs')
    out = a.result_dir.resolve(); (out/'fits').mkdir(parents=True, exist_ok=True)
    prior_path = out/'prior_predictive.json'
    if prior_path.exists():
        old = json.loads(prior_path.read_text())
        require(all(old[k] == v for k, v in pins.items()), 'Prior provenance differs on resume')
        require(old['implementation_checks']['passed'], 'Prior numerical gate failed')
    else:
        prior = prior_predictive(data, base, pins); dump(prior_path, prior)
        emit(event='PRIOR_COMPLETE', status=prior['status'], implementation_checks=prior['implementation_checks'])
    dump(out/'runtime.json', versions)
    if a.stage == 'prior': return
    selected_models = a.models.split(',')
    require(len(selected_models) == len(set(selected_models)) and set(selected_models) <= set(MODELS), 'Invalid models')
    jobs = sorted(design['jobs'], key=lambda j: j['tag'])
    selected = [job for i, job in enumerate(jobs) if i % a.shards == a.shard]
    keys = ([f'full_{m}_all109' for m in selected_models] if a.stage in ['full', 'all'] else [])
    if a.stage in ['cv', 'all']: keys += [f"cv_{m}_{j['tag']}" for j in selected for m in selected_models]
    receipt = dict(status='RUNNING', selected_fit_keys=keys, stage=a.stage, models=selected_models,
                   shard=a.shard, shards=a.shards, completed_fit_keys=[], versions=versions, **pins)
    receipt_path = out/'execution_receipt.json'
    if receipt_path.exists():
        old = json.loads(receipt_path.read_text())
        require(all(old[k] == receipt[k] for k in ['selected_fit_keys', 'stage', 'models', 'shard', 'shards', *pins]), 'Execution ownership changed')
    require({p.stem for p in (out/'fits').glob('*.json')} <= set(keys), 'Unexpected result owner')
    dump(receipt_path, receipt)
    dump(out/'job_manifest.json', dict(jobs=selected, selected_fit_keys=keys, **pins))
    samplers = {}
    def run(label, job, kind):
        key = f"{kind}_{label}_{job['tag']}"
        meta_path = out/'fits'/(key+'.json')
        if meta_path.exists():
            old = json.loads(meta_path.read_text())
            require(all(old[k] == v for k, v in pins.items()), 'Fit provenance changed')
            require(old['state'] == 'completed' and old['kind'] == kind and old['model'] == label
                    and old['fit_key'] == key, 'Fit identity differs on resume')
            require(type(old['diagnostics']['passed']) is bool, 'Fit diagnostic flag is not boolean')
            require(old['posterior_npz'] == key+'.npz', 'Unexpected posterior metadata path')
            require(old['train_pair_ids'] == job['train_pair_ids'] and old['test_pair_ids'] == job['test_pair_ids'], 'Fit membership changed')
            require(old['fold_ids'] == job['fold_ids'] and old['modes'] == job.get('modes', []),
                    'Fit fold metadata differs on resume')
            require(sha(meta_path.with_suffix('.npz')) == old['posterior_npz_sha256'], 'Posterior changed')
            emit(event='FIT_RESUME', fit_key=key, passed=old['diagnostics']['passed'])
            return old
        args, scale = transform(data, job['train_pair_ids'])
        test_ix = [data['ids'].index(p) for p in job['test_pair_ids']]
        attempts = []
        for attempt, config in enumerate(contract['sampling_schedule']):
            cache = (label, attempt)
            if cache not in samplers:
                kernel = NUTS(make_model(label, base), target_accept_prob=config['target_accept'], max_tree_depth=12,
                              init_strategy=init_to_median(num_samples=15))
                samplers[cache] = MCMC(kernel, num_warmup=config['warmup'], num_samples=config['draws'], num_chains=4,
                                       chain_method='vectorized', progress_bar=False, jit_model_args=True)
            mc = samplers[cache]; mc.post_warmup_state = None
            sd = seed(key+'|attempt'+str(attempt))
            emit(event='FIT_START', fit_key=key, attempt=attempt+1, seed=sd, config=config)
            start = time.monotonic()
            mc.run(jax.random.PRNGKey(sd), *args, extra_fields=('energy', 'diverging', 'num_steps', 'accept_prob'))
            samples = {k: np.asarray(v) for k, v in mc.get_samples(group_by_chain=True).items()}
            extras = {k: np.asarray(v) for k, v in mc.get_extra_fields(group_by_chain=True).items()}
            require(all(np.isfinite(v).all() for v in samples.values()), 'Nonfinite posterior')
            diag = base.diagnostics(samples, extras)
            attempts.append(dict(attempt=attempt+1, seed=sd, config=config,
                                 elapsed_seconds=time.monotonic()-start, diagnostics=diag))
            dump(out/'attempts'/(key+f'_attempt{attempt+1}.json'), attempts[-1])
            emit(event='FIT_DIAGNOSTICS', fit_key=key, attempt=attempt+1,
                 seconds=round(attempts[-1]['elapsed_seconds'], 2), diagnostics=diag)
            if diag['passed']: break
        # Keep latent effects in every fit for independent reconstruction of eta.
        saved = dict(samples)
        saved['eta'] = samples['eta'][:, :, test_ix]
        saved['p'] = samples['p'][:, :, test_ix]
        saved['test_pair_ids'] = np.array(job['test_pair_ids'])
        saved.update({k: extras[k] for k in ['energy', 'diverging', 'num_steps', 'accept_prob']})
        posterior_path = meta_path.with_suffix('.npz')
        np.savez_compressed(posterior_path, **saved)
        main_names = [n for n in ['alpha', 'sigma_landscape', 'sigma_phylo', 'sigma_species', 'beta', 'theta_diet', 'rho'] if n in samples]
        meta = dict(state='completed', model=label, kind=kind, fit_key=key,
                    train_pair_ids=job['train_pair_ids'], test_pair_ids=job['test_pair_ids'],
                    fold_ids=job['fold_ids'], modes=job.get('modes', []),
                    posterior_npz=posterior_path.name, posterior_npz_sha256=sha(posterior_path),
                    diagnostics=diag, attempts=attempts, scaling=scale, main_parameter_names=main_names,
                    taxon_keys=data['keys'], landscapes=data['forests'], all_24_latent_species=True,
                    shared_landscape_effect=True, heldout_outcomes_physically_replaced_by_zero=True,
                    fresh_warmup=True, all_latent_effects_saved=True, versions=versions, **pins)
        dump(meta_path, meta)
        emit(event='FIT_DONE', fit_key=key, passed=diag['passed'])
        return meta
    if a.stage in ['full', 'all']:
        full = dict(tag='all109', train_pair_ids=data['ids'], test_pair_ids=data['ids'], fold_ids=[], modes=[])
        for label in selected_models:
            meta = run(label, full, 'full')
            receipt['completed_fit_keys'].append(meta['fit_key']); dump(receipt_path, receipt)
    if a.stage in ['cv', 'all']:
        prereq = a.full_prerequisite_dir or out/'fits'
        for label in MODELS:
            path = prereq/f'full_{label}_all109.json'
            require(path.exists(), 'All four full fits required before CV: '+label)
            meta = json.loads(path.read_text())
            key = f'full_{label}_all109'
            require(meta['state'] == 'completed' and meta['kind'] == 'full' and meta['model'] == label
                    and meta['fit_key'] == key, 'Full prerequisite identity differs: '+label)
            require(meta['train_pair_ids'] == data['ids'] and meta['test_pair_ids'] == data['ids']
                    and meta['fold_ids'] == [] and meta['modes'] == [], 'Full prerequisite roster differs: '+label)
            require(meta['taxon_keys'] == data['keys'] and meta['landscapes'] == data['forests'],
                    'Full prerequisite index differs: '+label)
            require(meta['posterior_npz'] == key+'.npz' and len(meta['posterior_npz_sha256']) == 64,
                    'Full prerequisite posterior reference differs: '+label)
            require(type(meta['diagnostics']['passed']) is bool and meta['diagnostics']['passed']
                    and all(meta[k] == v for k, v in pins.items()), 'Full diagnostic/provenance gate: '+label)
            # CI may receive authentic pinned metadata only. If local posterior
            # bytes are also present, verify the exact file without using it as
            # an initialization or as a substitute for a new CV fit.
            posterior = path.with_suffix('.npz')
            if posterior.exists():
                require(sha(posterior) == meta['posterior_npz_sha256'], 'Full prerequisite posterior changed: '+label)
        for job in selected:
            for label in selected_models:
                meta = run(label, job, 'cv')
                receipt['completed_fit_keys'].append(meta['fit_key']); dump(receipt_path, receipt)
    all_meta = [json.loads((out/'fits'/(key+'.json')).read_text()) for key in keys]
    receipt['all_diagnostics_passed'] = all(m['diagnostics']['passed'] for m in all_meta)
    receipt['status'] = 'COMPLETE_ALL_DIAGNOSTICS_PASSED' if receipt['all_diagnostics_passed'] else 'COMPLETE_WITH_DIAGNOSTIC_FAILURES'
    receipt['completed_fit_keys'] = keys
    receipt['failed_fit_keys'] = [m['fit_key'] for m in all_meta if not m['diagnostics']['passed']]
    dump(receipt_path, receipt)
    emit(event='REQUESTED_STAGE_COMPLETED', status=receipt['status'], fits=len(keys))

if __name__ == '__main__':
    main()
