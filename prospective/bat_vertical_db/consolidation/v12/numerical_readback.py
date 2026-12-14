#!/usr/bin/env python3
"""Independently verify all v12 fits, latent predictors, and released scores.

No producer or scoring module is imported. This script reconstructs predictors
from saved latent effects, uses scipy.stats.betabinom for the observed-count
predictive density, and checks aggregation with explicit observation weights.
ArviZ diagnostics are recomputed from saved latent draws and reconstructed eta
for all 91 rows, including rows not retained in a CV posterior's eta array.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path

import arviz as az
import numpy as np
import scipy
from scipy.special import expit, logsumexp
from scipy.stats import betabinom, rankdata

HERE = Path(__file__).resolve().parent
MODELS = ('B', 'T', 'D', 'TD')
MODES = ('leave_landscape', 'leave_landscape_and_panel_species',
         'leave_landscape_and_panel_genera')
TRAITS = ('log_FL', 'log_LD3_FL', 'log_LD5_FL', 'log_AR', 'log_PF')
CONTRASTS = (('diet_beyond_traits', 'T', 'TD', 'primary'),
             ('traits_beyond_diet', 'D', 'TD', 'primary'),
             ('traits_without_diet', 'B', 'T', 'secondary'),
             ('diet_without_traits', 'B', 'D', 'secondary'))
EXACT_METRICS = ('log_predictive_density', 'absolute_fraction_error',
                 'signed_fraction_error', 'observed_fraction', 'predicted_mean_fraction')
ALL_METRICS = (*EXACT_METRICS, 'covered_90', 'covered_95')
TOL = 1e-9


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def read_csv(path):
    with Path(path).open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False,
                                    allow_nan=False) + '\n', encoding='utf-8')


def write_csv(path, rows):
    with Path(path).open('w', newline='', encoding='utf-8') as stream:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def keyed(rows, fields, label):
    result = {tuple(row[f] for f in fields): row for row in rows}
    require(len(result) == len(rows), 'Duplicate keys: ' + label)
    return result


def near(a, b, label, tolerance=TOL):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(),
            'Invalid comparison: ' + label)
    error = float(np.max(np.abs(a-b))) if a.size else 0.
    require(error <= tolerance, label + ': maximum absolute difference ' + str(error))
    return error


def scale(rows, ids):
    chosen = [rows[p] for p in ids]
    unique = {r['taxon_key']: r for r in chosen}
    keys = sorted(unique)
    require(keys, 'Cannot scale an empty training set')
    features = [[float(unique[k][t]) for t in (*TRAITS, 'plant_diet_fraction')] for k in keys]
    columns = list(zip(*features))
    means = [math.fsum(x)/len(x) for x in columns]
    sds = [math.sqrt(math.fsum((v-m)**2 for v in x)/len(x)) for x, m in zip(columns, means)]
    require(min(sds) > 1e-10, 'Constant training predictor')
    return dict(trait_mean=means[:5], trait_sd=sds[:5],
                plant_fraction_mean=means[5], plant_fraction_sd=sds[5],
                trait_scaling_keys=keys,
                forest_scaling_landscapes=sorted({r['landscape_id'] for r in chosen}))


def check_scale(actual, expected, label):
    for field in ('trait_scaling_keys', 'forest_scaling_landscapes'):
        require(actual[field] == expected[field], label + ': ' + field)
    errors = [near(actual[f], expected[f], label + ': ' + f, 1e-12)
              for f in ('trait_mean', 'trait_sd', 'plant_fraction_mean', 'plant_fraction_sd')]
    return max(errors)


def context(args):
    design = read_json(args.design_manifest)
    contract = read_json(args.contract)
    require(sha(args.design_manifest) == contract['design_manifest_sha256'], 'Frozen design hash')
    require(sha(HERE/'run_diet_models.py') == contract['source_code_sha256'], 'Frozen producer hash')
    require(design['models'] == list(MODELS), 'Four-model list')
    require([(c['name'], c['previous_model'], c['added_model'], c['role']) for c in design['contrasts']]
            == list(CONTRASTS), 'Prespecified comparisons')
    inp = args.input_dir
    original = (inp/'phylogeny_JDF29_verified.npz').exists()
    pins = design['input_pins'] if original else design['output_pins']
    for name, digest in pins.items():
        require(Path(name).name == name and sha(inp/name) == digest, 'Input pin: ' + name)
    rows_list = read_csv(inp/'capture_gedi_diet_n5.csv')
    rows = {r['pair_id']: r for r in rows_list}
    ids = [r['pair_id'] for r in rows_list]
    keys = sorted({r['taxon_key'] for r in rows_list})
    forests = sorted({r['landscape_id'] for r in rows_list})
    require(len(rows) == len(ids) == 91 and len(keys) == 24 and len(forests) == 9, 'Numerical universe')
    require(ids == design['numerical_universe']['pair_ids'] and keys == design['numerical_universe']['taxon_keys']
            and forests == design['numerical_universe']['landscapes'], 'Explicit source indices')
    for r in rows_list:
        for name in ('lower_count', 'upper_count'):
            val = float(r[name])
            require(math.isfinite(val) and val >= 0 and val.is_integer(), 'Recorded integer count')
            r[name] = int(val)
        require(r['lower_count']+r['upper_count'] == float(r['count_total']) >= 5, 'Recorded total')
        near(float(r['log_effort_offset']), math.log(float(r['effort_ratio'])), 'Effort offset', 1e-12)
    matrix_path = inp/('phylogeny_JDF29_verified.npz' if original else 'phylogeny_JDF24_verified.npz')
    with np.load(matrix_path, allow_pickle=False) as archive:
        names = archive['names'].astype(str).tolist()
        require(len(names) == len(set(names)) and set(keys) <= set(names), 'Covariance index')
        ii = [names.index(k) for k in keys]
        cov = np.asarray(archive['cov'], dtype=float)[np.ix_(ii, ii)]
    require(hashlib.sha256(np.asarray(cov, dtype='<f8').tobytes()).hexdigest()
            == design['covariance']['subset_semantic_sha256'], 'K24 semantic hash')
    require(np.max(abs(cov-cov.T)) < 1e-12 and np.linalg.eigvalsh(cov).min() > 0, 'Valid K24')
    folds = {f['fold_id']: f for f in design['folds']}
    require(len(folds) == 33 and len(folds) == len(design['folds']), 'Complete canonical fold set')
    for fid, f in folds.items():
        test = [r for r in rows_list if r['panel_id'] == f['test_panel']]
        require({r['pair_id'] for r in test} == set(f['test_pair_ids']), 'Entire focal panel: '+fid)
        require({r['landscape_id'] for r in test} == {f['held_landscape']}, 'Held landscape: '+fid)
        remaining = [r for r in rows_list if r['landscape_id'] != f['held_landscape']]
        if f['mode'] != 'leave_landscape':
            field = 'taxon_key' if f['mode'].endswith('_species') else 'genus'
            excluded = {r[field] for r in test}
            remaining = [r for r in remaining if r[field] not in excluded]
        panel_keys = collections.defaultdict(set)
        for r in remaining:
            panel_keys[r['panel_id']].add(r['taxon_key'])
        remaining = [r for r in remaining if len(panel_keys[r['panel_id']]) >= 2]
        require({r['pair_id'] for r in remaining} == set(f['train_pair_ids']), 'Exact exclusion: '+fid)
        support = (len({r['taxon_key'] for r in test}) >= 2 and
                   len({r['landscape_id'] for r in remaining}) >= 5 and
                   len({r['taxon_key'] for r in remaining}) >= 8 and
                   len({r['genus'] for r in remaining}) >= 5)
        require(type(f['support_eligible']) is bool and f['support_eligible'] == support,
                'Fixed support floor: '+fid)
        if remaining:
            check_scale(f['scaling'], scale(rows, f['train_pair_ids']), fid)
        else:
            require(f['scaling'] is None and not support, 'Empty unsupported scaling')
    specs, owner = {}, {}
    for job in design['jobs']:
        tag = hashlib.sha256(('\n'.join(sorted(job['train_pair_ids']))+'\n').encode()).hexdigest()[:16]
        require(tag == job['tag'], 'Canonical training hash')
        require(set(job['test_pair_ids']) == {p for fid in job['fold_ids'] for p in folds[fid]['test_pair_ids']},
                'Union of test panels')
        for fid in job['fold_ids']:
            require(fid not in owner and folds[fid]['support_eligible'], 'Unique supported fold owner')
            require(set(job['train_pair_ids']) == set(folds[fid]['train_pair_ids']), 'Job train roster')
            owner[fid] = tag
        for model in MODELS:
            specs[f'cv_{model}_{tag}'] = dict(job, kind='cv', model=model)
    require(set(owner) == {f for f in folds if folds[f]['support_eligible']}, 'No missing eligible fold')
    for model in MODELS:
        specs[f'full_{model}_all91'] = dict(kind='full', model=model, train_pair_ids=ids,
                                          test_pair_ids=ids, fold_ids=[], modes=[])
    require(len(specs) == 104 and len(owner) == 28, '104 fits / 28 supported folds')
    return dict(rows=rows, rows_list=rows_list, ids=ids, keys=keys, forests=forests, folds=folds,
                specs=specs, owner=owner, design=design, contract=contract, chol=np.linalg.cholesky(cov),
                pins=dict(source_code_sha256=contract['source_code_sha256'],
                          contract_sha256=sha(args.contract), design_manifest_sha256=sha(args.design_manifest)))


def diagnose(arrays, eta, metadata, reconstructed_test_eta):
    parameters = {name: arrays[name] for name in ('alpha', 'sigma_landscape', 'z_landscape',
                  'sigma_phylo', 'sigma_species', 'z_phylo', 'z_species', 'rho')}
    for name in ('beta', 'theta_diet'):
        if name in arrays:
            parameters[name] = arrays[name]
    posterior = az.from_dict(posterior=parameters,
                            sample_stats={'energy': arrays['energy'], 'diverging': arrays['diverging']})
    rank = az.rhat(posterior, method='rank')
    bulk, tail = az.ess(posterior, method='bulk'), az.ess(posterior, method='tail')
    predictive = az.from_dict(posterior={'eta': eta})
    result = dict(max_rhat=max(float(rank[k].max()) for k in rank),
                  min_bulk_ess=min(float(bulk[k].min()) for k in bulk),
                  min_tail_ess=min(float(tail[k].min()) for k in tail),
                  predictive_max_rhat=float(az.rhat(predictive, method='rank')['eta'].max()),
                  predictive_min_bulk_ess=float(az.ess(predictive, method='bulk')['eta'].min()),
                  predictive_min_tail_ess=float(az.ess(predictive, method='tail')['eta'].min()),
                  bfmi_by_chain=np.asarray(az.bfmi(posterior)).tolist(),
                  divergences=int(arrays['diverging'].sum()),
                  max_treedepth_count=int((arrays['num_steps'] >= 4095).sum()),
                  mean_accept_prob=float(arrays['accept_prob'].mean()))
    diagnostic_differences = {}
    for field, value in result.items():
        a, b = np.asarray(value, dtype=float), np.asarray(metadata[field], dtype=float)
        require(np.isfinite(a).all() and np.isfinite(b).all(), 'Nonfinite diagnostic: '+field)
        diagnostic_differences[field] = float(np.max(abs(a-b)))
        # The rank-normalized folded Rhat is discontinuous at the two
        # median-adjacent folded values. Algebraically equivalent eta can
        # differ at 1e-15 and break this central tie. Check scientific gates
        # independently, and retain this difference instead of demanding
        # false byte-equivalence of a rank statistic.
        if field != 'predictive_max_rhat':
            require(np.allclose(a, b, rtol=2e-7, atol=2e-7),
                    'Recomputed diagnostic differs: '+field)
    require(max(metadata['max_rhat'], metadata['predictive_max_rhat']) < 1.01
            and min(metadata['min_bulk_ess'], metadata['predictive_min_bulk_ess'], metadata['min_tail_ess'],
                    metadata['predictive_min_tail_ess']) >= 400
            and min(metadata['bfmi_by_chain']) >= .3 and metadata['divergences'] == 0,
            'Recorded scientific diagnostic gates')
    require(max(result['max_rhat'], result['predictive_max_rhat']) < 1.01, 'Recomputed Rhat gate')
    require(min(result['min_bulk_ess'], result['predictive_min_bulk_ess'], result['min_tail_ess'],
                result['predictive_min_tail_ess']) >= 400, 'Recomputed ESS gate')
    require(min(result['bfmi_by_chain']) >= .3 and result['divergences'] == 0, 'Recomputed BFMI/divergence gate')
    saved_idata = az.from_dict(posterior={'eta': arrays['eta']})
    saved = dict(max_rhat=float(az.rhat(saved_idata, method='rank')['eta'].max()),
                 min_bulk_ess=float(az.ess(saved_idata, method='bulk')['eta'].min()),
                 min_tail_ess=float(az.ess(saved_idata, method='tail')['eta'].min()))
    require(saved['max_rhat'] < 1.01 and min(saved['min_bulk_ess'], saved['min_tail_ess']) >= 400,
            'Saved prediction array scientific diagnostic gates')
    before = arrays['eta'].reshape(-1, arrays['eta'].shape[-1])
    after = reconstructed_test_eta.reshape(before.shape)
    raw_before, raw_after = rankdata(before, axis=0), rankdata(after, axis=0)
    raw_changes = np.count_nonzero(raw_before != raw_after, axis=0)
    require(raw_changes.sum() == 0, 'Predictor reconstruction changes nonfolded ranks')
    folded_before = abs(before-np.median(before, axis=0))
    folded_after = abs(after-np.median(after, axis=0))
    folded_change_mask = rankdata(folded_before, axis=0) != rankdata(folded_after, axis=0)
    folded_changes = folded_change_mask.sum(axis=0)
    central_checks = []
    for column in np.flatnonzero(folded_changes):
        changed = folded_change_mask[:, column]
        # Only the median-adjacent central tie is allowed to explain this
        # equality discrepancy; different raw ranks or noncentral changes
        # remain failures requiring diagnosis.
        precision = 4*max(float(np.max(abs(folded_before[:, column]-folded_after[:, column]))), np.finfo(float).eps)
        old_gap = float(np.max(folded_before[changed, column])-folded_before[:, column].min())
        new_gap = float(np.max(folded_after[changed, column])-folded_after[:, column].min())
        require(max(old_gap, new_gap) <= precision, 'Folded-rank change is not a central roundoff tie')
        central_checks.append(dict(test_column=int(column), changed_folded_ranks=int(folded_changes[column]),
                                   central_gap_before=old_gap, central_gap_after=new_gap,
                                   measured_roundoff_bound=precision))
    result['saved_prediction_diagnostics'] = saved
    result['recorded_diagnostic_absolute_differences'] = diagnostic_differences
    result['rank_roundoff_audit'] = dict(nonfolded_rank_changes=int(raw_changes.sum()),
                                       folded_rank_changes=int(folded_changes.sum()),
                                       columns_with_central_tie_changes=int(np.count_nonzero(folded_changes)),
                                       central_tie_checks=central_checks,
                                       scientific_thresholds_unchanged=True)
    result['passed'] = True
    return result


def replay_fit(key, spec, ctx, directory):
    path = directory/'fits'/(key+'.json')
    meta = read_json(path)
    require(meta['state'] == 'completed' and meta['fit_key'] == key and meta['kind'] == spec['kind']
            and meta['model'] == spec['model'], 'Fit identity: '+key)
    for field, pin in ctx['pins'].items():
        require(meta[field] == pin, 'Fit provenance: '+key+'/'+field)
    for field, value in ctx['contract']['runtime_versions'].items():
        require(meta['versions'][field] == value, 'Frozen numerical runtime: '+field)
    require('.'.join(meta['versions']['python'].split('.')[:2]) == ctx['contract']['python_major_minor'],
            'Frozen Python major/minor')
    for field in ('train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes'):
        require(meta[field] == spec[field], 'Fit membership: '+key+'/'+field)
    require(meta['taxon_keys'] == ctx['keys'] and meta['landscapes'] == ctx['forests'], 'Posterior indices')
    for flag in ('all_24_latent_species', 'shared_landscape_effect', 'heldout_outcomes_physically_replaced_by_zero',
                 'fresh_warmup', 'all_latent_effects_saved'):
        require(meta[flag] is True, 'Computational provenance flag: '+flag)
    schedule = ctx['contract']['sampling_schedule']
    require(1 <= len(meta['attempts']) <= len(schedule), 'Attempt count')
    for i, attempt in enumerate(meta['attempts']):
        expected_seed = int.from_bytes(hashlib.sha256(('BatV12|'+key+'|attempt'+str(i)).encode()).digest()[:4], 'little') % 2147483647
        require(attempt['attempt'] == i+1 and attempt['config'] == schedule[i] and attempt['seed'] == expected_seed,
                'Fixed sampling/seed')
        if i+1 < len(meta['attempts']):
            require(attempt['diagnostics']['passed'] is False, 'Successful trial was repeated')
    require(meta['diagnostics'] == meta['attempts'][-1]['diagnostics'] and meta['diagnostics']['passed'] is True,
            'Final diagnostic gate')
    npz = path.with_suffix('.npz')
    require(meta['posterior_npz'] == npz.name and sha(npz) == meta['posterior_npz_sha256'], 'Posterior bytes')
    with np.load(npz, allow_pickle=False) as archive:
        a = {n: archive[n] for n in archive.files}
    require(a['test_pair_ids'].astype(str).tolist() == meta['test_pair_ids'], 'Saved test order')
    shape = (4, schedule[len(meta['attempts'])-1]['draws'])
    dimensions = dict(alpha=shape, sigma_landscape=shape, sigma_phylo=shape, sigma_species=shape,
                      rho=shape, z_landscape=(*shape, 9), z_phylo=(*shape, 24), z_species=(*shape, 24),
                      eta=(*shape, len(spec['test_pair_ids'])), p=(*shape, len(spec['test_pair_ids'])),
                      energy=shape, diverging=shape, num_steps=shape, accept_prob=shape)
    for name, size in dimensions.items():
        require(name in a and a[name].shape == size and np.isfinite(a[name]).all(), 'Posterior dimensions: '+name)
        if name not in ('diverging', 'num_steps'):
            require(a[name].dtype == np.dtype('float64'), 'Float64 posterior: '+name)
    require(((a['rho'] > 0) & (a['rho'] < 1)).all(), 'rho support')
    for name in ('sigma_landscape', 'sigma_phylo', 'sigma_species'):
        require((a[name] > 0).all(), 'Positive scale')
    scaler = scale(ctx['rows'], spec['train_pair_ids'])
    scale_error = check_scale(meta['scaling'], scaler, key)
    allrows = ctx['rows_list']
    species = np.array([ctx['keys'].index(r['taxon_key']) for r in allrows])
    forest = np.array([ctx['forests'].index(r['landscape_id']) for r in allrows])
    eta = np.array([float(r['log_effort_offset']) for r in allrows])[None, None, :] + a['alpha'][..., None]
    eta = eta + a['sigma_landscape'][..., None] * a['z_landscape'][..., forest]
    correlated = np.einsum('ij,cdj->cdi', ctx['chol'], a['z_phylo'])
    effects = a['sigma_phylo'][..., None] * correlated + a['sigma_species'][..., None] * a['z_species']
    eta = eta + effects[..., species]
    if spec['model'] in ('T', 'TD'):
        require(a['beta'].shape == (*shape, 5) and a['beta'].dtype == np.dtype('float64')
                and np.isfinite(a['beta']).all(), 'Five trait coefficients')
        features = np.array([[float(r[t]) for t in TRAITS] for r in allrows])
        x = (features-np.asarray(scaler['trait_mean']))/np.asarray(scaler['trait_sd'])
        eta += np.einsum('ni,cdi->cdn', x, a['beta'])
    else:
        require('beta' not in a, 'Unplanned trait parameter')
    if spec['model'] in ('D', 'TD'):
        require(a['theta_diet'].shape == shape and a['theta_diet'].dtype == np.dtype('float64')
                and np.isfinite(a['theta_diet']).all(), 'Diet coefficient')
        plant = np.array([float(r['plant_diet_fraction']) for r in allrows])
        plant = (plant-scaler['plant_fraction_mean'])/scaler['plant_fraction_sd']
        eta += a['theta_diet'][..., None]*plant
    else:
        require('theta_diet' not in a, 'Unplanned diet parameter')
    test_index = [ctx['ids'].index(p) for p in spec['test_pair_ids']]
    eta_error = near(eta[..., test_index], a['eta'], key+': reconstructed eta')
    p_error = near(expit(eta[..., test_index]), a['p'], key+': probability', 1e-12)
    recomputed_diagnostics = diagnose(a, eta, meta['diagnostics'], eta[..., test_index])
    y = np.array([ctx['rows'][p]['upper_count'] for p in spec['test_pair_ids']])
    n = y+np.array([ctx['rows'][p]['lower_count'] for p in spec['test_pair_ids']])
    target_eta = eta[..., test_index]
    log_kappa = (np.log1p(-a['rho'])-np.log(a['rho']))[..., None]
    concentration_a = np.exp(log_kappa-np.logaddexp(0., -target_eta))
    concentration_b = np.exp(log_kappa-np.logaddexp(0., target_eta))
    likelihood = betabinom.logpmf(y, n, concentration_a, concentration_b)
    require(np.isfinite(likelihood).all(), 'Finite independent beta-binomial log density')
    score = logsumexp(likelihood, axis=(0, 1))-math.log(np.prod(shape))
    means = expit(target_eta).mean(axis=(0, 1))
    output = {}
    for i, pid in enumerate(spec['test_pair_ids']):
        observed = y[i]/n[i]
        output[pid] = dict(log_predictive_density=float(score[i]), predicted_mean_fraction=float(means[i]),
                           observed_fraction=float(observed), absolute_fraction_error=float(abs(means[i]-observed)),
                           signed_fraction_error=float(means[i]-observed), upper_count=int(y[i]),
                           lower_count=int(n[i]-y[i]), total_count=int(n[i]), posterior_draws=int(np.prod(shape)))
    parameters = []
    if spec['kind'] == 'full':
        components = [(name, a[name]) for name in ('alpha', 'sigma_landscape', 'sigma_phylo', 'sigma_species', 'rho')]
        if 'beta' in a:
            components += [('beta['+t+']', a['beta'][..., i]) for i, t in enumerate(TRAITS)]
        if 'theta_diet' in a:
            components.append(('theta_diet', a['theta_diet']))
        for name, values in components:
            q = np.quantile(values, [.025, .05, .5, .95, .975])
            parameters.append(dict(model=spec['model'], parameter=name, mean=float(values.mean()), median=float(q[2]),
                                   lower_95=float(q[0]), upper_95=float(q[4]), lower_90=float(q[1]), upper_90=float(q[3]),
                                   posterior_probability_positive=float((values > 0).mean())))
    receipt = dict(fit_key=key, model=spec['model'], kind=spec['kind'],
                   metadata_sha256=sha(path), posterior_sha256=sha(npz), attempts=len(meta['attempts']),
                   train_rows=len(spec['train_pair_ids']), test_rows=len(spec['test_pair_ids']),
                   eta_max_abs_error=eta_error, p_max_abs_error=p_error, scaling_max_abs_error=scale_error,
                   diagnostics_recomputed=True, diagnostics=recomputed_diagnostics)
    return output, parameters, receipt


def bootstrap_stats(values, label):
    values = np.asarray(values, dtype=float)
    full_label = 'paired_landscape_bootstrap:'+label
    word = int.from_bytes(hashlib.sha256(full_label.encode()).digest()[:8], 'little')
    rng = np.random.default_rng(np.random.SeedSequence([20261214, word]))
    # The independent implementation samples indices, not the scorer's values.
    indices = rng.choice(len(values), size=(10000, len(values)), replace=True)
    replicate = values[indices].mean(axis=1)
    interval = np.quantile(replicate, [.025, .975])
    deleted = np.array([np.delete(values, i).mean() for i in range(len(values))])
    return dict(mean=float(values.mean()), positive_landscapes=int((values > 0).sum()),
                negative_landscapes=int((values < 0).sum()), zero_landscapes=int((values == 0).sum()),
                landscapes=len(values), bootstrap_replicates=10000,
                descriptive_paired_bootstrap_lower_95=float(interval[0]),
                descriptive_paired_bootstrap_upper_95=float(interval[1]),
                delete_one_landscape_mean_min=float(deleted.min()),
                delete_one_landscape_mean_max=float(deleted.max()))


def verify_outputs(ctx, all_scores, parameter_rows, readback):
    summary = read_json(readback/'summary.json')
    execution = read_json(readback/'execution_completeness.json')
    require(summary['status'] == 'COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV'
            and execution['status'] == 'COMPLETE_ALL_DIAGNOSTICS_PASSED', 'Completed release required')
    require(execution['diagnostic_passed_fits'] == execution['expected_fits'] == 104, 'All 104 released fits')
    published = keyed(read_csv(readback/'row_predictions.csv'), ('kind', 'model', 'mode', 'fold_id', 'pair_id'), 'rows')
    expected = {}
    for model in MODELS:
        for pid in ctx['ids']:
            expected['full', model, 'full_descriptive', 'full', pid] = (f'full_{model}_all91', 1/91)
        for fid, f in ctx['folds'].items():
            if not f['support_eligible']:
                continue
            served = [v for v in ctx['folds'].values() if v['support_eligible'] and v['mode'] == f['mode']]
            forests = {v['held_landscape'] for v in served}
            panel_number = sum(v['held_landscape'] == f['held_landscape'] for v in served)
            weight = 1/(len(forests)*panel_number*len(f['test_pair_ids']))
            fit = f'cv_{model}_{ctx["owner"][fid]}'
            for pid in f['test_pair_ids']:
                expected['cv', model, f['mode'], fid, pid] = (fit, weight)
    require(set(published) == set(expected) and len(expected) == 1128, 'Exact full and CV prediction roster')
    errors = collections.defaultdict(float)
    independent = []
    for key, (fit, weight) in expected.items():
        kind, model, mode, fid, pid = key
        ref = published[key]
        own = dict(all_scores[fit][pid])
        require(ref['fit_key'] == fit and ref['landscape_id'] == ctx['rows'][pid]['landscape_id']
                and ref['panel_id'] == ctx['rows'][pid]['panel_id'], 'Prediction provenance')
        for metric in EXACT_METRICS:
            errors[metric] = max(errors[metric], near(own[metric], ref[metric], 'Row '+metric))
        for field in ('upper_count', 'lower_count', 'total_count', 'posterior_draws'):
            require(int(ref[field]) == own[field], 'Prediction source count/draw mismatch')
        errors['row_weight'] = max(errors['row_weight'], near(weight, ref['final_row_weight'], 'Row weighting', 1e-14))
        for level in (90, 95):
            lo, hi = int(ref[f'predictive_count_lower_{level}']), int(ref[f'predictive_count_upper_{level}'])
            require(0 <= lo <= hi <= own['total_count'], 'Count interval support')
            covered = int(lo <= own['upper_count'] <= hi)
            require(covered == int(ref[f'covered_{level}']), 'Interval inclusion mismatch')
            own[f'covered_{level}'] = covered
        if kind == 'cv':
            require(ref['cv_mode_complete'] == '1' and ref['diagnostics_passed'] == '1', 'Row release flag')
            training = [ctx['rows'][p] for p in ctx['specs'][fit]['train_pair_ids']]
            for field, source in (('taxon_seen_in_training', 'taxon_key'), ('genus_seen_in_training', 'genus')):
                require(int(ref[field]) == int(ctx['rows'][pid][source] in {r[source] for r in training}), 'Seen-key flag')
        independent.append(dict(kind=kind, model=model, mode=mode, fold_id=fid, pair_id=pid, fit_key=fit,
                                landscape_id=ref['landscape_id'], panel_id=ref['panel_id'], final_row_weight=weight, **own))
    panels = keyed(read_csv(readback/'panel_scores.csv'), ('mode', 'model', 'fold_id'), 'panels')
    forest_ref = keyed(read_csv(readback/'per_landscape_scores.csv'), ('mode', 'model', 'landscape_id'), 'forests')
    compare_ref = keyed(read_csv(readback/'model_comparison.csv'), ('mode', 'comparison'), 'contrasts')
    local_ref = keyed(read_csv(readback/'per_landscape_comparisons.csv'), ('mode', 'comparison', 'landscape_id'), 'forest contrasts')
    forest_scores = {}
    comparison_rows = []
    for mode in MODES:
        entries = [r for r in independent if r['kind'] == 'cv' and r['mode'] == mode]
        forests = sorted({r['landscape_id'] for r in entries})
        require(summary['retrospective_cv'][mode]['complete'] is True and summary['retrospective_cv'][mode]['aggregate_scores_released'] is True,
                'Mode release gate')
        for model in MODELS:
            selected = [r for r in entries if r['model'] == model]
            for fid in {r['fold_id'] for r in selected}:
                rr = [r for r in selected if r['fold_id'] == fid]
                ref = panels[mode, model, fid]
                for metric in ALL_METRICS:
                    value = math.fsum(r[metric] for r in rr)/len(rr)
                    errors['panel_means'] = max(errors['panel_means'], near(value, ref[metric], 'Panel '+metric))
            for forest in forests:
                rr = [r for r in selected if r['landscape_id'] == forest]
                # Global row weights multiplied by number of forests are the
                # within-forest weights; no successive group means are reused.
                value = {metric: math.fsum(r[metric]*r['final_row_weight']*len(forests) for r in rr) for metric in ALL_METRICS}
                forest_scores[mode, model, forest] = value
                for metric in ALL_METRICS:
                    errors['forest_means'] = max(errors['forest_means'], near(value[metric], forest_ref[mode, model, forest][metric], 'Forest '+metric))
            for metric in ALL_METRICS:
                overall = math.fsum(r[metric]*r['final_row_weight'] for r in selected)
                errors['model_means'] = max(errors['model_means'], near(overall, summary['retrospective_cv'][mode]['model_scores'][model][metric], 'Model '+metric))
        for name, previous, added, role in CONTRASTS:
            log_delta = [forest_scores[mode, added, f]['log_predictive_density']-forest_scores[mode, previous, f]['log_predictive_density'] for f in forests]
            abs_delta = [forest_scores[mode, previous, f]['absolute_fraction_error']-forest_scores[mode, added, f]['absolute_fraction_error'] for f in forests]
            logstats = bootstrap_stats(log_delta, 'v12:'+mode+':'+name+':logscore')
            absstats = bootstrap_stats(abs_delta, 'v12:'+mode+':'+name+':absolute_error')
            ref = compare_ref[mode, name]
            require(ref['role'] == role and ref['previous_model'] == previous and ref['added_model'] == added, 'Contrast identity')
            nested = next(c for c in summary['retrospective_cv'][mode]['comparisons'] if c['name'] == name)
            for own, prefix, inner in ((logstats, 'logscore_gain_', 'logscore_gain'),
                                       (absstats, 'absolute_error_reduction_', 'absolute_fraction_error_reduction')):
                for field, value in own.items():
                    errors['comparison_statistics'] = max(errors['comparison_statistics'], near(value, ref[prefix+field], 'Contrast '+prefix+field))
                    errors['summary_statistics'] = max(errors['summary_statistics'], near(value, nested[inner][field], 'Summary contrast'))
            for i, forest in enumerate(forests):
                local = local_ref[mode, name, forest]
                errors['local_contrasts'] = max(errors['local_contrasts'], near(log_delta[i], local['logscore_gain'], 'Forest logscore difference'),
                                                near(abs_delta[i], local['absolute_fraction_error_reduction'], 'Forest MAE difference'))
            comparison_rows.append(dict(mode=mode, comparison=name, logscore_gain=logstats, absolute_error_reduction=absstats))
    require(len(panels) == 112 and len(forest_ref) == 88 and len(compare_ref) == 12 and len(local_ref) == 88,
            'Published aggregate row counts')
    parameter_ref = keyed(read_csv(readback/'parameters.csv'), ('model', 'parameter'), 'parameters')
    require(set(parameter_ref) == {(r['model'], r['parameter']) for r in parameter_rows}, 'Full parameter roster')
    for row in parameter_rows:
        ref = parameter_ref[row['model'], row['parameter']]
        for name in ('mean', 'median', 'lower_95', 'upper_95', 'lower_90', 'upper_90'):
            errors['parameters'] = max(errors['parameters'], near(row[name], ref[name], 'Posterior parameter '+name, 1e-12))
        if row['parameter'].startswith('beta[') or row['parameter'] == 'theta_diet':
            errors['parameter_probabilities'] = max(errors['parameter_probabilities'], near(row['posterior_probability_positive'], ref['posterior_probability_positive'], 'Posterior positive fraction', 1e-12))
    return independent, dict(errors), comparison_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, required=True)
    parser.add_argument('--design-manifest', type=Path, required=True)
    parser.add_argument('--result-dir', type=Path, required=True)
    parser.add_argument('--readback-dir', type=Path, required=True)
    parser.add_argument('--contract', type=Path, default=HERE/'CONTRACT.json')
    args = parser.parse_args()
    ctx = context(args)
    expected = set(ctx['specs'])
    require({p.stem for p in (args.result_dir/'fits').glob('*.json')} == expected, 'Exact metadata file set')
    require({p.stem for p in (args.result_dir/'fits').glob('*.npz')} == expected, 'Exact posterior file set')
    scores, parameters, receipts = {}, [], []
    for i, key in enumerate(sorted(expected), 1):
        scores[key], params, receipt = replay_fit(key, ctx['specs'][key], ctx, args.result_dir)
        parameters.extend(params)
        receipts.append(receipt)
        print(json.dumps(dict(event='FIT_INDEPENDENT_READBACK', completed=i, total=len(expected), fit_key=key,
                              eta_max_abs_error=receipt['eta_max_abs_error'], diagnostics_passed=True)), flush=True)
    rows, errors, comparisons = verify_outputs(ctx, scores, parameters, args.readback_dir)
    outputs = ('row_predictions.csv', 'panel_scores.csv', 'per_landscape_scores.csv',
               'per_landscape_comparisons.csv', 'model_comparison.csv', 'parameters.csv',
               'summary.json', 'execution_completeness.json')
    result = dict(status='PASSED_INDEPENDENT_NUMERICAL_READBACK', generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                  verifier_sha256=sha(Path(__file__)), versions=dict(numpy=np.__version__, scipy=scipy.__version__, arviz=az.__version__),
                  source_pins=ctx['pins'], checked_output_hashes={n: sha(args.readback_dir/n) for n in outputs},
                  fits=len(receipts), full_fits=4, cv_fits=100, released_prediction_rows=len(rows),
                  canonical_folds=33, eligible_folds=28, unsupported_folds=5, comparisons=12,
                  max_abs_eta_reconstruction_error=max(r['eta_max_abs_error'] for r in receipts),
                  max_abs_probability_error=max(r['p_max_abs_error'] for r in receipts),
                  numerical_comparison_max_abs_errors=errors, diagnostics_recomputed_all_fits=True,
                  saved_prediction_diagnostics_recomputed_all_fits=True,
                  maximum_predictive_rhat_difference_from_recorded=max(r['diagnostics']['recorded_diagnostic_absolute_differences']['predictive_max_rhat'] for r in receipts),
                  all_saved_and_reconstructed_scientific_diagnostic_gates_passed=True,
                  rank_roundoff_audit=dict(nonfolded_rank_changes=sum(r['diagnostics']['rank_roundoff_audit']['nonfolded_rank_changes'] for r in receipts),
                                          folded_rank_changes=sum(r['diagnostics']['rank_roundoff_audit']['folded_rank_changes'] for r in receipts),
                                          affected_fits=sum(bool(r['diagnostics']['rank_roundoff_audit']['folded_rank_changes']) for r in receipts),
                                          verifier_correction='Record median-folded rank tie sensitivity instead of requiring numerical equality of reconstructed predictive Rhat; scientific thresholds remain unchanged',
                                          evidence_file='diagnostic_rank_roundoff_investigation.json'),
                  bootstrap_intervals_independently_recomputed=True, fitting_performed=False,
                  new_independent_ecological_data=0, per_fit=receipts, independently_recomputed_comparisons=comparisons,
                  scope=['No model or scorer imported; all latent eta reconstructed using source predictors and indexed K24',
                         'SciPy beta-binomial predictive log densities and posterior mean fractions checked for every full/CV row',
                         'ArviZ diagnostics recomputed on all latent arrays and all91 reconstructed eta variables',
                         'Explicit row weights independently reproduce panel/forest/model means and all fixed comparisons',
                         'Paired bootstrap endpoints are computational replay, not new inferential evidence',
                         'Simulated predictive count intervals are not resampled; bounds/inclusions and their reported aggregation checked'])
    write_csv(args.readback_dir/'independent_row_predictions.csv', rows)
    flat = [{k: v for k, v in r.items() if k != 'diagnostics'} | {
        'max_rhat': max(r['diagnostics']['max_rhat'], r['diagnostics']['predictive_max_rhat']),
        'min_bulk_ess': min(r['diagnostics']['min_bulk_ess'], r['diagnostics']['predictive_min_bulk_ess']),
        'min_tail_ess': min(r['diagnostics']['min_tail_ess'], r['diagnostics']['predictive_min_tail_ess']),
        'min_bfmi': min(r['diagnostics']['bfmi_by_chain']), 'divergences': r['diagnostics']['divergences']}
        for r in receipts]
    write_csv(args.readback_dir/'independent_fit_diagnostics.csv', flat)
    write_json(args.readback_dir/'numerical_readback.json', result)
    print(json.dumps({k: result[k] for k in ('status', 'fits', 'released_prediction_rows', 'max_abs_eta_reconstruction_error',
                                          'numerical_comparison_max_abs_errors')}), flush=True)


if __name__ == '__main__':
    main()
