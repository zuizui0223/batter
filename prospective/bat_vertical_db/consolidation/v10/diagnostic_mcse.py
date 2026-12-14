#!/usr/bin/env python3
"""Monte Carlo precision diagnostic for the completed45-fit forest-holdout readout.

This is a first-order delta-method diagnostic of simulation error, not a new
inferential interval, sampling gate, model-selection rule, or refitting trigger.
All primary scores and model files are read-only.
"""
from __future__ import annotations
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import numpy as np
import scipy
from scipy.stats import betabinom
from scipy.special import expit, log_expit, logsumexp
import arviz as az

SOURCE_SHA = '8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71'
CONTRACT_SHA = 'ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567'
CORE_SHA = 'e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d'
MODE = 'leave_landscape'
MODELS = ['M0', 'M1', 'M2', 'M3', 'M4']


def require(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def readcsv(path):
    return list(csv.DictReader(Path(path).open()))


def writecsv(path, rows):
    with Path(path).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def signed_margin(gain, standard_error):
    if standard_error > 0:
        return float(gain/standard_error)
    return None


def run(input_dir, result_dir):
    input_dir, out = Path(input_dir).resolve(), Path(result_dir).resolve()
    require(sha(input_dir/'capture_gedi_core_n5.csv') == CORE_SHA, 'Frozen core hash mismatch')
    core = readcsv(input_dir/'capture_gedi_core_n5.csv')
    byid = {r['pair_id']: r for r in core}
    require(len(core) == len(byid) == 99, 'Expected99 distinct core rows')
    manifest = json.loads((out/'job_manifest.json').read_text())
    require(manifest['contract_sha256'] == CONTRACT_SHA, 'Manifest contract mismatch')
    jobs = [j for j in manifest['jobs'] if j['modes'] == [MODE]]
    require(len(jobs) == 9, 'Expected9 unique leave-landscape training sets')
    primary_rows = [r for r in readcsv(out/'per_landscape_scores.csv') if r['mode'] == MODE]
    primary = {(r['landscape_id'], r['model']): r for r in primary_rows}
    require(len(primary) == len(primary_rows) == 45, 'Primary complete45-fit forest readout is required')
    require(all(r['status'] == 'complete_supported_mode' for r in primary_rows), 'Primary forest mode is incomplete')
    forests = sorted({r['landscape_id'] for r in primary_rows})
    require(len(forests) == 9 and set(primary) == {(f,m) for f in forests for m in MODELS}, 'Common9-forest/5-model roster required')
    forest_results = []
    kink_flags = []
    fit_hashes = {}
    final_seeds = []
    max_score_discrepancy = 0.
    for job in jobs:
        ids = job['test_pair_ids']
        forest_set = {byid[i]['landscape_id'] for i in ids}
        require(len(forest_set) == 1, 'One heldout forest per joint posterior fit required')
        forest = next(iter(forest_set))
        panels = sorted({byid[i]['panel_id'] for i in ids})
        panel_sizes = {panel: sum(byid[i]['panel_id'] == panel for i in ids) for panel in panels}
        weights = np.array([1./(len(panels)*panel_sizes[byid[i]['panel_id']]) for i in ids])
        require(abs(weights.sum()-1) < 1e-14, 'Forest row weights must sum to one')
        U = np.array([int(float(byid[i]['upper_count'])) for i in ids])
        N = U+np.array([int(float(byid[i]['lower_count'])) for i in ids])
        observed = U/N
        for model in MODELS:
            key = f'cv_{model}_{job["tag"]}'
            metadata_path = out/'fits'/(key+'.json')
            posterior_path = out/'fits'/(key+'.npz')
            require(metadata_path.exists() and posterior_path.exists(), key+': missing completed posterior')
            metadata = json.loads(metadata_path.read_text())
            require(metadata['source_code_sha256'] == SOURCE_SHA and metadata['contract_sha256'] == CONTRACT_SHA, key+': frozen pins differ')
            require(metadata['state'] == 'completed' and metadata['diagnostics']['passed'] is True, key+': existing primary diagnostic gate not passed')
            require(metadata['model'] == model and metadata['kind'] == 'cv' and metadata['fit_key'] == key, key+': identity mismatch')
            for field in ['train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes']:
                require(metadata[field] == job[field], key+': canonical '+field+' mismatch')
            require(sha(posterior_path) == metadata['posterior_npz_sha256'], key+': posterior digest mismatch')
            final_seeds.append(metadata['attempts'][-1]['seed'])
            with np.load(posterior_path, allow_pickle=False) as z:
                require([str(x) for x in z['test_pair_ids']] == ids, key+': posterior row order differs')
                eta = np.asarray(z['eta'])
                rho = np.asarray(z['rho'])
            require(eta.ndim == 3 and eta.shape[0] == 4 and eta.shape[2] == len(ids) and rho.shape == eta.shape[:2], key+': chain/draw dimensions differ')
            require(np.isfinite(eta).all() and ((rho>0)&(rho<1)).all(), key+': invalid posterior')
            p = expit(eta)
            mean_p = p.mean(axis=(0,1))
            log_kappa = (np.log1p(-rho)-np.log(rho))[:,:,None]
            a = np.exp(log_expit(eta)+log_kappa)
            b = np.exp(log_expit(-eta)+log_kappa)
            draw_logpmf = betabinom.logpmf(U[None,None,:], N[None,None,:], a, b)
            require(np.isfinite(draw_logpmf).all(), key+': nonfinite predictive logPMF')
            n_draws = eta.shape[0]*eta.shape[1]
            log_mean_w = logsumexp(draw_logpmf, axis=(0,1))-math.log(n_draws)
            row_errors = np.abs(mean_p-observed)
            logscore = float(weights @ log_mean_w)
            mae = float(weights @ row_errors)
            primary_record = primary[(forest,model)]
            score_diff = max(abs(logscore-float(primary_record['log_predictive_density'])), abs(mae-float(primary_record['absolute_fraction_error'])))
            max_score_discrepancy = max(max_score_discrepancy, score_diff)
            require(score_diff < 1e-9, key+': independently recomputed primary score differs')
            # The draw index is shared across all rows, retaining covariance from
            # species and forest effects, rho, and all fixed-effect coefficients.
            relative_w = np.exp(draw_logpmf-log_mean_w[None,None,:])
            lps_influence = np.einsum('cdr,r->cd', relative_w-1., weights)
            signs = np.sign(mean_p-observed)
            mae_influence = np.einsum('cdr,r->cd', p-mean_p[None,None,:], weights*signs)
            idata = az.from_dict(posterior={'lps_influence': lps_influence, 'mae_influence': mae_influence, 'row_p': p})
            calculated = az.mcse(idata, method='mean')
            lps_mcse = float(np.asarray(calculated['lps_influence']))
            mae_mcse = float(np.asarray(calculated['mae_influence']))
            p_mcse = np.asarray(calculated['row_p'])
            for name, series, value in [('lps_influence',lps_influence,lps_mcse),('mae_influence',mae_influence,mae_mcse)]:
                if np.ptp(series) == 0:
                    if name == 'lps_influence': lps_mcse = 0.
                    else: mae_mcse = 0.
                else:
                    require(np.isfinite(value) and value >= 0, key+': invalid '+name+' MCSE')
            require(np.isfinite(p_mcse).all() and (p_mcse >= 0).all(), key+': invalid row probability MCSE')
            near_kink = row_errors < 3*p_mcse
            for index in np.flatnonzero(near_kink):
                kink_flags.append({'fit_key': key, 'landscape_id': forest, 'model': model, 'pair_id': ids[index], 'observed_fraction': float(observed[index]), 'mean_probability': float(mean_p[index]), 'mean_probability_mcse': float(p_mcse[index]), 'absolute_margin': float(row_errors[index]), 'margin_over_mcse': signed_margin(row_errors[index],p_mcse[index]), 'forest_row_weight': float(weights[index])})
            forest_results.append({'mode': MODE, 'model': model, 'landscape_id': forest, 'fit_key': key, 'pairs': len(ids), 'panels': len(panels), 'chains': eta.shape[0], 'draws_per_chain': eta.shape[1], 'log_predictive_density': logscore, 'log_predictive_density_mcse': lps_mcse, 'absolute_fraction_error': mae, 'absolute_fraction_error_mcse_first_order': mae_mcse, 'mae_rows_near_kink_3_mcse': int(near_kink.sum()), 'final_attempt_seed': metadata['attempts'][-1]['seed']})
            fit_hashes[key] = {'metadata_sha256': sha(metadata_path), 'posterior_sha256': sha(posterior_path)}
    require(len(forest_results) == 45 and len(set(final_seeds)) == 45, 'Expected45 fits with distinct final-attempt RNG seeds')
    scores = {(r['landscape_id'],r['model']):r for r in forest_results}
    paired_rows = []
    increments = []
    primary_comparison = {r['added_model']: r for r in readcsv(out/'model_comparison.csv') if r['mode'] == MODE}
    require(set(primary_comparison) == set(MODELS[1:]), 'All4 primary forest comparisons required')
    for previous, added in zip(MODELS[:-1],MODELS[1:]):
        per_forest = []
        for forest in forests:
            old, new = scores[(forest,previous)], scores[(forest,added)]
            log_gain = new['log_predictive_density']-old['log_predictive_density']
            mae_gain = old['absolute_fraction_error']-new['absolute_fraction_error']
            log_se = math.hypot(old['log_predictive_density_mcse'],new['log_predictive_density_mcse'])
            mae_se = math.hypot(old['absolute_fraction_error_mcse_first_order'],new['absolute_fraction_error_mcse_first_order'])
            row = {'scope': 'single_landscape', 'landscape_id': forest, 'previous_model': previous, 'added_model': added, 'logscore_gain': log_gain, 'logscore_gain_mcse': log_se, 'logscore_gain_over_mcse': signed_margin(log_gain,log_se), 'logscore_gain_within_3_mcse_of_zero': abs(log_gain) < 3*log_se, 'absolute_error_reduction': mae_gain, 'absolute_error_reduction_mcse_first_order': mae_se, 'absolute_error_reduction_over_mcse': signed_margin(mae_gain,mae_se), 'absolute_error_reduction_within_3_mcse_of_zero': abs(mae_gain) < 3*mae_se, 'mae_near_kink_rows_across_models': old['mae_rows_near_kink_3_mcse']+new['mae_rows_near_kink_3_mcse']}
            paired_rows.append(row);per_forest.append(row)
        log_gain = float(np.mean([r['logscore_gain'] for r in per_forest]))
        mae_gain = float(np.mean([r['absolute_error_reduction'] for r in per_forest]))
        log_se = math.sqrt(sum(r['logscore_gain_mcse']**2 for r in per_forest))/9
        mae_se = math.sqrt(sum(r['absolute_error_reduction_mcse_first_order']**2 for r in per_forest))/9
        require(abs(log_gain-float(primary_comparison[added]['logscore_gain_mean'])) < 1e-9 and abs(mae_gain-float(primary_comparison[added]['absolute_error_reduction_mean'])) < 1e-12, added+': aggregate primary gain differs')
        aggregate = {'scope': 'equal_mean_of_9_landscapes', 'landscape_id': '', 'previous_model': previous, 'added_model': added, 'logscore_gain': log_gain, 'logscore_gain_mcse': log_se, 'logscore_gain_over_mcse': signed_margin(log_gain,log_se), 'logscore_gain_within_3_mcse_of_zero': abs(log_gain)<3*log_se, 'absolute_error_reduction': mae_gain, 'absolute_error_reduction_mcse_first_order': mae_se, 'absolute_error_reduction_over_mcse': signed_margin(mae_gain,mae_se), 'absolute_error_reduction_within_3_mcse_of_zero': abs(mae_gain)<3*mae_se, 'mae_near_kink_rows_across_models': sum(r['mae_near_kink_rows_across_models'] for r in per_forest)}
        paired_rows.append(aggregate)
        increments.append(dict(aggregate,
            point_positive_logscore_landscapes=sum(r['logscore_gain']>0 for r in per_forest),
            point_positive_mae_reduction_landscapes=sum(r['absolute_error_reduction']>0 for r in per_forest),
            logscore_signs_near_zero_at_3_mcse=[r['landscape_id'] for r in per_forest if r['logscore_gain_within_3_mcse_of_zero']],
            mae_signs_near_zero_at_3_mcse=[r['landscape_id'] for r in per_forest if r['absolute_error_reduction_within_3_mcse_of_zero']],
            positive_mae_signs_near_zero_at_3_mcse=[r['landscape_id'] for r in per_forest if r['absolute_error_reduction']>0 and r['absolute_error_reduction_within_3_mcse_of_zero']]))
    model_means = []
    for model in MODELS:
        selected = [r for r in forest_results if r['model'] == model]
        model_means.append({'model': model,
            'log_predictive_density': float(np.mean([r['log_predictive_density'] for r in selected])),
            'log_predictive_density_mcse': math.sqrt(sum(r['log_predictive_density_mcse']**2 for r in selected))/9,
            'absolute_fraction_error': float(np.mean([r['absolute_fraction_error'] for r in selected])),
            'absolute_fraction_error_mcse_first_order': math.sqrt(sum(r['absolute_fraction_error_mcse_first_order']**2 for r in selected))/9})
    forest_results.sort(key=lambda r:(r['model'],r['landscape_id']))
    writecsv(out/'mcse_forest_scores.csv',forest_results)
    writecsv(out/'mcse_paired_increments.csv',paired_rows)
    result = {'status': 'COMPLETED_MONTE_CARLO_PRECISION_DIAGNOSTIC', 'generated_utc': dt.datetime.now(dt.timezone.utc).isoformat(), 'mode': MODE, 'fit_count':45, 'landscapes':9,
        'method': {
            'role': 'First-order delta-method precision diagnostic of Monte Carlo computation only; not a statistical confidence interval, new fit gate, or rerun-selection rule.',
            'likelihood': 'SciPy beta-binomial logPMF from the saved joint eta/rho posterior draws.',
            'logscore_influence': 'For each row r, w_dr=Pr(U_r|N_r,p_dr,rho_d), mu_r=mean_d(w_dr). For each joint draw d, g_LPS(d)=sum_r a_r*(w_dr/mu_r-1). ArviZ mcse(method=mean) of g_LPS estimates MCSE of the panel-balanced forest log score.',
            'mae_influence': 'g_MAE(d)=sum_r a_r*sign(mean(p_r)-U_r/N_r)*(p_dr-mean(p_r)). ArviZ mcse(method=mean) is a first-order approximation; rows with abs(mean(p_r)-U_r/N_r)<3*MCSE(mean(p_r)) are explicitly flagged because the absolute-value derivative may be unstable.',
            'weights': 'a_r=1/(number_of_panels_in_forest * rows_in_its_panel). Joint chain/draw indices are retained across every row; row independence is never assumed within a fit.',
            'between_fit_variance': 'Sum Monte Carlo variances for two independently seeded model fits. For the equally weighted mean of9 forests, sum the9 paired variances and divide by9^2. This independence concerns conditional simulation errors, not biological sampling uncertainty.',
            'seed_check': 'All45 retained final attempts have distinct recorded RNG seeds.',
            'near_zero_label': 'A gain within3 MCSE of zero is a descriptive sensitivity flag for its displayed sign, not a hypothesis test.',
            'primary_scores_modified':False, 'fit_files_modified':False, 'model_code_modified':False,
            'numpy':np.__version__,'scipy':scipy.__version__,'arviz':az.__version__},
        'primary_score_max_absolute_recomputation_difference':max_score_discrepancy,
        'model_mean_precision':model_means,
        'increments':increments,
        'mae_nondifferentiability_flag_count':len(kink_flags),
        'mae_nondifferentiability_flags':kink_flags,
        'source_code_sha256':SOURCE_SHA,'contract_sha256':CONTRACT_SHA,
        'diagnostic_code_sha256':sha(Path(__file__)),
        'primary_score_csv_sha256':sha(out/'per_landscape_scores.csv'),
        'primary_comparison_csv_sha256':sha(out/'model_comparison.csv'),
        'verified_fit_hashes':fit_hashes,
        'output_csv_sha256':{name:sha(out/name) for name in ['mcse_forest_scores.csv','mcse_paired_increments.csv']}}
    (out/'mcse_diagnostic.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir',type=Path,required=True)
    ap.add_argument('--result-dir',type=Path,required=True)
    args=ap.parse_args()
    result=run(args.input_dir,args.result_dir)
    print(json.dumps({k:result[k] for k in ['status','primary_score_max_absolute_recomputation_difference','mae_nondifferentiability_flag_count','increments']},indent=2,allow_nan=False))


if __name__=='__main__':
    main()
