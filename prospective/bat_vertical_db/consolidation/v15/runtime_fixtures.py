#!/usr/bin/env python3
"""Prefit numerical and synthetic ownership checks; never sample outcomes.

Numerical fixtures use the frozen source data. Artifact/metadata fixtures use
clearly synthetic bytes in a temporary directory and cannot become fit outputs.
"""
from __future__ import annotations
import argparse
import copy
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def require(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--design-manifest', type=Path, default=HERE/'design_manifest.json')
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    run = module('v15_runtime_fixture_runner', HERE/'run_trait_blocks.py')
    merge = module('v15_runtime_fixture_merger', HERE/'merge_trait_blocks_ci.py')
    producer = run.load_v13()
    inherited_contract = json.loads((HERE.parent/'v14'/'CONTRACT.json').read_text())
    base = producer.load_base(inherited_contract)
    design = json.loads(a.design_manifest.read_text())
    numerical = {}
    all_data = {}
    for scenario in run.SCENARIOS:
        data = run.load_scenario_data(a.input_dir, design, scenario, producer)
        all_data[scenario] = data
        producer.validate_jobs(data, design)
        numerical[scenario] = run.implementation_checks(data, base, producer)
        prior = run.prior_predictive(data, base, {}, producer)
        require(prior['seed'] == 20261215 and [x['model'] for x in prior['models']] == ['DW', 'DA'],
                'Prior support fixture identity changed')
        numerical[scenario]['prior_predictive'] = prior
    data = all_data['nominal_6_7']
    independent_seeds = {}
    import hashlib
    for label in run.MODELS:
        for tag in ['all109', design['jobs'][0]['tag']]:
            key = ('full_' if tag == 'all109' else 'cv_') + label + '_' + tag
            for attempt in range(2):
                label_seed = key + '|attempt' + str(attempt)
                expected = int.from_bytes(hashlib.sha256(('BatV15|' + label_seed).encode()).digest()[:4], 'little') % 2147483647
                require(run.seed(label_seed) == expected, 'Seed bytes differ')
                independent_seeds[label_seed] = expected
    rejected = {}

    def rejection(name, operation):
        try:
            operation()
        except ValueError as error:
            rejected[name] = str(error)
        else:
            raise AssertionError('Negative fixture accepted: ' + name)

    altered = copy.deepcopy(design)
    altered['trait_blocks']['model_trait_indices']['DA'] = [3]
    rejection('altered_block_membership', lambda: run.validate_trait_manifest(altered))
    altered = copy.deepcopy(design)
    altered['trait_blocks']['posterior_reuse'] = True
    rejection('posterior_reuse_enabled', lambda: run.validate_trait_manifest(altered))
    altered = copy.deepcopy(design)
    altered['trait_blocks']['scenarios'][0]['changed_pair_ids'] = design['trait_blocks']['overlay_pair_ids']
    rejection('nominal_falsely_marked_changed', lambda: run.load_scenario_data(a.input_dir, altered, 'nominal_6_7', producer))
    good_diag = dict(passed=True, failure_reasons=[], max_rhat=1.005, predictive_max_rhat=1.006,
                     min_bulk_ess=500., min_tail_ess=450., predictive_min_bulk_ess=510.,
                     predictive_min_tail_ess=460., divergences=0, bfmi_by_chain=[.7, .8, .9, 1.],
                     max_treedepth_count=0)
    scenarios = {s['scenario_id']: s for s in design['trait_blocks']['scenarios']}
    with tempfile.TemporaryDirectory(prefix='batv15_runtime_fixture_') as temp:
        temp = Path(temp)
        provenance = temp/'provenance'; provenance.mkdir()
        contract = dict(inherited_contract)
        contract.update(source_code_sha256=run.SOURCE_SHA,
                        design_manifest_sha256=run.sha(a.design_manifest),
                        expected_total_fits=216, fit_reuse=False, models=['DW', 'DA'],
                        scenario_ids=list(run.SCENARIOS), seed_policy=run.SEED_POLICY)
        run.dump(provenance/'CONTRACT.json', contract)
        shutil.copy2(HERE/'run_trait_blocks.py', provenance/'run_trait_blocks.py')
        pins_common = dict(source_code_sha256=run.SOURCE_SHA,
                           contract_sha256=run.sha(provenance/'CONTRACT.json'),
                           design_manifest_sha256=run.sha(a.design_manifest),
                           model_source_code_sha256=run.SOURCE_SHA,
                           base_model_source_code_sha256=run.V13_SOURCE_SHA)

        def pins_for(scenario):
            s = scenarios[scenario]
            return dict(pins_common, scenario_id=scenario,
                        scenario_effort_ratio=s['effort_ratio'],
                        scenario_offset_sha256=s['offset_vector_sha256'])

        def fit(root, scenario, model, kind, job):
            key = f"{kind}_{model}_{job['tag']}"
            fits = root/'fits'; fits.mkdir(parents=True, exist_ok=True)
            posterior = fits/(key+'.npz')
            np.savez_compressed(posterior, synthetic_fixture_only=np.array([1], dtype=np.int8))
            attempt = dict(attempt=1, seed=run.seed(key+'|attempt0'), config=run.SCHEDULE[0],
                           elapsed_seconds=0., diagnostics=copy.deepcopy(good_diag))
            run.dump(root/'attempts'/(key+'_attempt1.json'), attempt)
            changed = set(scenarios[scenario]['changed_pair_ids'])
            meta = dict(state='completed', model=model, kind=kind, fit_key=key,
                        train_pair_ids=job['train_pair_ids'], test_pair_ids=job['test_pair_ids'],
                        fold_ids=job['fold_ids'], modes=job['modes'],
                        taxon_keys=data['keys'], landscapes=data['forests'],
                        active_trait_columns=run.MODEL_TRAIT_COLUMNS[model],
                        active_trait_indices=run.MODEL_TRAIT_INDICES[model],
                        posterior_npz=posterior.name, posterior_npz_sha256=run.sha(posterior),
                        fresh_warmup=True, posterior_reused=False, all_latent_effects_saved=True,
                        heldout_outcomes_physically_replaced_by_zero=True,
                        all_24_latent_species=True, shared_landscape_effect=True,
                        diagnostics=copy.deepcopy(good_diag), attempts=[attempt],
                        sampler_seed_policy=run.SEED_POLICY,
                        scenario_affected_train_rows=len(set(job['train_pair_ids']) & changed),
                        scenario_affected_test_rows=len(set(job['test_pair_ids']) & changed),
                        synthetic_fixture_only=True, **pins_for(scenario))
            path = fits/(key+'.json'); run.dump(path, meta)
            return path, meta

        full_job = dict(tag='all109', train_pair_ids=data['ids'], test_pair_ids=data['ids'], fold_ids=[], modes=[])
        full = temp/'full'
        for scenario in run.SCENARIOS:
            for model in run.MODELS:
                fit(full/(scenario+'_'+model), scenario, model, 'full', full_job)
        good = run.validate_full_prerequisites(full, data, design, pins_for('nominal_6_7'))
        require(good['status'] == 'ALL_SIX_FULL_FITS_PASSED_BEFORE_CV', 'Golden full gate failed')
        target = full/'nominal_6_7_DW'/'fits'/'full_DW_all109.json'
        original = target.read_bytes()
        meta = json.loads(original)

        def bad_full(name, mutate):
            altered = copy.deepcopy(meta); mutate(altered); run.dump(target, altered)
            try:
                rejection(name, lambda: run.validate_full_prerequisites(full, data, design, pins_for('nominal_6_7')))
            finally:
                target.write_bytes(original)

        bad_full('wrong_full_seed', lambda m: m['attempts'][0].update(seed=m['attempts'][0]['seed']+1))
        bad_full('wrong_full_trait_block', lambda m: m.update(active_trait_indices=[4]))
        bad_full('wrong_full_scenario_offset', lambda m: m.update(scenario_offset_sha256='0'*64))
        for name, key, value in [('rhat_threshold', 'max_rhat', 1.01),
                                 ('ess_threshold', 'min_bulk_ess', 399.),
                                 ('divergence_threshold', 'divergences', 1),
                                 ('bfmi_threshold', 'bfmi_by_chain', [.299, .9, .9, .9])]:
            def mutate(m, key=key, value=value):
                m['diagnostics'][key] = value
                m['attempts'][-1]['diagnostics'][key] = value
            bad_full(name, mutate)
        def repaired_after_pass(m):
            item = copy.deepcopy(m['attempts'][0]); item.update(attempt=2, config=run.SCHEDULE[1], seed=run.seed(m['fit_key']+'|attempt1'))
            m['attempts'].append(item)
        bad_full('repair_after_passing_attempt', repaired_after_pass)
        target.unlink()
        rejection('one_of_six_full_fits_missing', lambda: run.validate_full_prerequisites(full, data, design, pins_for('nominal_6_7')))
        target.write_bytes(original)
        posterior = target.with_suffix('.npz'); saved_posterior = posterior.read_bytes()
        posterior.write_bytes(saved_posterior+b'corrupt')
        rejection('full_posterior_hash_mismatch', lambda: run.validate_full_prerequisites(full, data, design, pins_for('nominal_6_7')))
        posterior.write_bytes(saved_posterior)

        ci = temp/'ci'
        jobs = sorted(design['jobs'], key=lambda j: j['tag'])
        workers = []
        for scenario in run.SCENARIOS:
            for model in run.MODELS:
                for stage, shard, shards in [('full', 0, 1), *[('cv', i, 4) for i in range(4)]]:
                    label = f'{stage}-{scenario}-{model}' + (f'-shard{shard}' if stage == 'cv' else '')
                    artifact = ci/('bat-vertical-v15-trait-blocks-'+label)
                    root = artifact/'payload'/'ci_output'
                    selected = [full_job] if stage == 'full' else [j for i,j in enumerate(jobs) if i % 4 == shard]
                    keys = []
                    for job in selected:
                        _, m = fit(root, scenario, model, stage, job); keys.append(m['fit_key'])
                    run.dump(root/'execution_receipt.json', dict(status='COMPLETE_ALL_DIAGNOSTICS_PASSED',
                             stage=stage, models=[model], shard=shard, shards=shards,
                             selected_fit_keys=keys, completed_fit_keys=keys, failed_fit_keys=[],
                             all_diagnostics_passed=True, **pins_for(scenario)))
                    if stage == 'cv':
                        run.dump(root/'full_prerequisite_receipt.json', dict(good, **pins_for(scenario)))
                    artifact_id = len(workers)+1
                    run.dump(artifact/'artifact_metadata.json', dict(run_id=15, head_sha='fixture', artifact={'id': artifact_id}))
                    run.dump(artifact/'retrieval_receipt.json', dict(run_id=15, head_sha='fixture', artifact_id=artifact_id,
                                                                  status='MATERIALIZED_AND_CRC_VERIFIED'))
                    v13 = artifact/'payload'/'v13_prepared'; v13.mkdir(parents=True)
                    import gzip, base64
                    (v13/'design_manifest.json').write_bytes(gzip.decompress(base64.b64decode((HERE.parent/'v13'/'design_manifest.json.gz.b64').read_bytes())))
                    run.dump(v13/'input_delivery_receipt.json', dict(status='EXACT_FROZEN_INPUT_BYTES_DELIVERED',
                             input_sha256=design['input_pins'], data_or_model_amended=False))
                    v15 = artifact/'payload'/'v15_prepared'; v15.mkdir(parents=True)
                    shutil.copy2(a.design_manifest, v15/'design_manifest.json')
                    workers.append(root)
        merge.HERE = provenance
        argv = ['merge_trait_blocks_ci.py', '--design-dir', str(a.design_manifest.parent),
                '--original-input-dir', str(a.input_dir), '--ci-root', str(ci),
                '--out-dir', str(temp/'merged'), '--run-id', '15', '--run-commit', 'fixture']
        old_argv = sys.argv; sys.argv = argv
        try:
            merge.main()
            merged = json.loads((temp/'merged'/'merge_receipt.json').read_text())
            require(merged['completed_fits'] == 216 and merged['owner_count'] == 30 and not merged['failed_fit_keys'],
                    'Golden ownership merge incomplete')
            receipt = workers[0]/'execution_receipt.json'; original_receipt = receipt.read_bytes()
            receipt.unlink()
            rejection('missing_worker_artifact', merge.main)
            receipt.write_bytes(original_receipt)
            cv = next(r for r in workers if '-cv-' in str(r))
            gate_path = cv/'full_prerequisite_receipt.json'; gate_original = gate_path.read_bytes()
            gate = json.loads(gate_original); gate['owners'] = gate['owners'][:-1]; run.dump(gate_path, gate)
            rejection('cv_started_without_six_full_owners', merge.main)
            gate_path.write_bytes(gate_original)
        finally:
            sys.argv = old_argv
        ownership = dict(passed=True, synthetic_fixture_only=True, workers=30, full=6, cv=210,
                         fits=216, discarded_temp_artifacts=True,
                         merge_status=merged['status'])
    report = dict(status='PASS_PREFIT_RUNTIME_AND_OWNERSHIP_FIXTURES', model_fitted=False,
                  posterior_samples_generated=False, source_code_sha256=run.SOURCE_SHA,
                  fixture_code_sha256=run.sha(__file__), merger_sha256=run.sha(HERE/'merge_trait_blocks_ci.py'),
                  design_manifest_sha256=run.sha(a.design_manifest), numerical_checks=numerical,
                  independent_seed_checks=independent_seeds, ownership_checks=ownership,
                  negative_fixture_count=len(rejected), negative_fixtures_rejected=rejected)
    run.dump(a.out, report)
    print(json.dumps({k: report[k] for k in ['status', 'model_fitted', 'negative_fixture_count']}, ensure_ascii=False))


if __name__ == '__main__':
    main()
