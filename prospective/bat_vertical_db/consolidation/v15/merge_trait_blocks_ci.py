#!/usr/bin/env python3
"""Collect all thirty frozen v15 CI owners without replacing any fit."""
from __future__ import annotations
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import numpy as np

HERE = Path(__file__).resolve().parent
MODELS = ['DW', 'DA']
TRAITS = ['log_FL', 'log_LD3_FL', 'log_LD5_FL', 'log_AR', 'log_PF']
ACTIVE = {'DW': [0, 1, 2, 3], 'DA': [4]}
SEED_POLICY = 'same_v15_fit_key_attempt_seeds'
SCENARIOS = {'nominal_6_7': 6/7, 'ratio_1': 1.0, 'ratio_5_7': 5/7}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()

def read(path):
    return json.loads(Path(path).read_text())

def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False)+'\n')

def keep(source, target):
    """Hardlink immutable evidence on the same filesystem; otherwise copy."""
    source, target = Path(source), Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        require(sha(target) == sha(source), 'Different existing destination: '+str(target))
        return
    try:
        os.link(source, target)
    except OSError:
        shutil.copy2(source, target)

def validate_diagnostic_pass(diagnostic):
    require(diagnostic['passed'] is True and diagnostic['failure_reasons'] == [], 'Passing diagnostic flag contradicts reasons')
    rhat = [diagnostic['max_rhat'], diagnostic['predictive_max_rhat']]
    ess = [diagnostic['min_bulk_ess'], diagnostic['min_tail_ess'],
           diagnostic['predictive_min_bulk_ess'], diagnostic['predictive_min_tail_ess']]
    bfmi = diagnostic['bfmi_by_chain']
    require(len(bfmi) == 4 and np.isfinite(rhat+ess+bfmi).all(), 'Invalid numeric diagnostics')
    require(max(rhat) < 1.01 and min(ess) >= 400 and min(bfmi) >= .3
            and diagnostic['divergences'] == 0, 'Passing diagnostic flag contradicts thresholds')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--design-dir', type=Path, required=True)
    ap.add_argument('--original-input-dir', type=Path, required=True)
    ap.add_argument('--ci-root', type=Path, required=True)
    ap.add_argument('--out-dir', type=Path, required=True)
    ap.add_argument('--run-id', type=int, required=True)
    ap.add_argument('--run-commit', required=True)
    a = ap.parse_args()
    design = read(a.design_dir/'design_manifest.json')
    contract = read(HERE/'CONTRACT.json')
    pins = dict(contract_sha256=sha(HERE/'CONTRACT.json'),
                source_code_sha256=contract['source_code_sha256'],
                design_manifest_sha256=sha(a.design_dir/'design_manifest.json'))
    require(pins['design_manifest_sha256'] == contract['design_manifest_sha256'], 'Design changed')
    require(sha(HERE/'run_trait_blocks.py') == pins['source_code_sha256'], 'Runner changed')
    require(contract['expected_total_fits'] == 216 and contract['fit_reuse'] is False, 'Execution scope changed')
    require(list(contract['models']) == MODELS and contract['scenario_ids'] == list(SCENARIOS)
            and contract['seed_policy'] == SEED_POLICY, 'Frozen models, scenarios or seeds changed')
    ids = design['numerical_universe']['pair_ids']
    jobs = sorted(design['jobs'], key=lambda j: j['tag'])
    expected = {f'full_{m}_all109': dict(train_pair_ids=ids, test_pair_ids=ids, fold_ids=[], modes=[])
                for m in MODELS}
    expected.update({f"cv_{m}_{j['tag']}": j for j in jobs for m in MODELS})
    require(len(expected) == 72 and len(jobs) == 35, 'Expected 72 fit identities per scenario')
    with (a.original_input_dir/'pair_decisions_v09.csv').open(newline='') as stream:
        original = {r['pair_id']: r for r in csv.DictReader(stream)}
    require(sha(a.original_input_dir/'pair_decisions_v09.csv') == design['input_pins']['pair_decisions_v09.csv'], 'Original archive changed')
    baseline = np.array([float(original[pid]['log_effort_offset']) for pid in ids], dtype='<f8')
    changed = np.array([original[pid]['landscape_id'] == 'Guaribas_SEMA3' for pid in ids])
    require(int(changed.sum()) == 8, 'Expected eight source overlay rows')
    offset_pins = {}
    for scenario, ratio in SCENARIOS.items():
        offsets = baseline.copy(); offsets[changed] = math.log(ratio)
        offset_pins[scenario] = hashlib.sha256(offsets.tobytes(order='C')).hexdigest()
    receipt_paths = sorted(a.ci_root.glob('bat-vertical-v15-trait-blocks-*/payload/ci_output/execution_receipt.json'))
    require(len(receipt_paths) == 30, 'Expected all6full and24CV worker receipts, got '+str(len(receipt_paths)))
    workers, sources, owners = [], [], {}
    for path in receipt_paths:
        root = path.parent
        artifact_root = root.parent.parent
        receipt = read(path)
        scenario = receipt['scenario_id']
        require(scenario in SCENARIOS and len(receipt['models']) == 1, 'Unknown worker scenario/model')
        model = receipt['models'][0]
        require(model in MODELS, 'Unknown model')
        stage = receipt['stage']
        if stage == 'full':
            require(receipt['shard'] == 0 and receipt['shards'] == 1, 'Full worker partition changed')
            label = f'full-{scenario}-{model}'
            keys = [f'full_{model}_all109']
        else:
            require(stage == 'cv' and receipt['shards'] == 4 and receipt['shard'] in range(4), 'CV partition changed')
            shard = receipt['shard']
            label = f'cv-{scenario}-{model}-shard{shard}'
            keys = [f"cv_{model}_{j['tag']}" for i,j in enumerate(jobs) if i % 4 == shard]
        require(artifact_root.name == 'bat-vertical-v15-trait-blocks-'+label, 'Worker/artifact name mismatch')
        require(label not in {w[0] for w in workers}, 'Duplicate worker owner')
        require(receipt['selected_fit_keys'] == receipt['completed_fit_keys'] == keys, 'Incomplete or reassigned worker')
        require(receipt['status'].startswith('COMPLETE_'), 'Worker is incomplete')
        require(all(receipt[k] == v for k,v in pins.items()), 'Worker pins changed: '+label)
        require(receipt['scenario_effort_ratio'] == SCENARIOS[scenario]
                and receipt['scenario_offset_sha256'] == offset_pins[scenario], 'Worker effort overlay differs')
        origin = read(artifact_root/'artifact_metadata.json')
        transfer = read(artifact_root/'retrieval_receipt.json')
        require(origin['run_id'] == transfer['run_id'] == a.run_id
                and origin['head_sha'] == transfer['head_sha'] == a.run_commit,
                'Different Actions execution owner')
        require(origin['artifact']['id'] == transfer['artifact_id']
                and transfer['status'] == 'MATERIALIZED_AND_CRC_VERIFIED', 'Artifact not verified')
        v15p = root.parent/'v15_prepared'
        v13p = root.parent/'v13_prepared'
        require(sha(v15p/'design_manifest.json') == pins['design_manifest_sha256'], 'Delivered v15 design changed')
        require(sha(v13p/'design_manifest.json') == contract['v13_design_manifest_sha256'], 'Delivered v13 design changed')
        delivery = read(v13p/'input_delivery_receipt.json')
        require(delivery['status'] == 'EXACT_FROZEN_INPUT_BYTES_DELIVERED'
                and delivery['input_sha256'] == design['input_pins']
                and delivery['data_or_model_amended'] is False, 'Original input bytes not delivered')
        if stage == 'cv':
            gate = read(root/'full_prerequisite_receipt.json')
            require(gate['status'] == 'ALL_SIX_FULL_FITS_PASSED_BEFORE_CV'
                    and gate['owners'] == sorted(s+'|'+m for s in SCENARIOS for m in MODELS)
                    and gate['posterior_arrays_loaded'] is False
                    and gate['posterior_arrays_used_for_initialization'] is False
                    and all(gate[k] == v for k,v in pins.items()), 'CV began without all six full prerequisites')
        paths = sorted((root/'fits').glob('*.json'))
        require({p.stem for p in paths} == set(keys), 'Worker fit files differ from assignment')
        worker_passed = {}
        for meta_path in paths:
            meta = read(meta_path); key = meta_path.stem
            owner = scenario+'|'+key
            require(owner not in owners and key in expected, 'Duplicate or unknown fit owner')
            require(meta['state'] == 'completed' and meta['fit_key'] == key
                    and meta['kind'] == stage and meta['model'] == model, 'Fit identity differs')
            require(type(meta['diagnostics']['passed']) is bool, 'Nonboolean diagnostic gate')
            if meta['diagnostics']['passed']:
                validate_diagnostic_pass(meta['diagnostics'])
            require(stage != 'full' or meta['diagnostics']['passed'], 'CV exists after a failed full fit')
            require(meta['active_trait_indices'] == ACTIVE[model]
                    and meta['active_trait_columns'] == [TRAITS[i] for i in ACTIVE[model]], 'Active trait block differs')
            require(meta['scenario_id'] == scenario and meta['scenario_effort_ratio'] == SCENARIOS[scenario]
                    and meta['scenario_offset_sha256'] == offset_pins[scenario], 'Fit effort overlay differs')
            require(all(meta[k] == v for k,v in pins.items()), 'Fit pins changed')
            require(meta['model_source_code_sha256'] == contract['source_code_sha256']
                    and meta['base_model_source_code_sha256'] == contract['v13_source_code_sha256']
                    and meta['sampler_seed_policy'] == SEED_POLICY, 'Scientific source or seed policy differs')
            for field in ['train_pair_ids','test_pair_ids','fold_ids','modes']:
                require(meta[field] == expected[key][field], 'Fit membership differs: '+owner+' '+field)
            require(meta['taxon_keys'] == design['numerical_universe']['taxon_keys']
                    and meta['landscapes'] == design['numerical_universe']['landscapes'], 'Latent index changed')
            require(meta['posterior_npz'] == key+'.npz'
                    and sha(meta_path.with_suffix('.npz')) == meta['posterior_npz_sha256'], 'Posterior reference/hash differs')
            require(meta['fresh_warmup'] is True and meta['posterior_reused'] is False and meta['all_latent_effects_saved'] is True
                    and meta['heldout_outcomes_physically_replaced_by_zero'] is True, 'Fitting/prediction policy changed')
            require(1 <= len(meta['attempts']) <= 2, 'Unexpected repair count')
            for i,attempt in enumerate(meta['attempts']):
                require(attempt['attempt'] == i+1 and attempt['config'] == contract['sampling_schedule'][i], 'Sampling schedule differs')
                expected_seed = int.from_bytes(hashlib.sha256(('BatV15|'+key+'|attempt'+str(i)).encode()).digest()[:4], 'little') % 2147483647
                require(attempt['seed'] == expected_seed, 'v15 sampler seed differs')
                attempt_path = root/'attempts'/(key+f'_attempt{i+1}.json')
                require(attempt_path.is_file() and read(attempt_path) == attempt, 'Missing/different original attempt record')
                if i > 0:
                    require(meta['attempts'][i-1]['diagnostics']['passed'] is False, 'Repair followed a successful attempt')
            require(meta['diagnostics'] == meta['attempts'][-1]['diagnostics'], 'Final attempt diagnostics differ')
            require(meta['scenario_affected_train_rows'] == (0 if scenario == 'nominal_6_7' else len(set(meta['train_pair_ids']) & set(design['trait_blocks']['overlay_pair_ids'])))
                    and meta['scenario_affected_test_rows'] == (0 if scenario == 'nominal_6_7' else len(set(meta['test_pair_ids']) & set(design['trait_blocks']['overlay_pair_ids']))), 'Affected offset census differs')
            owners[owner] = label
            sources.append((scenario,meta_path,meta))
            worker_passed[key] = meta['diagnostics']['passed']
        require(type(receipt['all_diagnostics_passed']) is bool
                and receipt['all_diagnostics_passed'] == all(worker_passed.values()), 'Receipt/fit diagnostic aggregate differs')
        require(receipt['failed_fit_keys'] == [key for key in keys if not worker_passed[key]],
                'Receipt failed-fit roster differs')
        workers.append((label,root,receipt,origin,transfer))
    require(len(owners) == 216 and set(owners) == {s+'|'+k for s in SCENARIOS for k in expected}, 'Incomplete scenario-fit ownership')
    # Destination checks precede any file transfer. Different results are never overwritten.
    for scenario,path,meta in sources:
        for source in [path,path.with_suffix('.npz')]:
            dest=a.out_dir/scenario/'fits'/source.name
            require(not dest.exists() or sha(dest)==sha(source), 'Existing destination differs')
    for scenario,path,meta in sources:
        for source in [path,path.with_suffix('.npz')]:
            keep(source,a.out_dir/scenario/'fits'/source.name)
    for label,root,receipt,origin,transfer in workers:
        dest=a.out_dir/receipt['scenario_id']/'execution'/label
        for source in root.rglob('*'):
            if source.is_file() and 'fits' not in source.relative_to(root).parts:
                keep(source,dest/source.relative_to(root))
        for source in [root.parent.parent/'artifact_metadata.json',root.parent.parent/'retrieval_receipt.json']:
            keep(source,dest/source.name)
        for dirname in ['v13_prepared','v15_prepared']:
            for source in (root.parent/dirname).rglob('*'):
                if source.is_file(): keep(source,dest/dirname/source.relative_to(root.parent/dirname))
    failed = [s+'|'+m['fit_key'] for s,p,m in sources if not m['diagnostics']['passed']]
    source_info = {s+'|'+m['fit_key']:dict(owner=owners[s+'|'+m['fit_key']],
                   metadata_sha256=sha(p),posterior_sha256=m['posterior_npz_sha256'],
                   passed=m['diagnostics']['passed']) for s,p,m in sources}
    summary = dict(status='COMPLETE_ALL216_DIAGNOSTICS_PASSED' if not failed else 'COMPLETE_WITH_DIAGNOSTIC_FAILURES',
                   expected_fits=216,completed_fits=len(sources),full_fits=6,cv_fits=210,
                   failed_fit_keys=failed,diagnostic_repair_fits=sum(len(m['attempts'])>1 for s,p,m in sources),
                   completed_attempts=sum(len(m['attempts']) for s,p,m in sources),
                   owner_count=len(workers),ci_run_id=a.run_id,ci_commit=a.run_commit,
                   owner_by_fit=owners,source_posteriors=source_info,scenario_offset_sha256=offset_pins,
                   fit_reuse=False,result_selection='All frozen owners retained; no score-based selection',
                   merger_sha256=sha(__file__),**pins)
    for scenario in SCENARIOS:
        subset=[m for s,p,m in sources if s==scenario]
        dump(a.out_dir/scenario/'merge_receipt.json',dict(scenario_id=scenario,expected_fits=72,
             completed_fits=len(subset),failed_fit_keys=[m['fit_key'] for m in subset if not m['diagnostics']['passed']],
             parent_ci_run_id=a.run_id,parent_ci_commit=a.run_commit,**pins))
    dump(a.out_dir/'merge_receipt.json',summary)
    for source in a.ci_root.glob('upstream_run_*.json'):
        keep(source,a.out_dir/'execution'/source.name)
    if (a.ci_root/'artifact_retrieval_manifest.json').exists():
        keep(a.ci_root/'artifact_retrieval_manifest.json',a.out_dir/'execution/artifact_retrieval_manifest.json')
    print(json.dumps({k:summary[k] for k in ['status','completed_fits','completed_attempts','diagnostic_repair_fits','failed_fit_keys']},ensure_ascii=False))

if __name__ == '__main__':
    main()
