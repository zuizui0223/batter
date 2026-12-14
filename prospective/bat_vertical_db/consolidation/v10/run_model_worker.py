#!/usr/bin/env python3
"""Run one frozen model across all frozen CV jobs in an isolated directory.

Execution is partitioned by model.  The model producer is imported unchanged;
its main() is called with its existing --models option.  No function is replaced.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
from run_cv_shard import FROZEN_SOURCE_SHA, FROZEN_CONTRACT_SHA, sha, require, copy_identical_or_new

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--source-result-dir', type=Path, required=True)
    ap.add_argument('--result-dir', type=Path, required=True)
    ap.add_argument('--model', type=int, choices=range(5), required=True)
    ap.add_argument('--prepare-only', action='store_true')
    args = ap.parse_args()
    source = args.source_result_dir.resolve()
    out = args.result_dir.resolve()
    require(source != out, 'Worker and source result directories must differ')
    require(sha(HERE / 'run_models.py') == FROZEN_SOURCE_SHA, 'Frozen model source changed')
    require(sha(HERE / 'CONTRACT.json') == FROZEN_CONTRACT_SHA, 'Frozen contract changed')
    import run_models as runner
    require(runner.SOURCE_SHA == FROZEN_SOURCE_SHA, 'Imported model source mismatch')
    data = runner.load_inputs(args.input_dir)
    jobs, _ = runner.build_jobs(args.input_dir, data)
    require(len(jobs) == 28, 'Frozen 28 training sets required')
    prior_path = source / 'prior_predictive.json'
    prior = json.loads(prior_path.read_text())
    require(prior['source_code_sha256'] == FROZEN_SOURCE_SHA and prior['contract_sha256'] == FROZEN_CONTRACT_SHA, 'Prior pins differ')
    require(prior['implementation_checks']['passed'] is True, 'Prior implementation gate failed')
    prerequisites = [prior_path]
    prerequisite_receipt = []
    for m in range(5):
        key = f'full_M{m}_all99'
        path = source / 'fits' / (key + '.json')
        metadata = json.loads(path.read_text())
        require(metadata['state'] == 'completed' and metadata['kind'] == 'full', f'{key}: full fit is incomplete')
        require(metadata['fit_key'] == key and metadata['model'] == f'M{m}', f'{key}: identity differs')
        require(metadata['diagnostics']['passed'] is True, f'{key}: diagnostics failed')
        require(metadata['source_code_sha256'] == FROZEN_SOURCE_SHA and metadata['contract_sha256'] == FROZEN_CONTRACT_SHA, f'{key}: pins differ')
        require(set(metadata['train_pair_ids']) == set(metadata['test_pair_ids']) == set(data['ids']), f'{key}: full cohort differs')
        require(metadata['fold_ids'] == [], f'{key}: unexpected CV identifiers')
        require(metadata['posterior_npz'] == key + '.npz', f'{key}: posterior path differs')
        posterior = source / 'fits' / metadata['posterior_npz']
        require(sha(posterior) == metadata['posterior_npz_sha256'], f'{key}: posterior digest differs')
        prerequisites.extend([posterior, path])
        prerequisite_receipt.append({'fit_key': key, 'metadata_sha256': sha(path), 'posterior_npz_sha256': sha(posterior)})
    # Reuse already completed fits for this model from the quiescent source.
    # Resume means retaining completed posterior files, never recycling sampler
    # adaptation or initial states for a different fit.
    resumed_cv = []
    for job in jobs:
        key = f'cv_M{args.model}_{job["tag"]}'
        path = source / 'fits' / (key + '.json')
        if not path.exists():
            continue
        metadata = json.loads(path.read_text())
        require(metadata['state'] == 'completed' and metadata['kind'] == 'cv', f'{key}: incomplete CV metadata')
        require(metadata['fit_key'] == key and metadata['model'] == f'M{args.model}', f'{key}: CV identity differs')
        require(metadata['source_code_sha256'] == FROZEN_SOURCE_SHA and metadata['contract_sha256'] == FROZEN_CONTRACT_SHA, f'{key}: CV pins differ')
        for field in ['train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes']:
            require(sorted(metadata[field]) == sorted(job[field]), f'{key}: CV {field} differs')
        require(metadata['posterior_npz'] == key + '.npz', f'{key}: CV posterior path differs')
        posterior = source / 'fits' / metadata['posterior_npz']
        require(sha(posterior) == metadata['posterior_npz_sha256'], f'{key}: CV posterior digest differs')
        prerequisites.extend([posterior, path])
        resumed_cv.append({'fit_key': key, 'metadata_sha256': sha(path), 'posterior_npz_sha256': sha(posterior), 'diagnostics_passed': metadata['diagnostics']['passed']})
    out.mkdir(parents=True, exist_ok=True)
    for path in prerequisites:
        copy_identical_or_new(path, out / path.relative_to(source))
    receipt = {
        'purpose': 'Execution-only partition by model using existing frozen CLI',
        'model': f'M{args.model}',
        'source_code_sha256': FROZEN_SOURCE_SHA,
        'contract_sha256': FROZEN_CONTRACT_SHA,
        'orchestrator_sha256': sha(Path(__file__)),
        'execution_helpers_sha256': sha(HERE / 'run_cv_shard.py'),
        'source_result_dir': str(source), 'worker_result_dir': str(out),
        'selected_tags': [j['tag'] for j in jobs],
        'selected_fit_keys': [f'cv_M{args.model}_{j["tag"]}' for j in jobs],
        'selected_jobs': jobs,
        'prerequisites': prerequisite_receipt,
        'completed_source_cv_reused': resumed_cv,
        'prior_predictive_sha256': sha(prior_path),
        'model_implementation_modified': False,
        'producer_functions_overridden': False,
        'posterior_or_adaptation_reused_for_cv': False,
        'merge_requires_quiescent_destination': True,
    }
    receipt_path = out / 'execution_model_receipt.json'
    if receipt_path.exists():
        require(json.loads(receipt_path.read_text()) == receipt, 'Execution model receipt changed on resume')
    else:
        runner.dump(receipt_path, receipt)
    print(json.dumps({'event': 'MODEL_WORKER_PREPARED', 'model': args.model, 'n_jobs': len(jobs)}), flush=True)
    if args.prepare_only:
        return
    original_argv = sys.argv
    try:
        sys.argv = ['run_models.py', '--input-dir', str(args.input_dir.resolve()), '--result-dir', str(out), '--stage', 'cv', '--cv-mode', 'all', '--models', str(args.model)]
        runner.main()
    finally:
        sys.argv = original_argv
    print(json.dumps({'event': 'MODEL_WORKER_EXECUTION_FINISHED', 'model': args.model}), flush=True)


if __name__ == '__main__':
    main()
