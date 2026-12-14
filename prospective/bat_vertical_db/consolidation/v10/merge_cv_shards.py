#!/usr/bin/env python3
"""Merge completed CV shard outputs only when the destination runner is stopped.

The explicit quiescence flag is an operator assertion, not process detection.
The original producer has no shared lock, so logs cannot prove write exclusion.
Never use this tool concurrently with a runner writing the destination.
With --mode-only leave_landscape, source workers may continue writing other
fits: only already completed, immutable files from the complete9-job phase
are imported. All selected worker rosters remain checked against the manifest.
"""
from __future__ import annotations
import argparse
import datetime as dt
import json
from pathlib import Path
from run_cv_shard import FROZEN_SOURCE_SHA, FROZEN_CONTRACT_SHA, sha, require, copy_identical_or_new


def validate_metadata(path, expected_key, expected_job=None):
    metadata = json.loads(path.read_text())
    require(metadata['state'] == 'completed' and metadata['kind'] == 'cv', f'{path}: not completed CV')
    require(metadata['fit_key'] == expected_key, f'{path}: fit identity differs')
    require(metadata['model'] == expected_key.split('_', 2)[1], f'{path}: model identity differs')
    require(metadata['source_code_sha256'] == FROZEN_SOURCE_SHA, f'{path}: model source differs')
    require(metadata['contract_sha256'] == FROZEN_CONTRACT_SHA, f'{path}: contract differs')
    require(metadata['posterior_npz'] == expected_key + '.npz', f'{path}: posterior path differs')
    require(isinstance(metadata['diagnostics']['passed'], bool), f'{path}: missing diagnostic decision')
    posterior = path.parent / metadata['posterior_npz']
    require(posterior.exists() and sha(posterior) == metadata['posterior_npz_sha256'], f'{path}: posterior digest differs')
    if expected_job is not None:
        for key in ['train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes']:
            require(sorted(metadata[key]) == sorted(expected_job[key]), f'{path}: job {key} differs')
    return metadata, posterior


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-result-dir', type=Path, action='append', required=True)
    ap.add_argument('--destination-result-dir', type=Path, required=True)
    ap.add_argument('--destination-quiescent', action='store_true', help='Required assertion: no process can write destination during merge.')
    ap.add_argument('--mode-only', choices=['leave_landscape'], help='Import only the complete9-job leave-landscape phase per model; do not import strict-mode outputs.')
    args = ap.parse_args()
    require(args.destination_quiescent, 'Stop or finish the destination runner first; then explicitly assert --destination-quiescent')
    destination = args.destination_result_dir.resolve()
    require((destination / 'job_manifest.json').exists(), 'Destination full job manifest is required')
    destination_manifest = json.loads((destination / 'job_manifest.json').read_text())
    require(destination_manifest['contract_sha256'] == FROZEN_CONTRACT_SHA, 'Destination contract differs')
    require(destination_manifest['unique_cv_training_sets'] == 28, 'Destination must retain complete28-training-set manifest')
    canonical_jobs = {j['tag']: j for j in destination_manifest['jobs']}
    require(len(canonical_jobs) == len(destination_manifest['jobs']) == 28, 'Destination canonical job roster differs')
    candidates = []
    seen = set()
    shard_receipts = []
    for source in args.source_result_dir:
        source = source.resolve()
        require(source != destination, 'Source equals destination')
        receipt_path = source / 'execution_model_receipt.json'
        if not receipt_path.exists():
            receipt_path = source / 'execution_shard_receipt.json'
        receipt = json.loads(receipt_path.read_text())
        require(receipt['source_code_sha256'] == FROZEN_SOURCE_SHA and receipt['contract_sha256'] == FROZEN_CONTRACT_SHA, 'Shard pins differ')
        require(len(receipt['selected_fit_keys']) == len(set(receipt['selected_fit_keys'])), 'Duplicate fit keys in worker receipt')
        declared_jobs = {j['tag']: j for j in receipt['selected_jobs']}
        require(len(declared_jobs) == len(receipt['selected_jobs']), 'Duplicate job tags in worker receipt')
        require(sorted(receipt['selected_tags']) == sorted(declared_jobs), 'Worker selected tags differ from declared jobs')
        for tag, job in declared_jobs.items():
            require(tag in canonical_jobs, f'{source}: noncanonical declared job tag')
            for field in ['train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes']:
                require(sorted(job[field]) == sorted(canonical_jobs[tag][field]), f'{source}: declared {tag} {field} differs')
        models = [receipt['model']] if 'model' in receipt else receipt['models']
        require(len(models) == len(set(models)) and set(models) <= {'M0','M1','M2','M3','M4'}, 'Worker model roster differs')
        if 'model' in receipt:
            require(set(declared_jobs) == set(canonical_jobs), f'{source}: model worker does not declare all28 canonical jobs')
        expected = set(receipt['selected_fit_keys'])
        require(expected == {f'cv_{model}_{tag}' for model in models for tag in declared_jobs}, 'Worker complete fit roster differs from models and jobs')
        scoped_expected = expected
        if args.mode_only:
            require('model' in receipt, '--mode-only requires a full-roster model worker receipt')
            scoped_expected = {key for key in expected if args.mode_only in canonical_jobs[key.split('_', 2)[2]]['modes']}
            require(len(scoped_expected) == 9, f'{source}: scoped phase must contain exactly9 canonical training sets')
        actual = {p.stem for p in (source / 'fits').glob('cv_*.json')}
        require(actual <= expected, f'{source}: worker contains unexpected fit metadata')
        if args.mode_only:
            require(scoped_expected <= actual, f'{source}: {args.mode_only} phase is incomplete; all9 completed fit metadata files are required')
        else:
            require(actual == expected, f'{source}: shard is incomplete or contains unexpected fits')
        require(not (seen & expected), 'Worker source rosters overlap')
        seen.update(expected)
        ignored = []
        for key in sorted(actual):
            tag = key.split('_', 2)[2]
            path = source / 'fits' / (key + '.json')
            metadata, posterior = validate_metadata(path, key, canonical_jobs[tag])
            if key in scoped_expected:
                # Completed failed-gate fits are imported too. Selection is by
                # frozen mode only, never by fit quality or observed scores.
                candidates.append((key, path, posterior, metadata))
            else:
                ignored.append(key)
        shard_receipts.append({'path': str(receipt_path), 'sha256': sha(receipt_path), 'worker': receipt.get('model', receipt.get('shard')), 'declared_full_roster_count': len(expected), 'source_completed_metadata_count_at_scan': len(actual), 'scoped_expected_fit_keys': sorted(scoped_expected), 'validated_but_not_imported_fit_keys': ignored})
    # Validate every source and every existing destination before writing anything.
    status = []
    to_copy = []
    for key, metadata_path, posterior_path, metadata in candidates:
        target_json = destination / 'fits' / metadata_path.name
        target_npz = destination / 'fits' / posterior_path.name
        require(target_json.exists() == target_npz.exists(), f'{key}: partial destination pair; no overwrite or repair attempted')
        if target_json.exists():
            existing, _ = validate_metadata(target_json, key, canonical_jobs[key.split('_', 2)[2]])
            status.append({'fit_key': key, 'action': 'kept_existing_destination', 'identical_posterior': existing['posterior_npz_sha256'] == metadata['posterior_npz_sha256'], 'destination_passed': existing['diagnostics']['passed'], 'worker_passed': metadata['diagnostics']['passed']})
        else:
            to_copy.append((key, metadata_path, posterior_path, metadata))
    for key, metadata_path, posterior_path, metadata in to_copy:
        # NPZ precedes JSON, matching the producer's completed-fit publication rule.
        copy_identical_or_new(posterior_path, destination / 'fits' / posterior_path.name)
        copy_identical_or_new(metadata_path, destination / 'fits' / metadata_path.name)
        validate_metadata(destination / 'fits' / metadata_path.name, key, canonical_jobs[key.split('_', 2)[2]])
        status.append({'fit_key': key, 'action': 'copied_completed_pair', 'destination_passed': metadata['diagnostics']['passed'], 'posterior_npz_sha256': metadata['posterior_npz_sha256']})
    record = {'scope': args.mode_only or 'all_declared_worker_fits', 'selection_rule': 'Frozen mode membership only; completed diagnostic failures included', 'scope_expected_fit_count': len(candidates), 'operator_asserted_destination_quiescent': True, 'source_code_sha256': FROZEN_SOURCE_SHA, 'contract_sha256': FROZEN_CONTRACT_SHA, 'merger_sha256': sha(Path(__file__)), 'source_receipts': shard_receipts, 'fit_actions': status, 'overwrites': 0}
    timestamp = dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    receipt_path = destination / ('shard_merge_receipt_' + timestamp + '.json')
    receipt_path.write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
    print(json.dumps({'status': 'MERGED_INTO_QUIESCENT_DESTINATION', 'scope': args.mode_only or 'all_declared_worker_fits', 'copied': len(to_copy), 'kept_existing': len(status)-len(to_copy), 'receipt': str(receipt_path)}))


if __name__ == '__main__':
    main()
