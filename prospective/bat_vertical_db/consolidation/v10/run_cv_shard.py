#!/usr/bin/env python3
"""Partition execution only; import and run the unchanged frozen model implementation.

Each worker owns a separate result directory.  No sampler, data, prior, fold,
seed, retry rule, or diagnostic rule is changed.  Do not merge while another
process may write the same fit: the original runner has no shared lock.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

HERE = Path(__file__).resolve().parent
FROZEN_SOURCE_SHA = '8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71'
FROZEN_CONTRACT_SHA = 'ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567'
N_SHARDS = 4


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def copy_identical_or_new(source, destination):
    """Atomically publish a prerequisite without ever replacing an existing file."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    expected = sha(source)
    if destination.exists():
        require(sha(destination) == expected, f'Existing prerequisite differs: {destination}')
        return
    fd, name = tempfile.mkstemp(prefix='prerequisite_', dir=destination.parent)
    temp = Path(name)
    try:
        with os.fdopen(fd, 'wb') as target, source.open('rb') as origin:
            shutil.copyfileobj(origin, target)
            target.flush()
            os.fsync(target.fileno())
        require(sha(temp) == expected, 'Copied prerequisite digest differs')
        try:
            os.link(temp, destination)
        except FileExistsError:
            require(sha(destination) == expected, f'Concurrent prerequisite differs: {destination}')
    finally:
        temp.unlink(missing_ok=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--source-result-dir', type=Path, required=True)
    ap.add_argument('--result-dir', type=Path, required=True)
    ap.add_argument('--shard', type=int, choices=range(N_SHARDS), required=True)
    ap.add_argument('--prepare-only', action='store_true', help='Validate and copy prerequisites, write receipt, but run no fits.')
    args = ap.parse_args()
    source = args.source_result_dir.resolve()
    out = args.result_dir.resolve()
    require(source != out, 'Worker and source result directories must differ')
    require(sha(HERE / 'run_models.py') == FROZEN_SOURCE_SHA, 'Frozen model source changed')
    require(sha(HERE / 'CONTRACT.json') == FROZEN_CONTRACT_SHA, 'Frozen contract changed')
    # Import only the pinned implementation; its SOURCE_SHA remains its own file hash.
    import run_models as runner
    require(runner.SOURCE_SHA == FROZEN_SOURCE_SHA, 'Imported model source mismatch')
    data = runner.load_inputs(args.input_dir)
    original_build_jobs = runner.build_jobs
    jobs, unsupported = original_build_jobs(args.input_dir, data)
    strict = sorted((j for j in jobs if 'leave_landscape' not in j['modes']), key=lambda j: j['tag'])
    landscape = [j for j in jobs if 'leave_landscape' in j['modes']]
    require(len(strict) == 19 and len(landscape) == 9, 'Frozen 19 strict / 9 landscape training sets required')
    rosters = [[j['tag'] for i, j in enumerate(strict) if i % N_SHARDS == shard] for shard in range(N_SHARDS)]
    flattened = [tag for roster in rosters for tag in roster]
    require(len(flattened) == len(set(flattened)) == 19, 'Strict shards overlap or omit a tag')
    require(set(flattened) == {j['tag'] for j in strict}, 'Strict shard union differs from full roster')
    selected = [j for j in strict if j['tag'] in set(rosters[args.shard])]
    require(all('leave_landscape' not in j['modes'] for j in selected), 'Landscape job entered strict shard')
    prior_path = source / 'prior_predictive.json'
    prior = json.loads(prior_path.read_text())
    require(prior['source_code_sha256'] == FROZEN_SOURCE_SHA, 'Prior source pin mismatch')
    require(prior['contract_sha256'] == FROZEN_CONTRACT_SHA, 'Prior contract pin mismatch')
    require(prior['implementation_checks']['passed'] is True, 'Prior implementation checks failed')
    prerequisites = [prior_path]
    prerequisite_receipt = []
    for m in range(5):
        key = f'full_M{m}_all99'
        metadata_path = source / 'fits' / (key + '.json')
        metadata = json.loads(metadata_path.read_text())
        require(metadata['state'] == 'completed' and metadata['kind'] == 'full', f'{key}: full fit is not completed')
        require(metadata['fit_key'] == key and metadata['model'] == f'M{m}', f'{key}: identity mismatch')
        require(metadata['diagnostics']['passed'] is True, f'{key}: diagnostics did not pass')
        require(metadata['source_code_sha256'] == FROZEN_SOURCE_SHA, f'{key}: source mismatch')
        require(metadata['contract_sha256'] == FROZEN_CONTRACT_SHA, f'{key}: contract mismatch')
        require(set(metadata['train_pair_ids']) == set(metadata['test_pair_ids']) == set(data['ids']), f'{key}: full cohort mismatch')
        require(metadata['fold_ids'] == [], f'{key}: unexpected CV fold identifiers')
        require(metadata['posterior_npz'] == key + '.npz', f'{key}: posterior filename mismatch')
        posterior_path = source / 'fits' / metadata['posterior_npz']
        require(sha(posterior_path) == metadata['posterior_npz_sha256'], f'{key}: posterior digest mismatch')
        prerequisites.extend([posterior_path, metadata_path])
        prerequisite_receipt.append({'fit_key': key, 'metadata_sha256': sha(metadata_path), 'posterior_npz_sha256': sha(posterior_path)})
    out.mkdir(parents=True, exist_ok=True)
    for path in prerequisites:
        copy_identical_or_new(path, out / path.relative_to(source))
    receipt = {
        'purpose': 'Execution-only deterministic partition of unchanged frozen strict-CV fits',
        'shard': args.shard, 'n_shards': N_SHARDS,
        'source_code_sha256': FROZEN_SOURCE_SHA,
        'contract_sha256': FROZEN_CONTRACT_SHA,
        'orchestrator_sha256': sha(Path(__file__)),
        'source_result_dir': str(source), 'worker_result_dir': str(out),
        'strict_tags_by_shard': rosters,
        'selected_tags': rosters[args.shard],
        'selected_fit_keys': [f'cv_M{m}_{j["tag"]}' for j in selected for m in range(5)],
        'selected_jobs': selected,
        'models': ['M0', 'M1', 'M2', 'M3', 'M4'],
        'prerequisites': prerequisite_receipt,
        'prior_predictive_sha256': sha(prior_path),
        'model_implementation_modified': False,
        'posterior_or_adaptation_reused_for_cv': False,
        'merge_requires_quiescent_destination': True,
    }
    receipt_path = out / 'execution_shard_receipt.json'
    if receipt_path.exists():
        require(json.loads(receipt_path.read_text()) == receipt, 'Execution shard receipt changed on resume')
    else:
        runner.dump(receipt_path, receipt)
    print(json.dumps({'event': 'SHARD_PREPARED', 'shard': args.shard, 'n_jobs': len(selected), 'n_fits': len(selected)*5, 'tags': rosters[args.shard]}), flush=True)
    if args.prepare_only:
        return
    # Only enumeration changes.  The producer's run() and all numerical rules
    # remain byte-for-byte the frozen module; main() creates fresh samplers.
    runner.build_jobs = lambda _inp, _data: (selected, unsupported)
    original_argv = sys.argv
    try:
        sys.argv = ['run_models.py', '--input-dir', str(args.input_dir.resolve()), '--result-dir', str(out), '--stage', 'cv', '--cv-mode', 'strict', '--models', '0,1,2,3,4']
        runner.main()
    finally:
        sys.argv = original_argv
        runner.build_jobs = original_build_jobs
    print(json.dumps({'event': 'SHARD_EXECUTION_FINISHED', 'shard': args.shard}), flush=True)


if __name__ == '__main__':
    main()
