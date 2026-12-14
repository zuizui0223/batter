#!/usr/bin/env python3
"""Collect the fixed four local full fits and sixteen CI partitions once."""
from __future__ import annotations
import argparse, collections, hashlib, json, shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELS = ['B', 'T', 'D', 'TD']

def require(value, message):
    if not value: raise ValueError(message)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def read(path):
    return json.loads(Path(path).read_text())

def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+'\n')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--design-dir', type=Path, required=True)
    ap.add_argument('--full-root', type=Path, required=True, help='Parent of v13_full_B etc.')
    ap.add_argument('--ci-root', type=Path, required=True)
    ap.add_argument('--out-dir', type=Path, required=True)
    ap.add_argument('--run-id', type=int, required=True)
    ap.add_argument('--run-commit', required=True)
    a = ap.parse_args()
    design = read(a.design_dir/'design_manifest.json')
    contract = read(HERE/'CONTRACT.json')
    pins = dict(contract_sha256=sha(HERE/'CONTRACT.json'), source_code_sha256=contract['source_code_sha256'],
                design_manifest_sha256=sha(a.design_dir/'design_manifest.json'))
    require(pins['design_manifest_sha256'] == contract['design_manifest_sha256'], 'Changed design')
    jobs = sorted(design['jobs'], key=lambda j: j['tag'])
    ids = design['numerical_universe']['pair_ids']
    expected = {f'full_{m}_all109': dict(train_pair_ids=ids, test_pair_ids=ids, fold_ids=[], modes=[])
                for m in MODELS}
    expected.update({f"cv_{m}_{job['tag']}": job for job in jobs for m in MODELS})
    sources = []
    receipts = []
    source_runs = {}
    for model in MODELS:
        root = a.full_root/f'v13_full_{model}'
        receipt = read(root/'execution_receipt.json')
        keys = [f'full_{model}_all109']
        require(receipt['stage'] == 'full' and receipt['models'] == [model] and receipt['selected_fit_keys'] == keys,
                'Changed full fit ownership')
        require(receipt['completed_fit_keys'] == keys, 'Incomplete full fit owner')
        receipts.append((f'local_{model}', root, receipt))
    ci_receipts = sorted(a.ci_root.rglob('execution_receipt.json'))
    require(len(ci_receipts) == 16, 'Expected sixteen CI receipts')
    seen = set()
    for path in ci_receipts:
        root = path.parent
        receipt = read(path)
        require(receipt['stage'] == 'cv' and len(receipt['models']) == 1 and receipt['models'][0] in MODELS,
                'Unknown CI model owner')
        model = receipt['models'][0]; shard = receipt['shard']
        require(receipt['shards'] == 4 and shard in range(4) and (model, shard) not in seen,
                'Duplicate or invalid CI shard')
        seen.add((model, shard))
        keys = [f"cv_{model}_{job['tag']}" for i, job in enumerate(jobs) if i % 4 == shard]
        require(receipt['selected_fit_keys'] == receipt['completed_fit_keys'] == keys, 'CI assignment/completion differs')
        origin = read(root.parent.parent/'artifact_metadata.json')
        transfer = read(root.parent.parent/'retrieval_receipt.json')
        require(origin['run_id'] == transfer['run_id'] == a.run_id
                and origin['head_sha'] == transfer['head_sha'] == a.run_commit,
                'Artifact belongs to an unassigned execution run')
        require(origin['artifact']['id'] == transfer['artifact_id']
                and transfer['status'] == 'MATERIALIZED_AND_CRC_VERIFIED', 'Artifact retrieval identity failed')
        delivery = read(root.parent/'v13_prepared/materialization_receipt.json')
        require(delivery['status'] == 'EXACT_CANONICAL_DESIGN_DELIVERED'
                and delivery['design_manifest_sha256'] == pins['design_manifest_sha256']
                and delivery['contract_sha256'] == pins['contract_sha256'], 'Canonical delivery provenance failed')
        require(sha(root.parent/'v13_prepared/design_manifest.json') == pins['design_manifest_sha256'],
                'Canonical design bytes differ')
        input_delivery = read(root.parent/'v13_prepared/input_delivery_receipt.json')
        require(input_delivery['status'] == 'EXACT_FROZEN_INPUT_BYTES_DELIVERED'
                and input_delivery['input_file_count'] == len(design['input_pins'])
                and input_delivery['input_sha256'] == design['input_pins']
                and input_delivery['design_manifest_sha256'] == pins['design_manifest_sha256']
                and input_delivery['contract_sha256'] == pins['contract_sha256']
                and input_delivery['materializer_sha256'] == sha(HERE/'materialize_frozen_inputs.py')
                and input_delivery['payload_sha256'] == sha(HERE/'frozen_inputs.zip.b64')
                and input_delivery['data_or_model_amended'] is False,
                'Canonical input delivery provenance failed')
        source_runs[f'ci_{model}_shard{shard}'] = dict(run_id=a.run_id, head_sha=a.run_commit,
              artifact_id=transfer['artifact_id'], archive_sha256=transfer['zip_sha256'])
        receipts.append((f'ci_{model}_shard{shard}', root, receipt))
    owners = {}
    for label, root, receipt in receipts:
        require(all(receipt[k] == value for k, value in pins.items()), 'Receipt provenance differs: '+label)
        require(receipt['status'].startswith('COMPLETE_'), 'Worker did not finish: '+label)
        paths = sorted((root/'fits').glob('*.json'))
        require({p.stem for p in paths} == set(receipt['selected_fit_keys']), 'Extra/missing fit metadata: '+label)
        for path in paths:
            meta = read(path); key = path.stem
            require(key in expected and key not in owners, 'Unexpected or duplicate fit owner: '+key)
            require(meta['fit_key'] == key and meta['state'] == 'completed' and type(meta['diagnostics']['passed']) is bool,
                    'Invalid fit identity/diagnostic state')
            require(all(meta[k] == value for k, value in pins.items()), 'Fit provenance differs: '+key)
            for field in ['train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes']:
                require(meta[field] == expected[key][field], 'Fit membership differs: '+key+' '+field)
            require(meta['posterior_npz'] == key+'.npz' and sha(path.with_suffix('.npz')) == meta['posterior_npz_sha256'],
                    'Posterior identity/hash differs')
            owners[key] = label
            sources.append((path, meta))
    require(set(owners) == set(expected) and len(owners) == 144, 'Not all144 fixed owners completed')
    # Validate every existing destination before writing; never replace a different result.
    for path, meta in sources:
        for source in [path, path.with_suffix('.npz')]:
            destination = a.out_dir/'fits'/source.name
            require(not destination.exists() or sha(destination) == sha(source), 'Destination contains another posterior')
    (a.out_dir/'fits').mkdir(parents=True, exist_ok=True)
    for path, meta in sources:
        for source in [path, path.with_suffix('.npz')]:
            destination = a.out_dir/'fits'/source.name
            if not destination.exists(): shutil.copy2(source, destination)
    for label, root, receipt in receipts:
        dest = a.out_dir/'execution'/label
        dest.mkdir(parents=True, exist_ok=True)
        for name in ['execution_receipt.json','prior_predictive.json','runtime.json','job_manifest.json','execution.log']:
            source = root/name
            if source.is_file(): shutil.copy2(source, dest/name)
        for p in sorted((root/'attempts').glob('*.json')):
            (dest/'attempts').mkdir(exist_ok=True);shutil.copy2(p, dest/'attempts'/p.name)
        if label.startswith('local_'):
            log = a.full_root/(f'v13_full_{label[6:]}.log')
            if log.exists(): shutil.copy2(log, dest/'execution.log')
        else:
            for name in ['artifact_metadata.json','retrieval_receipt.json']:
                shutil.copy2(root.parent.parent/name, dest/name)
            prepared = root.parent/'v13_prepared'
            for source in prepared.glob('*.json'):
                (dest/'source_preparation').mkdir(exist_ok=True)
                shutil.copy2(source, dest/'source_preparation'/source.name)
    for p in [a.ci_root/'artifact_retrieval_manifest.json', *a.ci_root.glob('upstream_run_*.json')]:
        if p.exists(): shutil.copy2(p, a.out_dir/'execution'/p.name)
    if (a.ci_root/'preflight_stops').exists():
        shutil.copytree(a.ci_root/'preflight_stops', a.out_dir/'execution'/'preflight_stops', dirs_exist_ok=True)
    failed = [meta['fit_key'] for _, meta in sources if not meta['diagnostics']['passed']]
    record = dict(status='COMPLETE_ALL144_DIAGNOSTICS_PASSED' if not failed else 'COMPLETE_WITH_DIAGNOSTIC_FAILURES',
                  expected_fits=144, completed_fits=144, local_full_fits=4, ci_cv_fits=140,
                  failed_fit_keys=failed, ci_run_id=a.run_id, ci_commit=a.run_commit,
                  ci_worker_sources=source_runs,
                  owner_count=20, diagnostic_repair_fits=sum(len(m['attempts']) > 1 for _, m in sources),
                  owner_by_fit=owners, **pins,
                  source_posteriors={m['fit_key']:dict(owner=owners[m['fit_key']], metadata_sha256=sha(p),
                                       posterior_sha256=m['posterior_npz_sha256'], passed=m['diagnostics']['passed']) for p,m in sources},
                  result_selection='All frozen owners retained; no substitution, selective completion, or retrospective scoring choice',
                  merger_sha256=sha(Path(__file__)))
    dump(a.out_dir/'merge_receipt.json', record)
    print(json.dumps({k:record[k] for k in ['status','completed_fits','diagnostic_repair_fits','failed_fit_keys']}, ensure_ascii=False))

if __name__ == '__main__': main()
