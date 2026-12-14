#!/usr/bin/env python3
"""Run a pinned, disjoint half of one model's remaining CV jobs on Actions.

Authentic full-fit metadata is a prerequisite for the unchanged CV entry point.
Full posterior bytes are deliberately absent and never replaced by fake files.
Only build_jobs enumeration changes; model, seed, warmup and gates are unchanged.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys
import traceback

HERE = Path(__file__).resolve().parent
SOURCE_SHA = '8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71'
CONTRACT_SHA = 'ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def write_json(path, value):
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def copy_identical(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        check(sha(source) == sha(destination), 'Existing prerequisite differs: ' + str(destination))
    else:
        shutil.copyfile(source, destination)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--result-dir', type=Path, required=True)
    ap.add_argument('--model', type=int, choices=[1, 2, 3, 4], required=True)
    ap.add_argument('--chunk', type=int, choices=[0, 1], required=True)
    ap.add_argument('--prepare-only', action='store_true')
    args = ap.parse_args()
    check(sha(HERE / 'run_models.py') == SOURCE_SHA, 'Frozen model source changed')
    check(sha(HERE / 'CONTRACT.json') == CONTRACT_SHA, 'Frozen model contract changed')
    manifest_path = HERE / 'pending_ci_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    check(manifest['source_code_sha256'] == SOURCE_SHA and manifest['contract_sha256'] == CONTRACT_SHA,
          'Pending manifest source/contract differs')
    check(sha(HERE / 'requirements.txt') == manifest['requirements_sha256'], 'Requirements pin differs')
    prereq = HERE / 'ci_prerequisites'
    prior_path, runtime_path = prereq / 'prior_predictive.json', prereq / 'runtime.json'
    check(sha(prior_path) == manifest['prior_predictive_sha256'], 'Prior receipt pin differs')
    check(sha(runtime_path) == manifest['runtime_sha256'], 'Recorded runtime pin differs')
    runtime = json.loads(runtime_path.read_text())
    expected_python = '.'.join(runtime['python'].split('.')[:2])
    check(f'{sys.version_info.major}.{sys.version_info.minor}' == expected_python, 'Python major.minor differs')
    prior = json.loads(prior_path.read_text())
    check(prior['source_code_sha256'] == SOURCE_SHA and prior['contract_sha256'] == CONTRACT_SHA,
          'Prior producer pins differ')
    check(prior['implementation_checks']['passed'] is True, 'Prior implementation checks did not pass')
    inp = args.input_dir.resolve()
    if not (inp / 'capture_gedi_core_n5.csv').is_file():
        matches = list(inp.rglob('capture_gedi_core_n5.csv'))
        check(len(matches) == 1, 'Downloaded artifact must contain one unambiguous core roster')
        inp = matches[0].parent
    import run_models as runner
    check(runner.SOURCE_SHA == SOURCE_SHA, 'Imported producer source differs')
    data = runner.load_inputs(inp)
    original_build_jobs = runner.build_jobs
    all_jobs, unsupported = original_build_jobs(inp, data)
    by_tag = {j['tag']: j for j in all_jobs}
    check(len(by_tag) == len(all_jobs) == 28, 'Expected frozen 28 unique training sets')
    model = f'M{args.model}'
    requested = manifest['pending_by_model'][model]
    check(isinstance(requested, list) and len(requested) == len(set(requested)), 'Duplicate pending tags')
    check(set(requested) <= set(by_tag), 'Pending manifest contains an unknown training tag')
    ordered = sorted(requested)
    tags = [tag for i, tag in enumerate(ordered) if i % 2 == args.chunk]
    selected = [by_tag[tag] for tag in tags]
    selected_keys = [f'cv_{model}_{tag}' for tag in tags]
    out = args.result_dir.resolve()
    (out / 'fits').mkdir(parents=True, exist_ok=True)
    full_receipts = []
    for m in range(5):
        key = f'full_M{m}_all99'
        path = prereq / (key + '.json')
        checksum = sha(path)
        check(checksum == manifest['prerequisite_metadata_sha256'][path.name], 'Full metadata digest differs: ' + key)
        metadata = json.loads(path.read_text())
        check(metadata['state'] == 'completed' and metadata['kind'] == 'full', 'Incomplete full prerequisite: ' + key)
        check(metadata['fit_key'] == key and metadata['model'] == f'M{m}', 'Full prerequisite identity differs')
        check(metadata['diagnostics']['passed'] is True, 'Full prerequisite failed diagnostics: ' + key)
        check(metadata['source_code_sha256'] == SOURCE_SHA and metadata['contract_sha256'] == CONTRACT_SHA,
              'Full prerequisite producer pins differ: ' + key)
        for field in ['train_pair_ids', 'test_pair_ids']:
            check(len(metadata[field]) == len(set(metadata[field])) == 99 and set(metadata[field]) == set(data['ids']),
                  'Full prerequisite roster differs: ' + key)
        check(metadata['fold_ids'] == [] and metadata['posterior_npz'] == key + '.npz', 'Full prerequisite role differs')
        check(bool(re.fullmatch(r'[0-9a-f]{64}', metadata['posterior_npz_sha256'])), 'Missing authentic posterior reference')
        check(not (out / 'fits' / metadata['posterior_npz']).exists(), 'Full posterior bytes are not part of this CI prerequisite')
        copy_identical(path, out / 'fits' / path.name)
        full_receipts.append(dict(fit_key=key, metadata_sha256=checksum,
                                  retained_original_posterior_sha256=metadata['posterior_npz_sha256'],
                                  posterior_bytes_present_in_ci=False))
    copy_identical(prior_path, out / 'prior_predictive.json')
    existing = {p.stem for p in (out / 'fits').glob('cv_*.json')}
    check(existing <= set(selected_keys), 'Output contains a CV job assigned to another worker')
    note = ('CI CV execution prerequisites\n\n'
            'Five authentic full-fit JSON metadata records were verified against the frozen manifest.\n'
            'Their posterior files remain in the original result package. No placeholder posterior was created.\n'
            'The unchanged producer uses these completed diagnostic records only for its stage=cv gate;\n'
            'each selected CV fit receives fresh adaptation and its original deterministic seed.\n'
            'Uploaded artifacts exclude all five prerequisite full-fit JSON records. Their hashes are\n'
            'listed in ci_execution_receipt.json; only real newly produced CV files are included.\n')
    (out / 'CI_PREREQUISITE_NOTE.txt').write_text(note)
    execution = dict(status='PREPARED', model=model, chunk=args.chunk, chunks_per_model=2,
        selected_tags=tags, selected_fit_keys=selected_keys, selected_jobs=selected,
        all_pending_model_tags=ordered, partition_rule='sorted pending tags; index modulo 2',
        pending_manifest_sha256=sha(manifest_path), source_code_sha256=SOURCE_SHA,
        contract_sha256=CONTRACT_SHA, requirements_sha256=manifest['requirements_sha256'],
        wrapper_sha256=sha(Path(__file__)), prior_predictive_sha256=sha(prior_path),
        recorded_runtime_sha256=sha(runtime_path), python_major_minor=expected_python,
        prerequisites=full_receipts, full_posteriors_used_for_initialization=False,
        full_metadata_only_prerequisite=True, only_producer_override='build_jobs enumeration',
        model_implementation_modified=False, diagnostic_gates_modified=False,
        github_run_id=os.environ.get('GITHUB_RUN_ID'), github_job=os.environ.get('GITHUB_JOB'),
        github_sha=os.environ.get('GITHUB_SHA'), expected_fit_count=len(selected_keys))
    write_json(out / 'ci_execution_receipt.json', execution)
    print(json.dumps({'event':'PENDING_CI_PREPARED','model':model,'chunk':args.chunk,'selected_tags':tags}), flush=True)
    if args.prepare_only:
        return
    old_argv = sys.argv
    error = None
    try:
        # This is the sole override. The producer's numerical implementation and
        # its run() closure, deterministic seeds, two attempts and gates are intact.
        runner.build_jobs = lambda _inp, _data: (selected, unsupported)
        sys.argv = ['run_models.py','--input-dir',str(inp),'--result-dir',str(out),
                    '--stage','cv','--cv-mode','all','--models',str(args.model)]
        runner.main()
    except BaseException as exc:
        error = {'type':type(exc).__name__,'message':str(exc)}
        traceback.print_exc()
    finally:
        runner.build_jobs, sys.argv = original_build_jobs, old_argv
    completed, invalid = [], []
    for job in selected:
        key = f'cv_{model}_{job["tag"]}'
        path = out / 'fits' / (key + '.json')
        if not path.exists():
            continue
        try:
            metadata = json.loads(path.read_text())
            check(metadata['state'] == 'completed' and metadata['kind'] == 'cv', 'Incomplete CV state')
            check(metadata['fit_key'] == key and metadata['model'] == model, 'CV identity differs')
            check(metadata['source_code_sha256'] == SOURCE_SHA and metadata['contract_sha256'] == CONTRACT_SHA,
                  'CV producer pins differ')
            for field in ['train_pair_ids','test_pair_ids','fold_ids','modes']:
                check(sorted(metadata[field]) == sorted(job[field]), 'CV membership differs: ' + field)
            check(metadata['posterior_npz'] == key + '.npz', 'CV posterior filename differs')
            posterior = out / 'fits' / metadata['posterior_npz']
            check(sha(posterior) == metadata['posterior_npz_sha256'], 'CV posterior hash differs')
            check(isinstance(metadata['diagnostics']['passed'], bool), 'CV diagnostic flag is not boolean')
            completed.append(dict(fit_key=key, metadata_sha256=sha(path), posterior_npz_sha256=sha(posterior),
                                  diagnostics_passed=metadata['diagnostics']['passed'], attempts=len(metadata['attempts'])))
        except (OSError, ValueError, KeyError) as exc:
            invalid.append({'fit_key':key,'error':str(exc)})
    complete = len(completed) == len(selected_keys) and not invalid and error is None
    failed = [r['fit_key'] for r in completed if not r['diagnostics_passed']]
    execution.update(status=('COMPLETE_ALL_DIAGNOSTICS_PASSED' if complete and not failed else
                             'COMPLETE_WITH_NUMERICAL_GATE_FAILURE' if complete else 'INCOMPLETE_OR_EXECUTION_ERROR'),
                     completed_fit_count=len(completed), completed_fits=completed,
                     diagnostic_failed_fit_keys=failed, invalid_fits=invalid, execution_error=error,
                     missing_fit_keys=sorted(set(selected_keys)-{r['fit_key'] for r in completed}),
                     all_selected_completed=complete)
    write_json(out / 'ci_execution_receipt.json', execution)
    print(json.dumps({'event':'PENDING_CI_FINISHED','model':model,'chunk':args.chunk,
                      'status':execution['status'],'completed':len(completed),'expected':len(selected_keys),
                      'diagnostic_failed':failed}), flush=True)
    if not complete or failed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
