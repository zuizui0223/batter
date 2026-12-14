#!/usr/bin/env python3
"""Read-only audit of the frozen145-fit execution; writes only receipt/CSV.

Incomplete execution is reported honestly.  Diagnostic failures are distinct
from missing outputs and integrity failures.  This does not score predictions,
refit a model, alter a diagnostic rule, or modify any fit file.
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
import os
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE_SHA = '8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71'
CONTRACT_SHA = 'ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567'
SOURCE_COMMIT = '1b42f45b1b9b3abb39adfa1f899a22f2350eeff8'
ORCHESTRATION_COMMIT = '7478258cc364a5c44f77208ff0e90b3014704080'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def extrema(values, operation):
    selected = [float(x) for x in values if finite(x)]
    return operation(selected) if selected else None


def compact_diagnostics(diag):
    return {
        'max_rhat': extrema([diag.get('max_rhat'), diag.get('predictive_max_rhat')], max),
        'min_bulk_ess': extrema([diag.get('min_bulk_ess'), diag.get('predictive_min_bulk_ess')], min),
        'min_tail_ess': extrema([diag.get('min_tail_ess'), diag.get('predictive_min_tail_ess')], min),
        'min_bfmi': extrema(diag.get('bfmi_by_chain', []), min),
        'divergences': diag.get('divergences'),
        'max_treedepth_count': diag.get('max_treedepth_count'),
        'sigmoid_saturated_draw_cells': diag.get('sigmoid_saturated_draw_cells'),
    }


def atomic_text(path, content):
    fd, temporary = tempfile.mkstemp(prefix=path.name+'.', dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(content)
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def log_evidence(path):
    if not path.exists():
        return {'present': False}
    counts = collections.Counter()
    active = {}
    interrupted_text = False
    for line in path.read_text(errors='replace').splitlines():
        interrupted_text |= 'KeyboardInterrupt' in line
        try:
            event = json.loads(line)
        except (ValueError, TypeError):
            continue
        if not isinstance(event, dict):
            continue
        name = event.get('event')
        if name:
            counts[name] += 1
        key = event.get('fit_key')
        if name == 'FIT_START':
            active[key] = {'fit_key': key, 'attempt': event.get('attempt'), 'seed': event.get('seed')}
        elif name in ('FIT_DONE', 'FIT_RESUME'):
            active.pop(key, None)
    return {'present': True, 'path': path.name, 'sha256': sha(path), 'event_counts': dict(counts), 'unfinished_fit_start_events': list(active.values()), 'keyboard_interrupt_text_observed': interrupted_text}



def external_execution_events(path):
    """Preserve coordinator-recorded process events independently of fit gates."""
    base = {
        'present': path.exists(),
        'path': path.name,
        'affects_statistical_diagnostic_failure_counts': False,
        'provenance_scope': 'Coordinator-recorded execution events; preserved verbatim and file-hashed, without inferring an unmeasured exit cause.',
    }
    if not path.exists():
        return dict(base, valid=True, event_count=0, events=[])
    try:
        def reject_constant(value):
            raise ValueError('nonfinite JSON constant '+value)
        payload = json.loads(path.read_text(), parse_constant=reject_constant)
        if isinstance(payload, list):
            events = payload
        elif isinstance(payload, dict):
            events = payload.get('events')
        else:
            raise ValueError('Expected event list or object containing an events list')
        require(isinstance(events, list) and all(isinstance(e, dict) for e in events), 'Execution events must be a list of objects')
        exit_codes = [e.get('observed_exit_code', e.get('exit_code')) for e in events]
        observed_codes = [c for c in exit_codes if isinstance(c, int) and not isinstance(c, bool)]
        return dict(base, valid=True, sha256=sha(path), event_count=len(events),
                    nonzero_exit_event_count=sum(c != 0 for c in observed_codes),
                    exit137_event_count=sum(c == 137 for c in observed_codes),
                    exit130_event_count=sum(c == 130 for c in observed_codes),
                    events=events, source_document=payload)
    except (ValueError, TypeError, OSError) as error:
        # A malformed optional execution log is visible as an audit-log error;
        # it is never converted into a model's sampling diagnostic failure.
        return dict(base, valid=False, sha256=sha(path), error=str(error), events=[])


def collect(result_dir):
    out = Path(result_dir).resolve()
    manifest_path = out/'job_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    require(manifest['contract_sha256'] == CONTRACT_SHA, 'Manifest contract mismatch')
    require(manifest['unique_cv_training_sets'] == len(manifest['jobs']) == 28, 'Expected complete28-training-set manifest')
    jobs = {job['tag']: job for job in manifest['jobs']}
    require(len(jobs) == 28, 'Duplicated training-set tags')
    core_ids = sorted({pid for job in jobs.values() for field in ('train_pair_ids', 'test_pair_ids') for pid in job[field]})
    require(len(core_ids) == 99, 'Manifest does not describe frozen99-row core')
    expected = {}
    for m in range(5):
        expected[f'full_M{m}_all99'] = {'kind': 'full', 'model': f'M{m}', 'train_pair_ids': core_ids, 'test_pair_ids': core_ids, 'fold_ids': [], 'modes': []}
        for tag, job in jobs.items():
            expected[f'cv_M{m}_{tag}'] = dict(job, kind='cv', model=f'M{m}')
    require(len(expected) == 145, 'Expected145 distinct fit keys')
    global_errors = []
    local_source_sha = sha(HERE/'run_models.py')
    local_contract_sha = sha(HERE/'CONTRACT.json')
    if local_source_sha != SOURCE_SHA:
        global_errors.append('Collector-adjacent model implementation differs from frozen source')
    if local_contract_sha != CONTRACT_SHA:
        global_errors.append('Collector-adjacent contract differs from frozen contract')
    contract = json.loads((HERE/'CONTRACT.json').read_text())
    prior_path = out/'prior_predictive.json'
    prior_receipt = {'present': prior_path.exists()}
    if prior_path.exists():
        try:
            prior = json.loads(prior_path.read_text())
            require(prior['source_code_sha256'] == SOURCE_SHA and prior['contract_sha256'] == CONTRACT_SHA, 'Prior pins differ')
            require(prior['implementation_checks']['passed'] is True, 'Prior implementation checks failed')
            prior_receipt.update(sha256=sha(prior_path), verified=True)
        except (ValueError, KeyError, TypeError) as error:
            global_errors.append('Prior receipt: '+str(error))
            prior_receipt.update(verified=False, error=str(error))
    else:
        global_errors.append('Prior predictive receipt is missing')
    actual_metadata = {p.stem for p in (out/'fits').glob('*.json')}
    unexpected_metadata = sorted(actual_metadata-set(expected))
    actual_npz = {p.stem for p in (out/'fits').glob('*.npz')}
    unexpected_npz = sorted(actual_npz-set(expected))
    if unexpected_metadata or unexpected_npz:
        global_errors.append('Unexpected fit files are present')
    rows = []
    valid_metadata = {}
    initial_failures = []
    all_attempt_failures = []
    final_failures = []
    integrity_failures = []
    output_hashes = {}
    for key, spec in expected.items():
        metadata_path = out/'fits'/(key+'.json')
        posterior_path = out/'fits'/(key+'.npz')
        row = {'fit_key': key, 'kind': spec['kind'], 'model': spec['model'], 'modes': ';'.join(spec['modes']), 'n_train': len(spec['train_pair_ids']), 'n_test': len(spec['test_pair_ids']), 'status': 'missing', 'completed': False, 'passed': False, 'metadata_present': metadata_path.exists(), 'posterior_present': posterior_path.exists(), 'reason': ''}
        if not metadata_path.exists():
            row['reason'] = 'metadata_missing' + (';orphan_posterior_present' if posterior_path.exists() else '')
            rows.append(row)
            continue
        if not posterior_path.exists():
            row['reason'] = 'posterior_missing'
            rows.append(row)
            continue
        try:
            metadata = json.loads(metadata_path.read_text())
            require(metadata['state'] == 'completed', 'metadata state is not completed')
            require(metadata['fit_key'] == key and metadata['kind'] == spec['kind'] and metadata['model'] == spec['model'], 'fit identity mismatch')
            require(metadata['source_code_sha256'] == SOURCE_SHA, 'model source hash mismatch')
            require(metadata['contract_sha256'] == CONTRACT_SHA, 'contract hash mismatch')
            require(metadata['posterior_npz'] == key+'.npz', 'posterior filename mismatch')
            posterior_sha = sha(posterior_path)
            require(posterior_sha == metadata['posterior_npz_sha256'], 'posterior hash mismatch')
            for field in ('train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes'):
                require(len(metadata[field]) == len(set(metadata[field])), f'duplicate {field}')
                require(sorted(metadata[field]) == sorted(spec[field]), f'canonical {field} mismatch')
            diagnostics = metadata['diagnostics']
            require(isinstance(diagnostics['passed'], bool), 'missing final diagnostic decision')
            attempts = metadata['attempts']
            require(1 <= len(attempts) <= len(contract['sampling_schedule']), 'unexpected number of attempts')
            require(diagnostics == attempts[-1]['diagnostics'], 'final diagnostics differ from final attempt')
            for index, attempt in enumerate(attempts):
                require(attempt['attempt'] == index+1, 'attempt numbering differs')
                require(attempt['config'] == contract['sampling_schedule'][index], 'frozen sampling schedule differs')
                require(isinstance(attempt['diagnostics']['passed'], bool), 'missing attempt diagnostic decision')
                if index+1 < len(attempts):
                    require(attempt['diagnostics']['passed'] is False, 'extra attempt after successful diagnostic gate')
            metadata_sha = sha(metadata_path)
            output_hashes[key] = {'metadata_sha256': metadata_sha, 'posterior_npz_sha256': posterior_sha}
            valid_metadata[key] = metadata
            first = attempts[0]['diagnostics']
            final = compact_diagnostics(diagnostics)
            row.update(status='passed' if diagnostics['passed'] else 'failed', completed=True, passed=diagnostics['passed'], reason=';'.join(diagnostics.get('failure_reasons', [])), attempt_count=len(attempts), repair_attempted=len(attempts)>1, repair_succeeded=len(attempts)>1 and diagnostics['passed'], initial_passed=first['passed'], initial_failure_reasons=';'.join(first.get('failure_reasons', [])), initial_divergences=first.get('divergences'), final_failure_reasons=';'.join(diagnostics.get('failure_reasons', [])), elapsed_seconds=sum(a.get('elapsed_seconds', 0) for a in attempts), metadata_sha256=metadata_sha, posterior_npz_sha256=posterior_sha)
            row.update({'final_'+name: value for name, value in final.items()})
            for attempt in attempts:
                if not attempt['diagnostics']['passed']:
                    failure = {'fit_key': key, 'kind': spec['kind'], 'model': spec['model'], 'attempt': attempt['attempt'], 'failure_reasons': attempt['diagnostics'].get('failure_reasons', []), 'diagnostics': attempt['diagnostics']}
                    all_attempt_failures.append(failure)
                    if attempt['attempt'] == 1:
                        initial_failures.append(failure)
            if not diagnostics['passed']:
                final_failures.append({'fit_key': key, 'kind': spec['kind'], 'model': spec['model'], 'attempt_count': len(attempts), 'failure_reasons': diagnostics.get('failure_reasons', []), 'diagnostics': diagnostics})
        except (ValueError, KeyError, TypeError, OSError) as error:
            row.update(status='invalid', reason=str(error))
            integrity_failures.append({'fit_key': key, 'reason': str(error)})
        rows.append(row)
    counts = {status: sum(row['status'] == status for row in rows) for status in ('passed', 'failed', 'missing', 'invalid')}
    counts.update(expected=145, expected_full=5, expected_cv=140, completed=counts['passed']+counts['failed'], repaired=sum(row.get('repair_attempted', False) for row in rows), successful_repairs=sum(row.get('repair_succeeded', False) for row in rows), initial_gate_failures=len(initial_failures), failed_attempts=len(all_attempt_failures))
    complete = counts['completed'] == 145
    analysis_ready = counts['passed'] == 145 and not global_errors and not integrity_failures
    status = 'ANALYSIS_READY' if analysis_ready else 'COMPLETE_WITH_DIAGNOSTIC_FAILURES' if complete else 'INCOMPLETE'
    if global_errors or integrity_failures:
        status = 'INTEGRITY_FAILURE'
    final_rows = [row for row in rows if row['completed']]
    worst = {'max_rhat': extrema([r.get('final_max_rhat') for r in final_rows], max), 'min_bulk_ess': extrema([r.get('final_min_bulk_ess') for r in final_rows], min), 'min_tail_ess': extrema([r.get('final_min_tail_ess') for r in final_rows], min), 'min_bfmi': extrema([r.get('final_min_bfmi') for r in final_rows], min), 'total_divergences': sum(r.get('final_divergences') or 0 for r in final_rows), 'total_max_treedepth_hits': sum(r.get('final_max_treedepth_count') or 0 for r in final_rows), 'fits_with_nonfinite_diagnostic_failure': sum('nonfinite_diagnostic' in r.get('final_failure_reasons', '') for r in final_rows), 'n_completed_fits_summarized': len(final_rows)}
    grouped = []
    for kind in ('full', 'cv'):
        for model in ('M0', 'M1', 'M2', 'M3', 'M4'):
            selected = [r for r in rows if r['kind'] == kind and r['model'] == model]
            grouped.append({'kind': kind, 'model': model, 'expected': len(selected), **{name: sum(r['status'] == name for r in selected) for name in ('passed', 'failed', 'missing', 'invalid')}, 'repairs': sum(r.get('repair_attempted', False) for r in selected)})
    runtime_versions = sorted({json.dumps(m.get('versions', {}), sort_keys=True) for m in valid_metadata.values()})
    receipt = {
        'generated_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
        'status': status, 'complete': complete, 'analysis_ready': analysis_ready,
        'definitions': {'completed': 'Expected fit has completed metadata, verified frozen pins, canonical membership, final-attempt consistency, and matching posterior digest; it may still fail diagnostics.', 'failed': 'Completed and integrity-verified fit whose final frozen diagnostic gate failed.', 'missing': 'Expected completed metadata or posterior file is absent.', 'invalid': 'Present fit violates an integrity or frozen-execution check.', 'analysis_ready': 'All145 expected fits pass final diagnostics, with no reported integrity errors.', 'repair': 'One predeclared second sampling attempt after an initial diagnostic failure; no diagnostic threshold is relaxed.'},
        'counts': counts, 'by_kind_and_model': grouped,
        'worst_final_diagnostics': worst,
        'initial_gate_failures': initial_failures,
        'all_gated_attempt_failures': all_attempt_failures,
        'final_gate_failures': final_failures,
        'missing_fit_keys': [r['fit_key'] for r in rows if r['status'] == 'missing'],
        'integrity_failures': integrity_failures, 'global_integrity_errors': global_errors,
        'unexpected_metadata_files': unexpected_metadata, 'unexpected_posterior_files': unexpected_npz,
        'pins': {'source_code_sha256': SOURCE_SHA, 'contract_sha256': CONTRACT_SHA, 'observed_source_code_sha256': local_source_sha, 'observed_contract_sha256': local_contract_sha, 'job_manifest_sha256': sha(manifest_path), 'collector_sha256': sha(Path(__file__))},
        'declared_code_provenance': {'repository': 'zuizui0223/batter', 'frozen_model_source_commit': SOURCE_COMMIT, 'orchestration_commit': ORCHESTRATION_COMMIT, 'declaration_scope': 'Commit identifiers supplied by execution coordinator; this collector verifies local code/file digests and does not query GitHub.'},
        'prior_predictive_receipt': prior_receipt,
        'runtime_versions_observed': [json.loads(x) for x in runtime_versions],
        'initial_serial_log': log_evidence(out/'run_log.txt'),
        'external_execution_events': external_execution_events(out/'execution_events.json'),
        'execution_history': {'initial_serial_session': 'Coordinator deliberately interrupted the initial serial run after all5 full fits and one completed M0 CV fit; exit130 was observed by the coordinator.', 'interrupted_fit_key': 'cv_M1_2d16f1d499bc6f9f', 'continuation': 'Five disjoint local model workers called the unchanged frozen producer. After external SIGKILLs, ownership of96 completed local CV fits and44 unfinished CI CV fits was frozen before CI outputs were observed. Eight isolated Actions jobs were assigned only those pending jobs, with unchanged model, seeds and diagnostic/repair protocol. Completed fits are retained; no posterior adaptation is reused for another fit. See execution_events.json and final_owner_readback_receipt.json for actual completion and provenance.', 'interpretation': 'An interrupted fit start without a completed output is not counted as a diagnostic failure or as a completed fit. Its deterministic fit may be completed subsequently by its assigned worker.'},
        'verified_fit_file_hashes': output_hashes,
    }
    fieldnames = ['fit_key','kind','model','modes','n_train','n_test','status','completed','passed','metadata_present','posterior_present','reason','attempt_count','repair_attempted','repair_succeeded','initial_passed','initial_failure_reasons','initial_divergences','final_failure_reasons','final_max_rhat','final_min_bulk_ess','final_min_tail_ess','final_min_bfmi','final_divergences','final_max_treedepth_count','final_sigmoid_saturated_draw_cells','elapsed_seconds','metadata_sha256','posterior_npz_sha256']
    import io
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)
    atomic_text(out/'fit_diagnostics.csv', buffer.getvalue())
    receipt['fit_diagnostics_csv_sha256'] = sha(out/'fit_diagnostics.csv')
    atomic_text(out/'execution_receipt.json', json.dumps(receipt, indent=2, allow_nan=False)+'\n')
    return receipt


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--result-dir', type=Path, required=True)
    args = ap.parse_args()
    receipt = collect(args.result_dir)
    print(json.dumps({key: receipt[key] for key in ('status','complete','analysis_ready','counts','worst_final_diagnostics')}, allow_nan=False))


if __name__ == '__main__':
    main()
