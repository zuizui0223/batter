#!/usr/bin/env python3
"""Execution-only, four-completed-fit process chunks for a prepared model worker.

Only run_models.emit is hooked, and only after FIT_DONE (metadata already saved).
An unexpected child exit, including SIGKILL/137, stops this supervisor immediately.
No likelihood, prior, seed, warmup, retry schedule, fold or diagnostic gate changes.
"""
from __future__ import annotations
import argparse
import datetime as dt
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

from run_cv_shard import FROZEN_SOURCE_SHA, FROZEN_CONTRACT_SHA, sha, require

HERE = Path(__file__).resolve().parent
WORKER_SHA = '54575f60690f54f0eb37771271d5ed3c668a8f60ebc07e6c2b3ef028cb3748a1'
HELPER_SHA = '2fcddae0a56a35b3aedb2bc03019b86e50537469e555d6b62c1e59440ff6369b'
CHUNK_SIZE = 4
SAMPLE_SECONDS = 15


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def emit(**fields):
    print(json.dumps(fields, allow_nan=False), flush=True)


def publish_once(path, content):
    """Atomically publish immutable bytes without replacing a prior receipt."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        require(path.read_bytes() == content, 'Existing immutable receipt differs: ' + str(path))
        return
    fd, name = tempfile.mkstemp(prefix='bounded_receipt_', dir=path.parent)
    temp = Path(name)
    try:
        with os.fdopen(fd, 'wb') as stream:
            stream.write(content); stream.flush(); os.fsync(stream.fileno())
        try:
            os.link(temp, path)
        except FileExistsError:
            require(path.read_bytes() == content, 'Concurrent immutable receipt differs: ' + str(path))
    finally:
        temp.unlink(missing_ok=True)


def receipt(path, obj):
    content = (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + '\n').encode()
    publish_once(path, content)
    checksum = hashlib.sha256(content).hexdigest()
    publish_once(path.with_suffix(path.suffix + '.sha256'), (checksum + '\n').encode())
    return checksum


def check_pins():
    expected = {'run_models.py': FROZEN_SOURCE_SHA, 'CONTRACT.json': FROZEN_CONTRACT_SHA,
                'run_model_worker.py': WORKER_SHA, 'run_cv_shard.py': HELPER_SHA}
    for name, value in expected.items():
        require(sha(HERE / name) == value, 'Frozen execution source changed: ' + name)
    return expected | {'run_bounded_worker.py': sha(Path(__file__))}


def context(args):
    pins = check_pins()
    out, source, inp = args.result_dir.resolve(), args.source_result_dir.resolve(), args.input_dir.resolve()
    require(out != source, 'Worker output and source result directory must differ')
    original = out / 'execution_model_receipt.json'
    require(original.is_file(), 'Prepare the unchanged run_model_worker first; its existing receipt is required')
    original_hash = sha(original)
    old = json.loads(original.read_text())
    require(old['model'] == f'M{args.model}', 'Worker receipt model mismatch')
    require(old['worker_result_dir'] == str(out) and old['source_result_dir'] == str(source),
            'Use the original worker/source directories to retain its immutable receipt')
    require(old['source_code_sha256'] == FROZEN_SOURCE_SHA and old['contract_sha256'] == FROZEN_CONTRACT_SHA,
            'Original worker receipt pins mismatch')
    require(old['orchestrator_sha256'] == WORKER_SHA and old['execution_helpers_sha256'] == HELPER_SHA,
            'Original worker/helper receipt pins mismatch')
    jobs = {f'cv_M{args.model}_{j["tag"]}': j for j in old['selected_jobs']}
    require(len(jobs) == 28 and set(jobs) == set(old['selected_fit_keys'])
            and len(old['selected_fit_keys']) == 28, 'Expected exactly the original 28 CV jobs')
    log = args.log_file.resolve() if args.log_file else out.parent / (out.name + '.log')
    require(log.parent.is_dir(), 'Log parent directory does not exist')
    return dict(out=out, source=source, inp=inp, original=original,
                original_hash=original_hash, jobs=jobs, pins=pins, log=log,
                history=out / 'bounded_execution')


def validate_fit(ctx, key):
    job = ctx['jobs'][key]
    path = ctx['out'] / 'fits' / (key + '.json')
    data = json.loads(path.read_text())
    require(data['state'] == 'completed' and data['kind'] == 'cv' and data['fit_key'] == key,
            'Incomplete or wrong fit identity: ' + key)
    require(data['model'] == key.split('_')[1], 'Fit model differs: ' + key)
    require(data['source_code_sha256'] == FROZEN_SOURCE_SHA and data['contract_sha256'] == FROZEN_CONTRACT_SHA,
            'Fit producer pins differ: ' + key)
    for name in ['train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes']:
        require(sorted(data[name]) == sorted(job[name]), 'Frozen job membership differs: ' + key + ' ' + name)
    require(data['posterior_npz'] == key + '.npz', 'Posterior name differs: ' + key)
    posterior = path.parent / data['posterior_npz']
    posterior_hash = sha(posterior)
    require(posterior_hash == data['posterior_npz_sha256'], 'Posterior digest differs: ' + key)
    require(isinstance(data['diagnostics']['passed'], bool), 'Diagnostic pass flag is not boolean')
    return dict(metadata_sha256=sha(path), posterior_npz_sha256=posterior_hash,
                diagnostics_passed=data['diagnostics']['passed'], attempts=len(data['attempts']))


def inventory(ctx):
    require(sha(ctx['original']) == ctx['original_hash'], 'Original worker receipt changed')
    return {key: validate_fit(ctx, key) for key in ctx['jobs']
            if (ctx['out'] / 'fits' / (key + '.json')).exists()}


class GracefulStop(Exception):
    """An intentional process boundary after four fully saved new CV fits."""


def boundary_hook(original_emit, expected_keys, before, verify, new_keys):
    def hooked(**event):
        original_emit(**event)
        key = event.get('fit_key', '')
        if event.get('event') != 'FIT_DONE' or not key.startswith('cv_'):
            return
        require(key in expected_keys, 'Unexpected model/job reached FIT_DONE: ' + key)
        require(key not in before and key not in new_keys, 'Repeated FIT_DONE cannot count as a new fit')
        verify(key)  # FIT_DONE is emitted only after producer metadata was saved.
        new_keys.append(key)
        if len(new_keys) == CHUNK_SIZE:
            raise GracefulStop()
    return hooked


def child(args, ctx):
    require(args.chunk is not None and args.chunk > 0, 'Child requires a positive chunk number')
    prefix = f'chunk_{args.chunk:06d}'
    start = json.loads((ctx['history'] / (prefix + '_start.json')).read_text())
    require(start['pins'] == ctx['pins'] and start['original_worker_receipt_sha256'] == ctx['original_hash'],
            'Child start receipt pins differ')
    before = inventory(ctx)
    require(before == start['completed_before'], 'Worker contents changed between launch and child start')
    # Import the unchanged modules. Only the logging callback is overridden.
    import run_models as runner
    import run_model_worker as worker
    require(runner.SOURCE_SHA == FROZEN_SOURCE_SHA, 'Imported frozen producer differs')
    original_emit, original_argv = runner.emit, sys.argv
    newly_completed = []
    runner.emit = boundary_hook(original_emit, set(ctx['jobs']), before,
                                lambda key: validate_fit(ctx, key), newly_completed)
    began = now()
    status = 'worker_returned_normally'
    error = None
    try:
        sys.argv = ['run_model_worker.py', '--input-dir', str(ctx['inp']),
                    '--source-result-dir', str(ctx['source']), '--result-dir', str(ctx['out']),
                    '--model', str(args.model)]
        worker.main()
    except GracefulStop:
        status = 'graceful_four_completed_fit_boundary'
    except BaseException as exc:
        status = 'unexpected_child_exception'
        error = {'type': type(exc).__name__, 'message': str(exc)}
        raise
    finally:
        runner.emit, sys.argv = original_emit, original_argv
        obj = dict(chunk=args.chunk, pid=os.getpid(), status=status, started_utc=began,
                   finished_utc=now(), new_fit_done_keys=newly_completed,
                   new_fit_done_count=len(newly_completed), error=error,
                   original_worker_receipt_sha256=ctx['original_hash'], pins=ctx['pins'],
                   only_producer_hook='emit', stopped_between_attempts=False)
        receipt(ctx['history'] / (prefix + '_child.json'), obj)
        emit(event='BOUNDED_CHILD_FINISHED', **obj)


def proc_sample(pid, chunk, sample_index):
    result = dict(utc=now(), monotonic_seconds=time.monotonic(), pid=pid,
                  chunk=chunk, sample_index=sample_index)
    try:
        fields = dict(line.split(':', 1) for line in Path(f'/proc/{pid}/status').read_text().splitlines() if ':' in line)
        for key in ['VmRSS', 'VmHWM']:
            raw = fields.get(key, '').strip().split()
            result[key + '_kB'] = int(raw[0]) if raw else None
        result['Threads'] = int(fields['Threads']) if 'Threads' in fields else None
        result['State'] = fields.get('State', '').strip()
        result['status_read'] = 'ok'
    except (OSError, ValueError) as exc:
        result['status_read'] = type(exc).__name__
        result['status_note'] = str(exc)
    return result


def parent(args, ctx):
    completed = inventory(ctx)
    emit(event='BOUNDED_PREFLIGHT', model=args.model, completed=len(completed), remaining=28-len(completed),
         diagnostics_failed=sum(not r['diagnostics_passed'] for r in completed.values()),
         source_unchanged=True, original_worker_receipt_sha256=ctx['original_hash'], log_file=str(ctx['log']))
    if args.prepare_only:
        return
    ctx['history'].mkdir(exist_ok=True)
    # Prevent two bounded supervisors writing this worker. Original producers
    # do not use this lock: the operator must ensure this model worker is idle.
    lock = (ctx['history'] / 'supervisor.lock').open('a')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        lock.close(); raise ValueError('Another bounded supervisor owns this worker')
    try:
        spec = dict(purpose='Execution-only fresh processes after four newly completed CV fits',
                    model=f'M{args.model}', input_dir=str(ctx['inp']), source_result_dir=str(ctx['source']),
                    worker_result_dir=str(ctx['out']), log_file=str(ctx['log']), pins=ctx['pins'],
                    original_worker_receipt_sha256=ctx['original_hash'], selected_fit_keys=list(ctx['jobs']),
                    chunk_new_fit_limit=CHUNK_SIZE, resource_sample_seconds=SAMPLE_SECONDS,
                    only_producer_hook='emit after saved FIT_DONE', fit_resume_counts_toward_limit=False,
                    failed_diagnostic_completed_fit_counts=True, automatic_retry_after_unexpected_exit=False,
                    incomplete_fit_recovery='unchanged producer restarts its entire frozen two-attempt sequence',
                    prior_external_sigkill_cause='unknown; this process-boundary mitigation does not establish cause')
        receipt(ctx['out'] / 'execution_bounded_receipt.json', spec)
        starts = sorted(ctx['history'].glob('chunk_*_start.json'))
        for path in starts:
            require(path.with_name(path.name.replace('_start.json', '_receipt.json')).exists(),
                    'Earlier supervisor chunk has no final receipt; inspect its child before restarting: ' + path.name)
        number = max([int(re.search(r'chunk_(\d+)_', x.name).group(1)) for x in starts] or [0])
        while len(completed) < 28:
            require(check_pins() == ctx['pins'], 'Execution sources changed between chunks')
            before = inventory(ctx)
            require(before == completed, 'Worker changed outside this supervisor')
            number += 1
            prefix = f'chunk_{number:06d}'
            start_path = ctx['history'] / (prefix + '_start.json')
            resource_path = ctx['history'] / (prefix + '_resources.jsonl')
            command = [sys.executable, '-u', str(Path(__file__).resolve()), '--child', '--chunk', str(number),
                       '--input-dir', str(ctx['inp']), '--source-result-dir', str(ctx['source']),
                       '--result-dir', str(ctx['out']), '--model', str(args.model), '--log-file', str(ctx['log'])]
            started = now()
            start_hash = receipt(start_path, dict(chunk=number, started_utc=started, command=command,
                pins=ctx['pins'], original_worker_receipt_sha256=ctx['original_hash'],
                completed_before=before, limit_new_fits=CHUNK_SIZE))
            emit(event='BOUNDED_CHUNK_START', chunk=number, completed=len(before), remaining=28-len(before))
            proc = None
            launch_error = None
            try:
                with ctx['log'].open('ab', buffering=0) as logfile, resource_path.open('x') as resources:
                    logfile.write((json.dumps({'event':'BOUNDED_SUPERVISOR_CHUNK_START','chunk':number,'utc':started})+'\n').encode())
                    proc = subprocess.Popen(command, stdout=logfile, stderr=subprocess.STDOUT, cwd=str(HERE))
                    sample_index = 0
                    while True:
                        sample_index += 1
                        resources.write(json.dumps(proc_sample(proc.pid, number, sample_index))+'\n')
                        resources.flush(); os.fsync(resources.fileno())
                        try:
                            code = proc.wait(timeout=SAMPLE_SECONDS)
                            break
                        except subprocess.TimeoutExpired:
                            continue
            except BaseException as exc:
                # Do not relaunch, kill, or modify a still-running child here.
                # Its PID is retained for operator inspection on parent interruption.
                launch_error = {'type':type(exc).__name__,'message':str(exc)}
                code = proc.poll() if proc is not None else None
            after = None
            integrity_error = None
            child_result = None
            child_path = ctx['history'] / (prefix + '_child.json')
            try:
                after = inventory(ctx)
                require(all(after.get(key) == value for key, value in before.items()), 'A completed fit was altered')
                new_keys = sorted(set(after)-set(before))
                require(len(new_keys) <= CHUNK_SIZE, 'Chunk exceeded four newly completed CV fits')
                if child_path.exists():
                    child_result = json.loads(child_path.read_text())
                if code == 0:
                    require(child_result is not None, 'Child exited zero without its boundary receipt')
                    require(set(child_result['new_fit_done_keys']) == set(new_keys), 'FIT_DONE/metadata difference')
                    require(child_result['status'] in ['graceful_four_completed_fit_boundary','worker_returned_normally'],
                            'Child reported an unexpected state')
                    require(len(new_keys) == CHUNK_SIZE or len(after) == 28,
                            'Successful child stopped without four fits or completing all jobs')
            except (OSError, ValueError, KeyError) as exc:
                integrity_error = {'type':type(exc).__name__,'message':str(exc)}
                new_keys = [] if after is None else sorted(set(after)-set(before))
            ok = code == 0 and launch_error is None and integrity_error is None
            normalized = (128-code if code is not None and code < 0 else code)
            end = dict(chunk=number, started_utc=started, finished_utc=now(), child_pid=proc.pid if proc else None,
                status='completed_bounded_chunk' if ok else 'STOPPED_UNEXPECTED_EXIT_OR_INTEGRITY_ERROR',
                child_returncode=code, conventional_exit_code=normalized,
                automatic_retry=False, start_receipt_sha256=start_hash,
                child_receipt_sha256=sha(child_path) if child_path.exists() else None,
                resources_jsonl_sha256=sha(resource_path) if resource_path.exists() else None,
                completed_before_count=len(before), completed_after_count=len(after) if after is not None else None,
                new_completed_keys=new_keys, new_completed_receipts={k:after[k] for k in new_keys} if after is not None else {},
                launch_error=launch_error, integrity_error=integrity_error,
                original_worker_receipt_sha256=ctx['original_hash'], pins=ctx['pins'])
            end_hash = receipt(ctx['history'] / (prefix + '_receipt.json'), end)
            emit(event='BOUNDED_CHUNK_FINISHED', chunk=number, status=end['status'], child_returncode=code,
                 conventional_exit_code=normalized, completed=end['completed_after_count'], receipt_sha256=end_hash)
            if not ok:
                raise SystemExit(normalized if isinstance(normalized, int) and 0 < normalized < 256 else 1)
            completed = after
        emit(event='BOUNDED_MODEL_COMPLETE', model=args.model, completed=len(completed),
             diagnostics_passed=sum(r['diagnostics_passed'] for r in completed.values()),
             diagnostics_failed=sum(not r['diagnostics_passed'] for r in completed.values()),
             original_worker_receipt_unchanged=True)
    finally:
        fcntl.flock(lock, fcntl.LOCK_UN); lock.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, required=True)
    parser.add_argument('--source-result-dir', type=Path, required=True)
    parser.add_argument('--result-dir', type=Path, required=True)
    parser.add_argument('--model', type=int, choices=range(5), required=True)
    parser.add_argument('--log-file', type=Path)
    parser.add_argument('--prepare-only', action='store_true')
    parser.add_argument('--child', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--chunk', type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    require(not (args.child and args.prepare_only), 'Child cannot use prepare-only')
    ctx = context(args)
    if args.child:
        child(args, ctx)
    else:
        parent(args, ctx)


if __name__ == '__main__':
    main()
