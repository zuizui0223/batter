#!/usr/bin/env python3
"""Diagnostic replay only; preserves production source and output bytes."""
import importlib.util
import inspect
import json
from pathlib import Path
from types import SimpleNamespace

ROOT = Path('/workspace/scratch/4bf21a9e4c02')
HERE = ROOT/'batter/prospective/bat_vertical_db/consolidation/v14'
CACHE = ROOT/'v14_independent_diagnostic_replay_cache.json'
DETAIL = ROOT/'v14_independent_first_aggregate_failure.json'
spec = importlib.util.spec_from_file_location('v14_verifier_diagnostic_only', HERE/'verify_effort_sensitivity.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

def convert(value):
    if isinstance(value, Path): return str(value)
    if hasattr(value, 'tolist'): return value.tolist()
    if hasattr(value, 'item'): return value.item()
    raise TypeError(type(value).__name__)

def save(path, content):
    with path.open('x') as stream:
        json.dump(content, stream, indent=2, default=convert, allow_nan=False)
        stream.write('\n')

original = v.verify_aggregates

def diagnostic(module, base, rows, nominal, out, summary):
    caller = inspect.currentframe().f_back.f_locals
    save(CACHE, dict(status='DIAGNOSTIC_ONLY_NO_RELEASE', production_source_modified=False,
        verifier_sha256=v.sha(HERE/'verify_effort_sensitivity.py'),
        scorer_sha256=v.sha(HERE/'summarize_effort_sensitivity.py'),
        independent_rows=rows, nominal_rows=nominal, fit_receipts=caller['fit_receipts'],
        parameters=caller['parameters'], row_errors=caller['row_errors']))
    print(json.dumps(dict(event='diagnostic_cache_saved', path=str(CACHE), rows=len(rows), fits=len(caller['fit_receipts']))), flush=True)
    try:
        original(module, base, rows, nominal, out, summary)
    except Exception as error:
        detail = dict(status='DIAGNOSTIC_ONLY_NO_RELEASE', exception=str(error),
                      original_failed_log=str(out/'numerical_readback_execution.log'))
        tb = error.__traceback__
        while tb:
            frame = tb.tb_frame
            local = frame.f_locals
            if frame.f_code.co_name == 'stats_check':
                detail['stats_check'] = {key: local[key] for key in ('values','prefix','label','row','category','statistics','name','value','field') if key in local}
            if frame.f_code.co_name == 'verify_aggregates':
                detail['aggregate_context'] = {key: local[key] for key in ('scenario','mode','group','model','identity','forests','log','error') if key in local}
                scores = local['forest_scores']
                if all(key in local for key in ('scenario','mode','model','forests')):
                    detail['forest_scores'] = [dict(forest=forest,
                      nominal=scores.get((v.NOMINAL,local['mode'],local['model'],forest)),
                      alternative=scores.get((local['scenario'],local['mode'],local['model'],forest))) for forest in local['forests']]
            tb = tb.tb_next
        save(DETAIL, detail)
        print(json.dumps(dict(event='diagnostic_failure_identified', path=str(DETAIL),
             scenario=detail.get('aggregate_context',{}).get('scenario'),
             mode=detail.get('aggregate_context',{}).get('mode'),
             group=detail.get('aggregate_context',{}).get('group'),
             model=detail.get('aggregate_context',{}).get('model'),
             field=detail.get('stats_check',{}).get('field'),
             independent_value=detail.get('stats_check',{}).get('value'),
             published_value=detail.get('stats_check',{}).get('row',{}).get(detail.get('stats_check',{}).get('field')))), flush=True)
        raise
    raise RuntimeError('Diagnostic-only replay stopped before release output generation')

v.verify_aggregates = diagnostic
args = SimpleNamespace(input_dir=ROOT/'v13_inputs', design_manifest=ROOT/'v14_inputs/design_manifest.json',
    result_dir=ROOT/'v14_results', readback_dir=HERE/'readback', producer=HERE/'run_effort_sensitivity.py',
    contract=HERE/'CONTRACT.json', v13_readback_dir=HERE.parent/'v13/readback',
    v12_readback_dir=HERE.parent/'v12/readback')
v.run(args)
