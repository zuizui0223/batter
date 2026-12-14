#!/usr/bin/env python3
"""Complete diagnostic census of strict sign-count mismatches; never releases results."""
import collections
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
from types import SimpleNamespace

ROOT=Path('/workspace/scratch/4bf21a9e4c02')
HERE=ROOT/'batter/prospective/bat_vertical_db/consolidation/v14'
spec=importlib.util.spec_from_file_location('v14_diagnostic_original_verifier',HERE/'verify_effort_sensitivity.py')
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
assert v.sha(HERE/'verify_effort_sensitivity.py')=='4ad92dc7817130a439391910cfdd51cd4fd9caca7b6454d1a9ed2a01a63ab317'
args=SimpleNamespace(input_dir=ROOT/'v13_inputs',design_manifest=ROOT/'v14_inputs/design_manifest.json',
 result_dir=ROOT/'v14_results',readback_dir=HERE/'readback',producer=HERE/'run_effort_sensitivity.py',
 contract=HERE/'CONTRACT.json',v13_readback_dir=HERE.parent/'v13/readback',v12_readback_dir=HERE.parent/'v12/readback')
module,base,cases,design,contract=v.contexts(args)
cache=v.load_json(ROOT/'v14_independent_diagnostic_replay_cache.json')
assert len(cache['independent_rows'])==2912 and len(cache['fit_receipts'])==288
source_near=module.near
failures=[]
local_table=v.keys(v.load_csv(args.readback_dir/'scenario_per_landscape_changes.csv'),
 ('scenario_id','target_group','mode','change_kind','model','comparison','landscape_id'))

def diagnostic_near(a,b,label,tolerance=1e-9):
 try:
  return source_near(a,b,label,tolerance)
 except ValueError:
  numeric=inspect.currentframe().f_back
  stats=numeric.f_back
  agg=stats.f_back
  s=stats.f_locals;g=agg.f_locals
  assert numeric.f_code.co_name=='numeric' and stats.f_code.co_name=='stats_check'
  assert label in ('paired_model_statistics','paired_contrast_statistics')
  assert s['name'] in ('positive_landscapes','negative_landscapes','zero_landscapes')
  comparison=g.get('name','') if label=='paired_contrast_statistics' else ''
  model=g['model'] if label=='paired_model_statistics' else ''
  kind='model' if model else 'contrast'
  metric='logscore_gain' if s['prefix']=='logscore_gain_' else 'absolute_fraction_error_reduction'
  differences=[]
  for forest,value in zip(g['forests'],s['values']):
   identity=(g['scenario'],g['group'],g['mode'],kind,model,comparison,forest)
   published=float(local_table[identity][metric])
   sign=lambda x: (x>0)-(x<0)
   if sign(float(value))!=sign(published):
    differences.append(dict(forest=forest,independent_delta=float(value),published_delta=published,
      absolute_difference=abs(float(value)-published),independent_sign=sign(float(value)),published_sign=sign(published)))
  failures.append(dict(scenario=g['scenario'],group=g['group'],mode=g['mode'],change_kind=kind,
   model=model,comparison=comparison,field=s['field'],independent_value=a,published_value=float(b),
   count_difference=abs(float(a)-float(b)),changed_sign_forests=differences))
  # Deliberately collect count failures only. All continuous and provenance checks stay strict.
  return abs(float(a)-float(b))

module.near=diagnostic_near
aggregates=v.verify_aggregates(module,base,cache['independent_rows'],cache['nominal_rows'],args.readback_dir,
 v.load_json(args.readback_dir/'summary.json'))
output=dict(status='DIAGNOSTIC_ONLY_NO_RELEASE',production_sources_modified=False,
 original_verifier_sha256=v.sha(HERE/'verify_effort_sensitivity.py'),
 scorer_sha256=v.sha(HERE/'summarize_effort_sensitivity.py'),
 cache_sha256=v.sha(ROOT/'v14_independent_diagnostic_replay_cache.json'),
 preserved_first_log_sha256=v.sha(args.readback_dir/'numerical_readback_execution.log'),
 independent_row_count=len(cache['independent_rows']),independently_replayed_fits=len(cache['fit_receipts']),
 row_max_abs_errors=cache['row_errors'],all_non_count_aggregate_checks_passed=True,
 diagnostic_aggregates=aggregates,strict_count_mismatches=failures,count_field_mismatches=len(failures),
 cause='Discontinuous exact signs of zero scenario changes differ at floating-point reconstruction scale; this is a failed strict-count diagnosis, not a release pass.')
path=ROOT/'v14_independent_aggregate_mismatch_census.json'
with path.open('x') as stream:json.dump(output,stream,indent=2,allow_nan=False);stream.write('\n')
print(json.dumps(dict(status=output['status'],mismatch_count=len(failures),path=str(path),
 unique_scenario_mode_model_or_comparisons=sorted({(r['scenario'],r['mode'],r['model'],r['comparison']) for r in failures}))),flush=True)
