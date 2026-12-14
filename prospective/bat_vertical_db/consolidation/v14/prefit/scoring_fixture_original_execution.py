from pathlib import Path
from types import SimpleNamespace
import importlib.util,copy,json,hashlib,tempfile,collections
import numpy as np
root=Path('/workspace/scratch/4bf21a9e4c02')
repo=root/'batter/prospective/bat_vertical_db/consolidation'
def module(name,path):
 s=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
s=module('score14',repo/'v14/summarize_effort_sensitivity.py')
v=module('verify14',repo/'v14/verify_effort_sensitivity.py')
a=SimpleNamespace(input_dir=root/'v13_inputs',design_manifest=root/'v14_inputs/design_manifest.json',contract=repo/'v14/CONTRACT.json',producer=repo/'v14/run_effort_sensitivity.py',v13_readback_dir=repo/'v13/readback',v12_readback_dir=repo/'v12/readback')
m,base=s.base_context(a)
cases,design,contract=s.scenario_contexts(a,base)
n,old,cases2,_,_=v.contexts(a)
assert set(cases)==set(cases2)=={'ratio_1','ratio_5_7'}
for name in cases:
 assert cases[name]['pins']==cases2[name]['pins']
 assert all(float(cases[name]['by_id'][p]['log_effort_offset'])==float(cases2[name]['rows'][p]['log_effort_offset']) for p in old['ids'])
 print('context',name,'8offsets independent exact',flush=True)
reference=s.baseline_predictions(a,base,m)
fixture=[]
for scenario in s.SCENARIOS:
 for r in reference: fixture.append(dict(r,scenario_id=scenario))
summary,tables=s.aggregate(fixture,reference,base,m)
assert all(float(r['logscore_gain_mean'])==float(r['absolute_error_reduction_mean'])==0 for table in ['scenario_model_changes.csv','scenario_contrast_changes.csv'] for r in tables[table])
original={(r['mode'],r['comparison']):r for r in m.load_helper().read_csv(a.v13_readback_dir/'model_comparison.csv')}
maxerr=0
for r in tables['model_comparison.csv']:
 if r['scenario_id']!='nominal_6_7' or r['target_group']!='all_forests':continue
 ref=original[r['mode'],r['comparison']]
 for field in ref:
  if field.startswith(('logscore_gain_','absolute_error_reduction_')):
   if ref[field]=='': assert r[field] is None
   else:maxerr=max(maxerr,abs(float(r[field])-float(ref[field])))
assert maxerr<1e-10
fixture_dir=Path(tempfile.mkdtemp(prefix='v14_aggregation_fixture_',dir=root))
for name, rows in tables.items():base['helper'].write_csv(fixture_dir/name,rows,list(rows[0]))
verification=v.verify_aggregates(n,old,fixture,reference,fixture_dir,{'scenario_results':summary})
print('baseline contrast maxerr',maxerr,flush=True)
print('independent aggregation',json.dumps(verification),flush=True)
broken=tables['scenario_model_changes.csv'][0]['logscore_gain_mean']
tables['scenario_model_changes.csv'][0]['logscore_gain_mean']=0.01
base['helper'].write_csv(fixture_dir/'scenario_model_changes.csv',tables['scenario_model_changes.csv'],list(tables['scenario_model_changes.csv'][0]))
try:v.verify_aggregates(n,old,fixture,reference,fixture_dir,{'scenario_results':summary})
except ValueError as e:neg_mean=str(e);print('negative score mutation rejected',neg_mean,flush=True)
else:raise AssertionError('bad mean accepted')
tables['scenario_model_changes.csv'][0]['logscore_gain_mean']=broken
base['helper'].write_csv(fixture_dir/'scenario_model_changes.csv',tables['scenario_model_changes.csv'],list(tables['scenario_model_changes.csv'][0]))
empty=Path(tempfile.mkdtemp(prefix='v14_empty_results_',dir=root))
records,errors=s.metadata_preflight(m,cases,empty)
assert len(records)==288 and all(r['score_state']=='missing' for r in records) and not errors
print('missing288 preflight correct',flush=True)
a.result_dir=empty;a.out_dir=Path(tempfile.mkdtemp(prefix='v14_empty_gate_',dir=root))
status=s.run(a)
assert status['performance_released'] is False
assert not (a.out_dir/'row_predictions.csv').exists()
assert not (a.out_dir/'model_comparison.csv').exists()
# A valid old posterior can test metadata and offset rejection without fitting.
# These are deliberately not v14 analysis results and stay in a fixture directory.
probe=Path(tempfile.mkdtemp(prefix='v14_metadata_fixture_',dir=root)); pf=probe/'ratio_1/fits';pf.mkdir(parents=True)
key='full_B_all109'; meta=json.loads((root/'v13_results/fits'/f'{key}.json').read_text())
meta.update(cases['ratio_1']['pins'])
meta.update(posterior_reused=False,sampler_seed_policy='same_v13_fit_key_attempt_seeds',scenario_affected_train_rows=8,scenario_affected_test_rows=8)
(pf/f'{key}.npz').symlink_to(root/'v13_results/fits'/f'{key}.npz')
(pf/f'{key}.json').write_text(json.dumps(meta))
r,_=s.metadata_preflight(m,cases,probe)
record=next(x for x in r if x['scenario_id']=='ratio_1' and x['fit_key']==key)
assert record['score_state']=='ready_unscored',record
wrong_offset=m.load_fit(key,cases['ratio_1'],pf)
assert wrong_offset['record']['score_state']=='invalid' and 'Saved eta differs' in wrong_offset['record']['error'],wrong_offset['record']
meta['posterior_reused']=True;(pf/f'{key}.json').write_text(json.dumps(meta))
r,_=s.metadata_preflight(m,cases,probe)
record=next(x for x in r if x['scenario_id']=='ratio_1' and x['fit_key']==key)
assert record['score_state']=='invalid' and 'No reuse' in record['error'],record
receipt=dict(status='PASS_PREOUTCOME_SCORER_VERIFIER_FIXTURES',new_alternative_scores_opened=False,model_fits_performed=0,
 baseline_contrast_max_abs_error=maxerr,independent_aggregation=verification,
 identical_synthetic_scenarios_all_144_model_and_contrast_changes_zero=True,
 missing_288_fit_gate_releases_no_scores=True,
 incorrect_offset_posterior_rejected=wrong_offset['record']['error'],posterior_reuse_metadata_rejected=record['error'],
 corrupted_summary_rejected=neg_mean,
 primary_and_independent_scenario_offset_vectors_equal=True,
 fixture_output_dir=str(fixture_dir),
 source_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [repo/'v14/summarize_effort_sensitivity.py',repo/'v14/verify_effort_sensitivity.py']},
 fixture_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(root/'v14_scoring_fixture_check.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2),flush=True)
