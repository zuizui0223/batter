from pathlib import Path
from types import SimpleNamespace
import importlib.util,json,hashlib,shutil,tempfile,csv,copy
root=Path('/workspace/scratch/4bf21a9e4c02');vd=root/'batter/prospective/bat_vertical_db/consolidation/v14';readback=vd/'readback'
s=importlib.util.spec_from_file_location('v14_verifier_sign_fix_fixture',vd/'verify_effort_sensitivity.py');v=importlib.util.module_from_spec(s);s.loader.exec_module(v)
a=SimpleNamespace(input_dir=root/'v13_inputs',design_manifest=root/'v14_inputs/design_manifest.json',contract=vd/'CONTRACT.json',producer=vd/'run_effort_sensitivity.py',v13_readback_dir=vd.parent/'v13/readback',v12_readback_dir=vd.parent/'v12/readback')
m,b,c,d,con=v.contexts(a)
cachepath=root/'v14_independent_diagnostic_replay_cache.json';cache=json.loads(cachepath.read_text())
assert cache['verifier_sha256']=='4ad92dc7817130a439391910cfdd51cd4fd9caca7b6454d1a9ed2a01a63ab317'
assert cache['scorer_sha256']=='18de192be00e083f3b03d43f71ae37eea193206e23e9cf9ec59d09ca025c31d4'
assert len(cache['fit_receipts'])==288 and len(cache['independent_rows'])==2912 and len(cache['nominal_rows'])==1456
summary=v.load_json(readback/'summary.json');scoring=v.load_json(readback/'scoring_receipt.json')
fixture=Path(tempfile.mkdtemp(prefix='v14_sign_fix_fixture_',dir=root))
files=['model_scores.csv','model_comparison.csv','per_landscape_scores.csv','per_landscape_comparisons.csv','scenario_model_changes.csv','scenario_contrast_changes.csv','scenario_per_landscape_changes.csv']
for name in files:shutil.copyfile(readback/name,fixture/name)
result=v.verify_aggregates(m,b,cache['independent_rows'],cache['nominal_rows'],fixture,summary)
print('POSITIVE',json.dumps({k:val for k,val in result.items() if k!='discrete_sign_validation'}),flush=True)
audit=result['discrete_sign_validation']
print('AUDIT',json.dumps({k:val for k,val in audit.items() if k!='raw_independent_sign_disagreements'}),flush=True)
assert audit['exact_local_delta_values_checked']==3920
assert audit['raw_independent_count_field_disagreements']==64
assert audit['vectors_with_raw_sign_disagreements']==32
assert all(x['every_serialized_disagreement_is_exact_zero'] for x in audit['raw_independent_sign_disagreements'])
assert all(x['identity']['mode']=='leave_landscape_and_panel_genera' for x in audit['raw_independent_sign_disagreements'])
assert all(dd['landscape_id']=='RioDoce' for x in audit['raw_independent_sign_disagreements'] for dd in x['differences'])
negative={}
def check_negative(name,file,edit,expected):
 rr=v.load_csv(fixture/file);edit(rr)
 m.write_csv(fixture/file,rr)
 try:v.verify_aggregates(m,b,cache['independent_rows'],cache['nominal_rows'],fixture,summary)
 except ValueError as e:
  assert expected in str(e),str(e);negative[name]=str(e);print('NEGATIVE',name,str(e),flush=True)
 else:raise AssertionError('Negative fixture accepted: '+name)
 shutil.copyfile(readback/file,fixture/file)
def selected(rr):return next(r for r in rr if r['scenario_id']=='ratio_1' and r['target_group']=='all_forests' and r['mode']=='leave_landscape_and_panel_genera' and r['model']=='B')
check_negative('integer_count_plus_one','scenario_model_changes.csv',lambda rr:selected(rr).__setitem__('logscore_gain_zero_landscapes',str(int(selected(rr)['logscore_gain_zero_landscapes'])+1)),'Exact integer sign count')
check_negative('fractional_count','scenario_model_changes.csv',lambda rr:selected(rr).__setitem__('logscore_gain_zero_landscapes','1.25'),'Exact integer sign count')
def alter_local(rr):
 row=next(x for x in rr if x['scenario_id']=='ratio_1' and x['target_group']=='all_forests' and x['mode']=='leave_landscape_and_panel_genera' and x['change_kind']=='model' and x['model']=='B' and x['landscape_id']=='RioDoce')
 assert float(row['logscore_gain'])==0.;row['logscore_gain']='1e-12'
check_negative('local_delta_below_continuous_tolerance','scenario_per_landscape_changes.csv',alter_local,'Serialized local delta differs from exact forest-mean subtraction')
check_negative('continuous_mean_changed','scenario_model_changes.csv',lambda rr:selected(rr).__setitem__('logscore_gain_mean',str(float(selected(rr)['logscore_gain_mean'])+.01)),'paired_model_statistics')
for name,pin in scoring['outputs'].items():assert v.sha(readback/name)==pin,name
assert v.sha(vd/'summarize_effort_sensitivity.py')=='18de192be00e083f3b03d43f71ae37eea193206e23e9cf9ec59d09ca025c31d4'
output={'status':'PASS_VERIFIER_ONLY_SIGN_COUNT_FIX_FIXTURES','production_score_outputs_unchanged':True,'primary_scorer_unchanged':True,'models_refitted':False,'full_288_final_verification_still_required':True,'original_verifier_sha256':cache['verifier_sha256'],'repaired_verifier_sha256':v.sha(vd/'verify_effort_sensitivity.py'),'diagnostic_replay_cache_sha256':v.sha(cachepath),'fixture_script_sha256':v.sha(Path(__file__)),'positive_aggregate_check':result,'negative_tests':negative,'scoring_receipt_sha256':v.sha(readback/'scoring_receipt.json'),'fixture_dir':str(fixture)}
(root/'v14_verifier_sign_count_fix_fixture.json').write_text(json.dumps(output,indent=2)+'\n')
print('FIXTURE_SUCCESS',output['repaired_verifier_sha256'],flush=True)
