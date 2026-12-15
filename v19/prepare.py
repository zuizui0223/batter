from pathlib import Path
import pandas as pd,json
o=Path(__file__).resolve().parent
p=o.parent/'prospective'
q=p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer'
t=pd.read_csv(p/'bat_vertical_db/consolidation/v16/readback/row_support.csv')
f=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t[t['mode']=='leave_landscape_and_panel_genera'][['pair_id','novelty_6','range6_outside']+f].to_csv(o/'traits.csv',index=False)
a=pd.read_csv(p/'bat_vertical_db/consolidation/v15/readback/reference_row_predictions.csv')
a[(a['mode']=='leave_landscape_and_panel_genera')&(a.model=='TD')][['scenario_id','pair_id','panel_id','landscape_id','taxon_key','total_count','upper_count','predicted_mean_fraction','log_predictive_density']].to_csv(o/'pred.csv',index=False)
j=pd.DataFrame(json.load(open(q/'wing_convergence/gedi_profile_results.json'))['sites'])
s=pd.read_csv(q/'sdm_forest_inputs.csv')[['forest','canopy']].merge(j[['forest','low_0_10','centroid']],how='left')
s.to_csv(o/'forests.csv',index=False)
a[(a.scenario_id=='nominal_6_7')&a['mode'].str.startswith('leave')&a.pair_id.isin(t[t['mode'].str.endswith('genera')].pair_id)][['pair_id','mode','model','absolute_fraction_error']].to_csv(o/'compare.csv',index=False)
