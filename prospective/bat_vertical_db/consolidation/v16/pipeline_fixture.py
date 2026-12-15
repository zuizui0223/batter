#!/usr/bin/env python3
"""Exercise the complete v16 CSV pipeline using artificial outcomes/scores.

Only identifier and feature columns are read from the fixed data. Every capture,
prediction, interval and score below is artificial. Real prediction files are
never opened; the temporary fake files are removed after the fixture.
"""
from __future__ import annotations
import argparse
import collections
import hashlib
import json
import math
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import run_transfer_diagnostics as p


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,required=True)
    parser.add_argument('--design-manifest',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    columns=['pair_id','landscape_id','panel_id','taxon_key','genus',*p.FEATURES]
    data=p.read_csv(args.input_dir/'capture_jdf_diet_n5.csv',usecols=columns)
    data['upper_count']=1+np.arange(len(data))%9
    data['lower_count']=10-data['upper_count']
    data['count_total']=10
    by_id=data.set_index('pair_id',drop=False)
    support,geom=p.build_support(data,p.load(args.design_manifest))
    artificial=[]
    for scenario in p.SCENARIOS:
        for model_index,model in enumerate(p.MODELS):
            for i,s in support.iterrows():
                raw=by_id.loc[s.pair_id];y=int(raw.upper_count);pred=.45+.08*model_index+.01*(i%3-1)
                r={k:s[k] for k in p.ROW_IDENTIFIERS}
                r.update(kind='cv',model=model,scenario_id=scenario,scenario_effort_ratio=p.RATIOS[scenario],
                         fit_key=f'cv_{model}_{s.training_tag}',final_row_weight=s.final_row_weight,
                         diagnostics_passed=1,cv_mode_complete=1,taxon_seen_in_training=s.taxon_seen_in_training,
                         genus_seen_in_training=s.genus_seen_in_training,upper_count=y,lower_count=10-y,total_count=10,
                         observed_fraction=y/10,predicted_mean_fraction=pred,absolute_fraction_error=abs(pred-y/10),
                         signed_fraction_error=pred-y/10,log_predictive_density=-2+.07*model_index+.01*((i%7)-3)*model_index)
                for level,lower,upper in [(90,1+(model_index%2),9-(model_index%2)),(95,0,10)]:
                    r[f'predictive_count_lower_{level}']=lower;r[f'predictive_count_upper_{level}']=upper
                    r[f'covered_{level}']=int(lower<=y<=upper)
                artificial.append(r)
            for i in range(109):
                artificial.append(dict(kind='full',model=model,scenario_id=scenario))
    all_rows=pd.DataFrame(artificial)
    fake_cv=all_rows[all_rows.kind=='cv']
    metrics=[*p.BASE_METRICS,'covered_90','covered_95']
    frozen=[]
    for ident,rows in fake_cv.groupby(['scenario_id','mode','model'],sort=True):
        record=dict(zip(['scenario_id','mode','model'],ident),target_group='all_forests')
        forest_values={m:[] for m in metrics}
        for _,forest in rows.groupby('landscape_id',sort=True):
            for metric in metrics:
                panel_means=[math.fsum(float(v) for v in panel[metric])/len(panel)
                             for _,panel in forest.groupby('panel_id',sort=True)]
                forest_values[metric].append(math.fsum(panel_means)/len(panel_means))
        record.update({m:math.fsum(v)/len(v) for m,v in forest_values.items()});frozen.append(record)
    scores=pd.DataFrame(frozen);score_index=scores.set_index(['scenario_id','mode','model'])
    new_comparisons=[];old_comparisons=[]
    for scenario in p.SCENARIOS:
        for mode in p.MODES:
            for comparison,previous,added in p.COMPARISONS:
                a,b=score_index.loc[(scenario,mode,previous)],score_index.loc[(scenario,mode,added)]
                r=dict(scenario_id=scenario,mode=mode,target_group='all_forests',comparison=comparison,
                       logscore_gain_mean=float(b.log_predictive_density-a.log_predictive_density),
                       absolute_error_reduction_mean=float(a.absolute_fraction_error-b.absolute_fraction_error))
                (old_comparisons if comparison=='traits_beyond_diet' else new_comparisons).append(r)
    with tempfile.TemporaryDirectory(prefix='v16_synthetic_pipeline_') as directory:
        tmp=Path(directory)
        paths={name:tmp/(name+'.csv') for name in ('v15_row_predictions','v15_reference_row_predictions',
                   'v15_model_scores','v15_model_comparison','v15_reference_model_comparison')}
        fake_new=all_rows[all_rows.model.isin(['DW','DA'])]
        fake_ref=all_rows[all_rows.model.isin(['D','TD'])]
        fake_new.to_csv(paths['v15_row_predictions'],index=False,float_format='%.17g')
        fake_ref.to_csv(paths['v15_reference_row_predictions'],index=False,float_format='%.17g')
        scores.to_csv(paths['v15_model_scores'],index=False,float_format='%.17g')
        pd.DataFrame(new_comparisons).to_csv(paths['v15_model_comparison'],index=False,float_format='%.17g')
        pd.DataFrame(old_comparisons).to_csv(paths['v15_reference_model_comparison'],index=False,float_format='%.17g')
        predictions,audit=p.build_predictions(paths,data,support)
        contrasts=p.build_contrasts(predictions)
        calibration,forest_calibration=p.make_calibration(predictions)
        forest_contrasts=p.make_forest_contrasts(contrasts)
        serialized=p.roundtrip(forest_contrasts,p.FOREST_CONTRAST_FIELDS)
        associations,deletions=p.make_associations(serialized)
        groups,discordance,conservation=p.make_groups(contrasts)
        frozen_audit=p.check_frozen_aggregates(paths,calibration,contrasts,forest_contrasts)
        tables={'row_support.csv':support,'cv_predictions.csv':predictions,'row_contrasts.csv':contrasts,
                'forest_contrasts.csv':forest_contrasts,'model_calibration.csv':calibration,
                'forest_calibration.csv':forest_calibration,'forest_associations.csv':associations,
                'delete_one_forest_associations.csv':deletions,'group_contributions.csv':groups,
                'score_discordance.csv':discordance}
        counts={name:len(frame) for name,frame in tables.items()}
        p.require(counts==p.EXPECTED_OUTPUT_ROWS,'Synthetic pipeline census differs')
        for name,table in tables.items():
            text=p.csv_text(table,p.OUTPUT_FIELDS[name]);p.require(bool(text),'Empty synthetic CSV')
        failures=[]
        damaged=fake_new.iloc[:-1]
        damaged.to_csv(paths['v15_row_predictions'],index=False,float_format='%.17g')
        try:p.build_predictions(paths,data,support)
        except ValueError:failures.append('missing_source_row_rejected')
        fake_new.to_csv(paths['v15_row_predictions'],index=False,float_format='%.17g')
        damaged=fake_new.copy();i=damaged.index[damaged.kind=='cv'][0];damaged.loc[i,'upper_count']=123
        damaged.to_csv(paths['v15_row_predictions'],index=False,float_format='%.17g')
        try:p.build_predictions(paths,data,support)
        except ValueError:failures.append('wrong_source_outcome_rejected')
        p.require(len(failures)==2,'Synthetic damaged inputs were not rejected')
    receipt=dict(status='PASS_ARTIFICIAL_OUTCOME_FULL_PIPELINE_FIXTURE',real_outcome_columns_read=False,
                 real_prediction_files_read=False,artificial_capture_counts=True,artificial_predictions_and_scores=True,
                 model_fitted=False,columns_read=columns,counts=counts,negative_fixtures=failures,
                 source_reconstruction=audit,frozen_aggregate_reconstruction=frozen_audit,
                 subgroup_conservation_max_abs_error=conservation,
                 producer_sha256=p.sha(Path(p.__file__)),fixture_sha256=p.sha(__file__),
                 feature_source_sha256=p.sha(args.input_dir/'capture_jdf_diet_n5.csv'),design_sha256=p.sha(args.design_manifest))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps(receipt))

if __name__=='__main__':main()
