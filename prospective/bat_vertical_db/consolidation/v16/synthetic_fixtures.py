#!/usr/bin/env python3
"""Focused v16 numerical fixtures; no real observations or outcomes are read."""
from __future__ import annotations
import argparse
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import run_transfer_diagnostics as p


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def close(a, b, tolerance=1e-12):
    check(abs(a-b) <= tolerance, f"Expected {b}, found {a}")


def rejects(action, label):
    try:
        action()
    except ValueError:
        return label
    raise AssertionError("Failure was not rejected: " + label)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args=parser.parse_args()
    passed=[]
    train=np.array([[0.]*6,[2.]*6]);mean=np.ones(6);sd=np.ones(6)
    g=p.geometry(train,np.ones(6),mean,sd,['a','b'])
    for field in p.NOVELTY:close(g[field],1.)
    check(json.loads(g['nearest_taxon_keys'])==['a','b'],'Exact nearest ties lost')
    check(all(g[x]==0 for x in p.RANGE),'Interior marginal range marked outside')
    passed.append('six_feature_RMS_and_symmetric_nearest_ties')

    boundary=p.geometry(train,np.zeros(6),mean,sd,['a','b'])
    check(all(boundary[x]==0 for x in p.RANGE),'Boundary must be range-contained')
    outside=np.zeros(6);outside[0]=np.nextafter(0.,-np.inf)
    g=p.geometry(train,outside,mean,sd,['a','b'])
    check(g['range6_outside']==g['range_w4_outside']==1 and g['outside_log_FL']==1,'Raw strict range boundary changed')
    passed.append('inclusive_range_boundary_and_nextafter_outside')

    target=np.array([4.,1.,1.,1.,1.,1.])
    g=p.geometry(train,target,mean,sd,['a','b'])
    close(g['novelty_6'],math.sqrt(1.5));close(g['novelty_w4'],math.sqrt(1.75))
    check(json.loads(g['nearest_taxon_keys'])==['b'],'Wrong nearest training taxon')
    check(g['range_w4_outside']==1 and g['range_pf_outside']==g['range_diet_outside']==0,'Block range labels differ')
    passed.append('dimension_normalized_block_distances')

    almost=np.array([[0.]*6,[5e-13]*6])
    g=p.geometry(almost,np.ones(6),np.zeros(6),sd,['a','b'])
    check(g['novelty_6']<1 and json.loads(g['nearest_taxon_keys'])==['a','b'],'Nearest-label tolerance altered the actual minimum')
    close(g['novelty_6'],1.-5e-13,2e-16)
    passed.append('nearest_label_tolerance_does_not_round_distance')

    rows=[]
    for key,value in [('a',0.),('a',0.),('a',0.),('b',2.)]:
        rows.append(dict(taxon_key=key,genus=key,**{name:value for name in p.FEATURES}))
    df=pd.DataFrame(rows)
    frozen=dict(trait_scaling_keys=['a','b'],trait_mean=[1.]*5,trait_sd=[1.]*5,plant_fraction_mean=1.,plant_fraction_sd=1.)
    taxa,means,sds,error=p.reconstruct_scaling(df,frozen)
    check(len(taxa)==2,'Repeated taxon rows used to weight scaling');close(error,0.)
    check(np.array_equal(means,np.ones(6)) and np.array_equal(sds,np.ones(6)),'PopulationSD or unique-taxonomy scaler differs')
    passed.append('unique_taxon_population_scaling')
    damaged=df.copy();damaged.loc[1,'log_FL']=.1
    passed.append(rejects(lambda:p.unique_taxa(damaged),'inconsistent_repeated_taxon_rejected'))
    wrong=dict(frozen,trait_mean=[2.,1.,1.,1.,1.])
    passed.append(rejects(lambda:p.reconstruct_scaling(df,wrong),'leaky_or_altered_scaler_rejected'))

    vals=p.interval_diagnostics(np.array([3,0,10,2]),np.array([10]*4),np.array([1,2,2,2]),np.array([7,8,8,8]),90)
    check(np.array_equal(vals['covered_90'],[1,0,0,1]),'Count coverage boundaries changed')
    check(np.array_equal(vals['miss_below_90'],[0,1,0,0]) and np.array_equal(vals['miss_above_90'],[0,0,1,0]),'Interval miss directions differ')
    check(np.allclose(vals['interval_score_90'],[.6,4.6,4.6,.6],rtol=0,atol=1e-12),'90% interval score formula differs')
    vals95=p.interval_diagnostics(0,10,2,8,95);close(float(vals95['interval_score_95']),8.6)
    passed.append('fraction_interval_score_width_tail_penalties_and_inclusive_coverage')
    passed.append(rejects(lambda:p.interval_diagnostics(0,0,0,0,90),'zero_capture_total_rejected'))
    passed.append(rejects(lambda:p.interval_diagnostics(1,10,8,2,90),'reversed_count_interval_rejected'))

    cases=[(1,1,'both_improve'),(-1,1,'mae_only_improves'),(1,-1,'log_only_improves'),(-1,-1,'both_worsen'),(0,1,'any_exact_tie'),(1,0,'any_exact_tie'),(0,0,'any_exact_tie'),(1e-300,-1e-300,'log_only_improves')]
    check(all(p.discordance(a,b)==label for a,b,label in cases),'Exact sign classification differs')
    passed.append('exact_zero_and_tiny_nonzero_score_discordance')

    rho,status=p.spearman_no_p([0,0,1,2],[0,1,2,3]);close(rho,3/math.sqrt(10))
    check(status=='defined','Tied ranks should be defined')
    check(p.spearman_no_p([1,1,1],[0,1,2])==(None,'constant_predictor'),'Constant predictor must stay undefined')
    check(p.spearman_no_p([0,1,2],[1,1,1])==(None,'constant_endpoint'),'Constant endpoint must stay undefined')
    check(p.spearman_no_p([0,1],[0,1])==(None,'too_few_forests'),'Too few forests must stay undefined')
    close(p.spearman_no_p([0,1e-20,2e-20],[0,1,2])[0],1.)
    passed.append('average_rank_spearman_and_undefined_cases_without_rank_epsilon')

    records=[]
    for i,(forest,taxon,w,log,mae,out) in enumerate([('A','a',1/6,1,-1,0),('A','b',1/6,2,2,0),('A','c',1/6,-1,1,1),('B','c',1/2,-2,-2,1)]):
        records.append(dict(scenario_id='nominal_6_7',mode=p.MODES[2],comparison='traits_beyond_diet',landscape_id=forest,panel_id=forest+'panel',taxon_key=taxon,genus=taxon,pair_id=str(i),final_row_weight=w,novelty_6=i+1,range6_outside=out,logscore_gain=log,absolute_error_reduction=mae,discordance_category=p.discordance(log,mae)))
    table=pd.DataFrame(records);groups,quadrants,error=p.make_groups(table)
    close(error,0.,1e-15)
    outside=groups[(groups.grouping=='range6') & (groups.group_id=='range_outside')].iloc[0]
    close(outside['weight_mass'],2/3);close(outside['logscore_gain_mean'],-1.75)
    check(abs(outside['logscore_gain_mean']-(-1.5))>.1,'Subgroup forests were incorrectly reweighted equally')
    check(len(quadrants)==5 and quadrants.loc[quadrants.discordance_category=='any_exact_tie','weight_mass'].iloc[0]==0,'Empty tie category not retained')
    for name in ('range6','taxon','genus'):
        sel=groups[groups.grouping==name];close(sel.weight_mass.sum(),1.)
        close(sel.logscore_gain_global_contribution.sum(),-2/3)
    passed.append('original_weight_subgroup_conservation_and_no_subgroup_forest_reweighting')

    raw=pd.DataFrame({'a':[1.,np.nextafter(1.,np.inf),1e-300,-0.], 'b':[4.,3.,2.,1.]})
    rt=p.roundtrip(raw,['a','b'])
    check(np.array_equal(raw.to_numpy(),rt.to_numpy()),'CSV roundtrip changed a rank input')
    check(len(set(rt.a))==4,'Close unequal values were merged')
    passed.append('17_digit_roundtrip_keeps_exact_rank_values')

    forests=pd.DataFrame([dict(scenario_id='nominal_6_7',mode=p.MODES[2],comparison='traits_beyond_diet',landscape_id=label,novelty_6=float(i),logscore_gain=float(y),absolute_error_reduction=float(-y)) for i,(label,y) in enumerate(zip(['D','A','C','B'],[2,3,1,4]))])
    associations,deletions=p.make_associations(forests)
    check(len(associations)==2 and len(deletions)==8,'Deletion census differs')
    for endpoint in ('logscore_gain','absolute_error_reduction'):
        check(set(deletions[deletions.endpoint==endpoint].omitted_landscape_id)=={'A','B','C','D'},'A delete-one forest was omitted')
    check(associations.loc[associations.endpoint=='logscore_gain','diagnostic_role'].iloc[0]=='main','Primary diagnostic mislabeled')
    passed.append('all_delete_one_forests_retained_and_primary_role_fixed')

    receipt=dict(status='PASS_SYNTHETIC_TRANSFER_DIAGNOSTIC_FIXTURES',tests=len(passed),passed=passed,
                 real_outcomes_read=False,model_fitted=False,
                 producer_sha256=hashlib.sha256(Path(p.__file__).read_bytes()).hexdigest(),
                 fixture_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 tolerances=dict(numeric_replay=1e-9,scaler=1e-12,nearest_label_only=1e-12,score_sign_epsilon=0,rank_epsilon=0))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps(receipt))

if __name__=='__main__':main()
