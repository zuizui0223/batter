#!/usr/bin/env python3
"""Materialize eight declared v11 sensitivity rosters using unchanged v09 fold rules.
No fit, score, source modification, imputation, or support-floor relaxation.
"""
from __future__ import annotations
import argparse, collections, csv, hashlib, json, pathlib
import numpy as np

TRAITS=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
MODES=['leave_landscape','leave_landscape_and_panel_species','leave_landscape_and_panel_genera']
COHORTS=['capture_gedi_n10','capture_gedi_vouchers2_n5','capture_gedi_exact_spelling_n5','capture_gedi_exact_no_collision_n5','capture_gedi_no_gap_placement_n5','capture_gedi_without_madre2012_n5','capture_gedi_no_unverified_zero_n5','capture_gedi_no_nominal_amana_n5']
CORE='capture_gedi_core_n5'
SOURCE_SHA='8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71'
CONTRACT_SHA='ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567'
LEDGER_SHA='b64a07f918859a4dba96ad0229e2d0d007b6cb0e80c947c59dbc6a741835a4aa'
CORE_SHA='e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def require(x,m):
    if not x:raise ValueError(m)
def readcsv(p):return list(csv.DictReader(p.open()))
def load(p):return json.loads(p.read_text())
def dump(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def roster_hash(ids):return hashlib.sha256(('\n'.join(ids)+'\n').encode()).hexdigest()
def describe(rows):
    return dict(pairs=len(rows),keys=len({r['taxon_key'] for r in rows}),genera=len({r['genus'] for r in rows}),landscapes=len({r['landscape_id'] for r in rows}),campaigns=len({r['campaign_id'] for r in rows}),panels=len({r['panel_id'] for r in rows}))

def make_folds(name,rows):
    """Literal v09 operations/order, including post-purge singleton removal."""
    answer=[]
    for held in sorted({r['landscape_id'] for r in rows}):
        target=[r for r in rows if r['landscape_id']==held];outside=[r for r in rows if r['landscape_id']!=held]
        for panel in sorted({r['panel_id'] for r in target}):
            test=[r for r in target if r['panel_id']==panel];tk={r['taxon_key'] for r in test};tg={r['genus'] for r in test}
            for mode in MODES:
                train=[r for r in outside if (mode!='leave_landscape_and_panel_species' or r['taxon_key'] not in tk) and (mode!='leave_landscape_and_panel_genera' or r['genus'] not in tg)]
                pc=collections.Counter(r['panel_id'] for r in train);train=[r for r in train if pc[r['panel_id']]>=2]
                st,tt=describe(train),describe(test);why=[]
                for field,n in [('landscapes',5),('keys',8),('genera',5)]:
                    if st[field]<n:why.append('train_'+field+'_below_'+str(n))
                if tt['keys']<2:why.append('test_panel_keys_below_2')
                ut={r['taxon_key']:r for r in train};uf={r['landscape_id']:r for r in train}
                tr=np.array([[r[t] for t in TRAITS] for r in ut.values()]);en=np.array([r['foliage_centroid_m'] for r in uf.values()]);scale=None
                if len(tr) and len(en):
                    tm=tr.mean(0);ts=tr.std(0);em=float(en.mean());es=float(en.std())
                    if np.any(ts<=1e-10) or es<=1e-10:why.append('training_predictor_constant')
                    else:scale=dict(trait_mean=tm.tolist(),trait_sd=ts.tolist(),forest_mean=em,forest_sd=es,trait_scaling_keys=sorted(ut),forest_scaling_landscapes=sorted(uf))
                else:why.append('empty_training_scale')
                require(not ({r['landscape_id'] for r in train}&{held}),'landscape leakage')
                if mode.endswith('_species'):require(not ({r['taxon_key'] for r in train}&tk),'species leakage')
                if mode.endswith('_genera'):require(not ({r['genus'] for r in train}&tg),'genus leakage')
                fid='|'.join([name,mode,panel])
                answer.append(dict(fold_id=fid,cohort=name,mode=mode,held_landscape=held,test_panel=panel,train_pair_ids=[r['pair_id'] for r in train],test_pair_ids=[r['pair_id'] for r in test],train_pairs=len(train),train_keys=st['keys'],train_genera=st['genera'],train_landscapes=st['landscapes'],test_pairs=len(test),test_keys=tt['keys'],test_keys_seen_in_training=sum(r['taxon_key'] in ut for r in test),scaling=scale,support_eligible=not why,failure_reasons=';'.join(why),no_test_outcomes_used_for_scaling=True,fitted=False))
    return answer

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['input-dir','v10-result-dir','v10-code-dir','source-ledger','out-dir']:ap.add_argument('--'+name,type=pathlib.Path,required=True)
    a=ap.parse_args();inp,base,code,ledger,out=[getattr(a,n).resolve() for n in ['input_dir','v10_result_dir','v10_code_dir','source_ledger','out_dir']]
    require(sha(inp/'capture_gedi_core_n5.csv')==CORE_SHA,'Frozen core differs')
    require(sha(code/'run_models.py')==SOURCE_SHA and sha(code/'CONTRACT.json')==CONTRACT_SHA,'Frozen v10 producer/contract differs')
    require(sha(ledger)==LEDGER_SHA,'Pinned nominal-effort ledger differs')
    evidence=[r for r in readcsv(ledger) if r['method']=='capture' and r['forest']=='Amana' and r['candidate_campaign_id']=='capture_Amana' and r['condition']=='pooled']
    require(len(evidence)==1 and evidence[0]['effort_class']=='nominal_net_number','Nominal source evidence mismatch')
    rows=readcsv(inp/'capture_gedi_core_n5.csv');ids=[r['pair_id'] for r in rows];byid={r['pair_id']:r for r in rows}
    require(len(ids)==len(byid)==99 and ids==sorted(ids),'Frozen ordered99-row core required')
    numeric=['lower_count','upper_count','count_total','effort_ratio','log_effort_offset','FL','LD3','LD5','AR','PF',*TRAITS,'foliage_centroid_m']
    archived={r['pair_id']:r for r in readcsv(inp/'pair_decisions_v09.csv')}
    for r in rows:
        for field in numeric:
            require(float(r[field])==float(archived[r['pair_id']][field]),r['pair_id']+': count/feature differs from archive')
            r[field]=float(r[field])
    definitions={d['name']:d for d in load(inp/'cohort_definitions.json')};membership=readcsv(inp/'cohort_membership.csv');old_summary=load(inp/'summary.json')
    old_folds={r['fold_id']:r for r in load(inp/'fold_membership_and_train_scaling.json')};old_support={r['fold_id']:r for r in readcsv(inp/'fold_support.csv')}
    K=np.load(inp/'phylogeny_JDF29_verified.npz',allow_pickle=False);keys=[str(k) for k in K['names']]
    require(keys==sorted({r['taxon_key'] for r in rows}),'Kernel/core key roster differs')
    require(hashlib.sha256(np.asarray(K['cov'],dtype='<f8').tobytes()).hexdigest()=='0f7718ee2c996f7849101aced9d0e9a7f7a46ab4d7983cc21c223a8a2a266320','Verified covariance differs')
    cohorts=[];folds=[];archived_comparison=[];max_scale_difference=0.
    for name in COHORTS:
        if name in definitions:
            keep={r['pair_id'] for r in membership if r['cohort']==name and r['included']=='1'}
            definition=definitions[name];provenance='exact_frozen_v09_roster'
        else:
            preliminary=[r for r in rows if not (r['method']=='capture' and r['landscape_id']=='Amana' and r['campaign_id']=='capture_Amana' and r['condition']=='pooled')]
            pc=collections.Counter(r['panel_id'] for r in preliminary);keep={r['pair_id'] for r in preliminary if pc[r['panel_id']]>=2}
            definition=dict(name=name,base_cohort=CORE,excluded_source=dict(method='capture',landscape_id='Amana',campaign_id='capture_Amana',condition='pooled',effort_class='nominal_net_number'),min_panel=2)
            provenance='v09_planned_nominal_source_sensitivity_first_operationalized_before_v11_fits'
        require(keep<set(ids),name+': expected strict core subset')
        retained=[r for r in rows if r['pair_id'] in keep];retained_ids=[r['pair_id'] for r in retained]
        if name in definitions:require(roster_hash(retained_ids)==old_summary['cohort_roster_sha256'][name],name+': frozen v09 roster hash differs')
        cf=make_folds(name,retained)
        for f in cf:
            core_id='|'.join([CORE,f['mode'],f['test_panel']]);old=old_folds[core_id]
            f.update(core_fold_id=core_id,core_fold_support_eligible=old['support_eligible'],train_pair_ids_added_vs_core_fold=sorted(set(f['train_pair_ids'])-set(old['train_pair_ids'])),train_pair_ids_removed_vs_core_fold=sorted(set(old['train_pair_ids'])-set(f['train_pair_ids'])),test_pair_ids_removed_vs_core_fold=sorted(set(old['test_pair_ids'])-set(f['test_pair_ids'])))
            require(set(f['test_pair_ids'])<=set(old['test_pair_ids']),'Sensitivity test rows exceed original core panel')
            if name in ['capture_gedi_n10','capture_gedi_vouchers2_n5']:
                frozen=old_folds[f['fold_id']];support=old_support[f['fold_id']]
                for field in ['train_pair_ids','test_pair_ids','support_eligible','no_test_outcomes_used_for_scaling']:require(f[field]==frozen[field],f['fold_id']+': archived '+field+' differs')
                require(f['failure_reasons']==support['failure_reasons'],f['fold_id']+': failure reasons differ')
                for field in ['train_pairs','train_keys','train_genera','train_landscapes','test_pairs','test_keys','test_keys_seen_in_training']:require(f[field]==int(support[field]),f['fold_id']+': support count differs')
                require((f['scaling'] is None)==(frozen['scaling'] is None),'Scale presence differs')
                if f['scaling'] is not None:
                    for field in ['trait_scaling_keys','forest_scaling_landscapes']:require(f['scaling'][field]==frozen['scaling'][field],'Scale roster differs')
                    for field in ['trait_mean','trait_sd','forest_mean','forest_sd']:
                        diff=float(np.max(np.abs(np.asarray(f['scaling'][field])-np.asarray(frozen['scaling'][field]))));max_scale_difference=max(max_scale_difference,diff);require(diff<1e-12,'Archived scaler differs')
                archived_comparison.append(f['fold_id'])
        support={}
        for mode in MODES:
            ff=[f for f in cf if f['mode']==mode];ok=[f for f in ff if f['support_eligible']]
            support[mode]=dict(candidate_panel_folds=len(ff),supported_panel_folds=len(ok),supported_landscapes=len({f['held_landscape'] for f in ok}),unsupported_fold_ids=[f['fold_id'] for f in ff if not f['support_eligible']],supported_test_pair_count=len({i for f in ok for i in f['test_pair_ids']}))
        cohorts.append(dict(name=name,definition=definition,provenance_class=provenance,retained_pair_ids=retained_ids,removed_core_pair_ids=sorted(set(ids)-keep),retained_roster_sha256=roster_hash(retained_ids),counts=describe(retained),strict_core_subset=True,counts_effort_traits_unchanged=True,additional_phylogenetic_keys=[],support=support))
        folds.extend(cf)
    # A changed test-panel taxon roster can restore training rows removed by an
    # original strict fold. Retain exact additions/removals instead of claiming
    # every sensitivity training set is itself a subset of the v10 training set.
    groups={}
    for f in folds:
        if not f['support_eligible']:continue
        train=sorted(f['train_pair_ids']);tag=roster_hash(train)[:16]
        g=groups.setdefault(tag,dict(tag=tag,train_pair_ids=train,test_pair_ids=set(),fold_ids=[],modes=set(),cohorts=set()))
        require(g['train_pair_ids']==train,'Training hash collision')
        g['test_pair_ids'].update(f['test_pair_ids']);g['fold_ids'].append(f['fold_id']);g['modes'].add(f['mode']);g['cohorts'].add(f['cohort'])
    base_receipt=load(base/'execution_receipt.json')
    require(base_receipt['complete'] is True and base_receipt['analysis_ready'] is True,'Original v10 execution must remain complete and verified')
    old_jobs={j['tag']:j for j in load(base/'job_manifest.json')['jobs']};jobs=[]
    for tag,g in sorted(groups.items()):
        for field in ['test_pair_ids','fold_ids','modes','cohorts']:g[field]=sorted(g[field])
        sources={};coverage=True;reason='no_exact_v10_training_set'
        if tag in old_jobs:
            require(g['train_pair_ids']==old_jobs[tag]['train_pair_ids'],'v10 training-tag collision')
            reason='v10_saved_test_predictions_do_not_cover_v11_union'
            for model in ['M1','M2']:
                key=f'cv_{model}_{tag}';jp=base/'fits'/(key+'.json');meta=load(jp);npz=base/'fits'/meta['posterior_npz']
                require(meta['state']=='completed' and meta['kind']=='cv' and meta['model']==model and meta['fit_key']==key,key+': source identity differs')
                require(sha(jp)==base_receipt['verified_fit_file_hashes'][key]['metadata_sha256'] and sha(npz)==base_receipt['verified_fit_file_hashes'][key]['posterior_npz_sha256'],key+': source differs from original execution receipt')
                require(meta['source_code_sha256']==SOURCE_SHA and meta['contract_sha256']==CONTRACT_SHA and meta['diagnostics']['passed'] is True,key+': invalid frozen v10 source')
                require(sorted(meta['train_pair_ids'])==g['train_pair_ids'] and sha(npz)==meta['posterior_npz_sha256'],key+': v10 source content differs')
                with np.load(npz,allow_pickle=False) as z:posterior_ids=[str(i) for i in z['test_pair_ids']]
                require(posterior_ids==meta['test_pair_ids'],key+': posterior row IDs differ')
                coverage=coverage and set(g['test_pair_ids'])<=set(posterior_ids)
                sources[model]=dict(fit_key=key,metadata_sha256=sha(jp),posterior_npz_sha256=sha(npz),available_test_pair_ids=posterior_ids)
            if coverage:reason='exact_training_ids_and_both_v10_posteriors_cover_all_required_tests'
        else:coverage=False
        g['owner']='REUSE' if coverage else 'NEW';g['ownership_reason']=reason
        g['reuse_source_fit_keys']={m:sources[m]['fit_key'] for m in sources} if coverage else {}
        g['reuse_source_files']=sources if coverage else {}
        g['v10_training_match']=tag in old_jobs;jobs.append(g)
    pins={name:sha(inp/name) for name in ['capture_gedi_core_n5.csv','pair_decisions_v09.csv','cohort_membership.csv','cohort_definitions.json','fold_membership_and_train_scaling.json','fold_support.csv','phylogeny_JDF29_verified.npz','MODEL_SPEC.md','summary.json']}
    counts=dict(cohorts=len(cohorts),candidate_panel_folds=len(folds),supported_panel_folds=sum(f['support_eligible'] for f in folds),unsupported_panel_folds=sum(not f['support_eligible'] for f in folds),unique_training_jobs=len(jobs),reuse_jobs=sum(j['owner']=='REUSE' for j in jobs),new_jobs=sum(j['owner']=='NEW' for j in jobs),new_model_fits=2*sum(j['owner']=='NEW' for j in jobs),reused_model_fits=2*sum(j['owner']=='REUSE' for j in jobs),folds_with_training_additions_vs_core=sum(bool(f['train_pair_ids_added_vs_core_fold']) for f in folds))
    design=dict(schema_version='batverticaldb_v11_sensitivity_design_v1',status='PRE_FIT_DESIGN_AND_OWNERSHIP_FROZEN',date_jst='2026-12-14',models=['M1','M2'],shards_per_model=8,base_source_code_sha256=SOURCE_SHA,base_contract_sha256=CONTRACT_SHA,base_scorer_sha256=sha(code/'summarize.py'),input_pins=pins,v10_reference_pins={name:sha(base/name) for name in ['job_manifest.json','execution_receipt.json','final_owner_readback_receipt.json']},source_ledger=dict(sha256=LEDGER_SHA,git_blob_sha1='5464efb57a4ea15a6caf24d505cae6fd044f2a1c',repository_path='manuscripts/forest_structure_resources/FIELD_SOURCE_LEDGER_v1.0.2.csv',capture_amana_evidence=evidence[0]),numerical_universe=dict(core_pair_ids=ids,taxon_keys=keys,landscapes=sorted({r['landscape_id'] for r in rows}),source_cohort=CORE,source_counts_and_features_unchanged=True),frozen_rules=dict(min_training_landscapes=5,min_training_keys=8,min_training_genera=5,min_test_panel_keys=2,post_purge_training_panel_min_keys=2,scaling='unique training taxa and landscapes; population SD(ddof=0); v09 insertion order',training_constant_threshold=1e-10),counts=counts,cohorts=cohorts,folds=folds,jobs=jobs,unsupported_folds=[f for f in folds if not f['support_eligible']],archived_fold_equivalence=dict(cohorts=['capture_gedi_n10','capture_gedi_vouchers2_n5'],fold_count=len(archived_comparison),all_train_test_rosters_support_and_reasons_equal=True,maximum_scaling_abs_difference=max_scale_difference),ownership_rule='Exact training-ID groups across all cohorts; union required test IDs. REUSE both models only if both frozen v10 posteriors already include every required test ID. Otherwise NEW both. No fit score used.',model_fitted=False,new_independent_holdout=0,deferred_variants=['capture_gedi_n1','capture_gedi_include_pinkaiti_n5','diet alternatives','first-capture coverage alternative','positive-both-strata response-selected diagnostic'],builder_sha256=sha(pathlib.Path(__file__)))
    out.mkdir(parents=True,exist_ok=True);dump(out/'design_manifest.json',design);dump(out/'ownership_manifest.json',dict(design_counts=counts,jobs=jobs,rule=design['ownership_rule'],model_fitted=False))
    with (out/'fold_support.csv').open('w',newline='') as f:
        cols=['fold_id','cohort','mode','held_landscape','test_panel','train_pairs','train_keys','train_genera','train_landscapes','test_pairs','test_keys','test_keys_seen_in_training','support_eligible','failure_reasons','core_fold_id','core_fold_support_eligible'];w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows({k:r[k] for k in cols} for r in folds)
    dump(out/'data_hash_pins.json',dict(input_pins=pins,base_source_code_sha256=SOURCE_SHA,base_contract_sha256=CONTRACT_SHA,base_scorer_sha256=design['base_scorer_sha256'],source_ledger_sha256=LEDGER_SHA,design_manifest_sha256=sha(out/'design_manifest.json')))
    print(json.dumps(dict(counts=counts,cohorts=[dict(name=c['name'],counts=c['counts'],support=c['support']) for c in cohorts],archived_fold_equivalence=design['archived_fold_equivalence'],design_manifest_sha256=sha(out/'design_manifest.json')),indent=2))

if __name__=='__main__':main()
