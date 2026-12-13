#!/usr/bin/env python3
"""Prepare pinned BatVerticalDB development cohorts and design matrices; never fit.

Outputs retain archive names/count units. Original source tables and admission
flags are immutable. Folds are retrospective support checks, not validation.
"""
from __future__ import annotations
import argparse, collections, csv, hashlib, json, math, pathlib, re, shutil, sqlite3
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DIET = ['det_inv','det_vend','det_vect','det_vfish','det_vunk','det_scav',
        'det_fruit','det_nect','det_seed','det_plantother']
TRAITS = ['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
SOURCE_ISSUES = {
    ('capture','PedrasGrandes'): 'stratum_confounded_with_survey_year',
    ('capture','Tolima'): 'effort_ratio_unverified',
    ('capture','Pinkaiti'): 'archived_cells_margin_conflict_and_rounded_effort',
    ('capture','Catuaba'): 'effort_ratio_conflict_0.625_vs_0.25',
    ('acoustic','Greensboro'): 'horizontal_habitat_confounded_with_height',
}
PLACEMENT_FLAGS = {'Makiling':'different_gap_and_ground_locations',
                   'RioDoce':'upper_nets_preferentially_in_gaps'}

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def finite(x):
    try: return math.isfinite(float(x))
    except (TypeError, ValueError): return False
def binomial(x):
    return bool(re.fullmatch(r'[a-z-]+_[a-z-]+', x or '')) and not any(
        t in (x or '').split('_') for t in ['sp','spp','cf','aff'])
def check(condition, message):
    if not condition: raise ValueError(message)
def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
def writecsv(path, rows):
    check(bool(rows), 'empty output '+str(path))
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def readtable(c, t): return [dict(r) for r in c.execute('SELECT * FROM '+t)]
def table(c, name, rows, key):
    check(bool(rows), 'empty table '+name)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    q=lambda x:'"'+x.replace('"','""')+'"'
    c.execute('CREATE TABLE '+q(name)+' ('+','.join(q(x) for x in fields)+')')
    c.executemany('INSERT INTO '+q(name)+' VALUES ('+','.join('?' for _ in fields)+')',
                  [[r.get(k) for k in fields] for r in rows])
    c.execute('CREATE UNIQUE INDEX '+q(name+'_unique')+' ON '+q(name)+
              '('+','.join(q(x) for x in key)+')')
def describe(rows):
    taxa=collections.defaultdict(set);panels=collections.defaultdict(set)
    for r in rows:
        taxa[r['taxon_key']].add(r['landscape_id'])
        panels[r['panel_id']].add(r['taxon_key'])
    return dict(pairs=len(rows),keys=len(taxa),genera=len({r['genus'] for r in rows}),
                landscapes=len({r['landscape_id'] for r in rows}),
                campaigns=len({r['campaign_id'] for r in rows}),panels=len(panels),
                panels_at_least_5_keys=sum(len(x)>=5 for x in panels.values()),
                keys_in_at_least_3_landscapes=sum(len(x)>=3 for x in taxa.values()))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir',type=pathlib.Path,required=True)
    ap.add_argument('--out-dir',type=pathlib.Path,required=True)
    a=ap.parse_args();inp=a.input_dir.resolve();out=a.out_dir.resolve()
    check(inp!=out,'input and output must differ')
    out.mkdir(parents=True,exist_ok=True)
    check(not (out/'BatVerticalDB_v0.9_design.sqlite').exists(), 'use a fresh output directory')
    manifest=json.loads((HERE/'input_manifest.json').read_text())
    for name,digest in manifest['members'].items():
        check(sha(inp/name)==digest,'pinned input changed: '+name)
    origin=json.loads((inp/'summary.json').read_text())
    check(origin['taxonomy_synonym_schema_succeeded'],'v08 synonym schema did not succeed')
    db=inp/'BatVerticalDB_v0.8_internal.sqlite'
    with sqlite3.connect('file:'+str(db)+'?mode=ro',uri=True) as c:
        c.row_factory=sqlite3.Row
        check(c.execute('PRAGMA integrity_check').fetchone()[0]=='ok','source integrity')
        binary=readtable(c,'binary_observations');native=readtable(c,'native_observations')
        prior_tables=[r[0] for r in c.execute("SELECT name FROM sqlite_master WHERE type='table'")]
        prior_rows={t:[tuple(r) for r in c.execute('SELECT * FROM '+t)] for t in prior_tables}
        tax=readtable(c,'taxonomy_name_audit');links=readtable(c,'taxonomy_candidate_links')
        coverage={r['taxon_key']:r for r in readtable(c,'species_feature_coverage')}
        values=readtable(c,'trait_source_values');environment=readtable(c,'forest_environment_sources')
        oldpairs={r['pair_id']:r for r in readtable(c,'pair_join_coverage')}
    check(len(binary)==1458 and len(native)==2960,'source observation cardinalities')
    exact={r['taxon_key']:r for r in links if r['relation']=='exact_accepted_name'}
    check(len(exact)==171,'independent exact spelling count')
    taxout=[]
    for r in tax:
        e=exact.get(r['taxon_key'],{})
        taxout.append(dict(taxon_key=r['taxon_key'],v08_name_state=r['name_match_status'],
            has_exact_accepted_spelling=int(bool(e)),exact_mdd_id=e.get('candidate_id'),
            exact_accepted_name=e.get('candidate_name'),
            has_multiple_authorless_candidates=int(r['candidate_count']>1),
            candidate_count=r['candidate_count'],candidate_names=r['candidate_names'],
            concept_verified=0,automatic_rekey=0))
    taxmap={r['taxon_key']:r for r in taxout}
    vm={(r['taxon_key'],r['source'],r['source_field']):r['numeric_value'] for r in values}
    def value(key,source,field):return vm.get((key,source,field))
    ged={r['landscape_id']:r for r in environment if r['source']=='gedi'}
    grouped=collections.defaultdict(list)
    for r in binary: grouped[r['pair_id']].append(r)
    check(len(grouped)==729,'pair count')
    pairs=[]
    for pid,rr in sorted(grouped.items()):
        check(len(rr)==2 and {r['layer'] for r in rr}=={'lower','upper'},'one lower/upper '+pid)
        lo=next(r for r in rr if r['layer']=='lower');up=next(r for r in rr if r['layer']=='upper')
        for col in ['taxon_key','landscape_id','campaign_id','condition','method']:
            check(lo[col]==up[col],'pair metadata mismatch '+pid+' '+col)
        key=lo['taxon_key'] or '';f=lo['landscape_id'];cv=coverage.get(key,{})
        tx=taxmap.get(key,{})
        known=all(finite(r['count']) and float(r['count'])>=0 and
                  abs(float(r['count'])-round(float(r['count'])))<1e-9 for r in rr)
        ratios=[r['effort_upper_lower_ratio'] for r in rr]
        ratio_ok=all(finite(x) and float(x)>0 for x in ratios) and math.isclose(
            float(ratios[0]),float(ratios[1]),rel_tol=1e-9,abs_tol=1e-12)
        firstknown=all(finite(r['first_capture_count_known']) and
                       float(r['first_capture_count_known'])>=0 for r in rr)
        row=dict(pair_id=pid,panel_id='|'.join([f,lo['campaign_id'],lo['condition'],lo['method']]),
            landscape_id=f,campaign_id=lo['campaign_id'],condition=lo['condition'],
            method=lo['method'],taxon_key=key,genus=key.split('_')[0] if key else '',
            lower_count=lo['count'],upper_count=up['count'],
            count_total=float(lo['count']+up['count']) if known else None,
            paired_counts_known=int(known),binomial_archive_key=int(binomial(key)),
            effort_ratio=float(ratios[0]) if ratio_ok else None,
            effort_ratio_consistent=int(ratio_ok),
            log_effort_offset=math.log(float(ratios[0])) if ratio_ok else None,
            absolute_effort_present=int(all(finite(r['effort_m2h']) and float(r['effort_m2h'])>0 for r in rr)),
            lower_effort_m2h=lo['effort_m2h'],upper_effort_m2h=up['effort_m2h'],
            first_capture_counts_known=int(firstknown),
            lower_first_capture_count=lo['first_capture_count_known'],
            upper_first_capture_count=up['first_capture_count_known'],
            first_capture_total=float(lo['first_capture_count_known']+up['first_capture_count_known']) if firstknown else None,
            lower_count_status=lo['count_status'],upper_count_status=up['count_status'],
            capture_count_type=lo['capture_count_type'],count_unit=lo['count_unit'],
            source_url=lo['source_url'],source_locator=lo['source_locator'],
            source_issue=SOURCE_ISSUES.get((lo['method'],f),''),
            placement_issue=PLACEMENT_FLAGS.get(f,''),
            archive_zero_unverified=int(any(r['count_status']=='archive_zero_unverified' for r in rr)),
            recapture_status_unknown=int(lo['method']=='capture' and not firstknown),
            exact_accepted_spelling=tx.get('has_exact_accepted_spelling',0),
            historical_name_collision=tx.get('has_multiple_authorless_candidates',0),
            concept_verified=0,original_analysis_gate=lo['analysis_gate'],
            original_primary_admission=lo['primary_admission'],
            prior_analysis_exposure=lo['prior_analysis_exposure'],
            independent_holdout_eligible=0,formal_primary_eligible=0,
            joint_JDF=cv.get('jdf_joint',0),phylo_age_exact=cv.get('phylogeny_age_exact',0),
            phylo_bm_exact=cv.get('phylogeny_cov_exact',0),
            digit_unflagged=cv.get('digits_unflagged',0),diet_complete=cv.get('diet_complete',0),
            functional_complete=cv.get('full_functional_plus_phylo',0),
            gedi_present=int(f in ged),foliage_centroid_m=ged.get(f,{}).get('foliage_centroid_m'),
            gedi_support='12 km cell; 2019-2023; not matched local plot/date' if f in ged else '',
            vouchers=value(key,'jdf','vouchers'),
            response_definition='source_recorded_capture_events' if lo['method']=='capture' else 'source_acoustic_record_units')
        row['effort_quality']=';'.join(sorted({r['effort_quality'] or '' for r in rr}))
        row['effort_note']=lo['effort_note']
        row['effort_ratio_alternatives']=lo['effort_ratio_alternatives']
        row['absolute_effort_implied_ratio']=(float(up['effort_m2h'])/float(lo['effort_m2h'])
                                              if row['absolute_effort_present'] else None)
        row['absolute_effort_ratio_conflict']=int(bool(row['absolute_effort_present'] and ratio_ok and
            not math.isclose(row['absolute_effort_implied_ratio'],row['effort_ratio'],rel_tol=1e-6,abs_tol=1e-10)))
        for field in ['FL','LD3','LD5','AR','PF']:row[field]=value(key,'jdf',field)
        good=all(finite(row[t]) and float(row[t])>0 for t in ['FL','LD3','LD5','AR','PF'])
        check(bool(row['joint_JDF'])==good,'JDF values/coverage disagree '+pid)
        if good:
            row.update(log_FL=math.log(row['FL']),log_LD3_FL=math.log(row['LD3']/row['FL']),
                log_LD5_FL=math.log(row['LD5']/row['FL']),log_AR=math.log(row['AR']),log_PF=math.log(row['PF']))
        for t in DIET:row[t]=value(key,'functional',t)
        row['plant_diet_fraction']=(sum(row[t] for t in ['det_fruit','det_nect','det_seed','det_plantother'])/100
                                    if row['diet_complete'] else None)
        pairs.append(row)
    pmap={r['pair_id']:r for r in pairs}
    # Declared cohort choices precede any model fit. All definitions remain developmental.
    specs=[
        dict(name='capture_base_n5',method='capture',cut=5),
        dict(name='capture_jdf_n5',method='capture',cut=5,jdf=True),
        dict(name='capture_gedi_before_panel_n5',method='capture',cut=5,jdf=True,gedi=True),
        dict(name='capture_gedi_core_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2),
        dict(name='capture_gedi_n1',method='capture',cut=1,jdf=True,gedi=True,min_panel=2),
        dict(name='capture_gedi_n10',method='capture',cut=10,jdf=True,gedi=True,min_panel=2),
        dict(name='capture_gedi_vouchers2_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,vouchers=2),
        dict(name='capture_gedi_exact_spelling_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,exact=True),
        dict(name='capture_gedi_exact_no_collision_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,exact=True,no_collision=True),
        dict(name='capture_gedi_diet_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,diet=True),
        dict(name='capture_gedi_full_functional_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,functional=True),
        dict(name='capture_gedi_include_pinkaiti_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,allow_issue='Pinkaiti'),
        dict(name='capture_gedi_no_gap_placement_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,no_placement=True),
        dict(name='capture_gedi_without_madre2012_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,drop_campaign='Madre_Selva_2012'),
        dict(name='capture_gedi_no_unverified_zero_n5',method='capture',cut=5,jdf=True,gedi=True,min_panel=2,no_unverified_zero=True),
        dict(name='capture_first_capture_known_n5',method='capture',cut=5,first=True,min_panel=2),
        dict(name='acoustic_base_n5',method='acoustic',cut=5),
        dict(name='acoustic_jdf_gedi_n5',method='acoustic',cut=5,jdf=True,gedi=True,min_panel=2),
    ]
    membership=[];cohorts={};cohort_summary={};panel_summary=[]
    for sp in specs:
        reason={}
        for r in pairs:
            why=[]
            if r['method']!=sp['method']:why.append('different_observation_method')
            if not r['binomial_archive_key']:why.append('unresolved_archive_label')
            if not r['paired_counts_known']:why.append('missing_or_noninteger_counts')
            n=r['first_capture_total'] if sp.get('first') else r['count_total']
            if n is None or n<sp['cut']:why.append('below_count_threshold_or_missing')
            if not r['effort_ratio_consistent']:why.append('effort_ratio_missing_or_inconsistent')
            if r['absolute_effort_ratio_conflict']:why.append('absolute_effort_ratio_conflict')
            if r['source_issue'] and r['landscape_id']!=sp.get('allow_issue'):why.append(r['source_issue'])
            if sp.get('jdf') and not(r['joint_JDF'] and r['phylo_age_exact'] and r['digit_unflagged']):why.append('incomplete_JDF_or_node_age_or_flagged_digit')
            if sp.get('gedi') and not r['gedi_present']:why.append('GEDI_not_archived_for_landscape')
            if sp.get('vouchers') and (not finite(r['vouchers']) or r['vouchers']<sp['vouchers']):why.append('below_voucher_threshold')
            if sp.get('exact') and not r['exact_accepted_spelling']:why.append('no_direct_accepted_spelling')
            if sp.get('no_collision') and r['historical_name_collision']:why.append('historical_authorless_name_collision')
            if sp.get('diet') and not r['diet_complete']:why.append('incomplete_functional_diet')
            if sp.get('functional') and not r['functional_complete']:why.append('incomplete_functional_mass_AR_PF_diet_BM')
            if sp.get('no_placement') and r['placement_issue']:why.append(r['placement_issue'])
            if sp.get('drop_campaign')==r['campaign_id']:why.append('prespecified_campaign_deletion')
            if sp.get('no_unverified_zero') and r['archive_zero_unverified']:why.append('archived_zero_not_source_reaudited')
            if sp.get('first') and not r['first_capture_counts_known']:why.append('first_capture_count_unknown')
            reason[r['pair_id']]=why
        preliminary=[r for r in pairs if not reason[r['pair_id']]]
        pc=collections.Counter(r['panel_id'] for r in preliminary)
        for r in preliminary:
            if pc[r['panel_id']]<sp.get('min_panel',0):reason[r['pair_id']].append('fewer_than_2_keys_in_same_panel')
        kept=[r for r in pairs if not reason[r['pair_id']]];cohorts[sp['name']]=kept
        stat=describe(kept);stat['definition']=sp
        stat['exclusions_by_reason']=dict(collections.Counter(x for rr in reason.values() for x in rr))
        stat['record_unit']='documented_first_captures' if sp.get('first') else 'source_record_units'
        stat['selection_warning']='zero-status sensitivity also changes observed-response distribution' if sp.get('no_unverified_zero') else None
        cohort_summary[sp['name']]=stat
        for r in pairs:
            membership.append(dict(cohort=sp['name'],pair_id=r['pair_id'],included=int(not reason[r['pair_id']]),
                exclusion_reasons=';'.join(reason[r['pair_id']]),
                sensitivity_flags=';'.join(x for x in [r['placement_issue'],
                    'recapture_status_unknown' if r['recapture_status_unknown'] else '',
                    'unverified_archive_zero' if r['archive_zero_unverified'] else '',
                    'historical_concept_unverified'] if x),formal_primary_eligible=0))
        bypanel=collections.defaultdict(list)
        for r in kept:bypanel[r['panel_id']].append(r)
        for pid,rows in sorted(bypanel.items()):
            panel_summary.append(dict(cohort=sp['name'],panel_id=pid,landscape_id=rows[0]['landscape_id'],
                campaign_id=rows[0]['campaign_id'],condition=rows[0]['condition'],
                keys=len({r['taxon_key'] for r in rows}),genera=len({r['genus'] for r in rows}),
                pairs=len(rows),total_source_records=sum((r['first_capture_total'] if sp.get('first') else r['count_total']) for r in rows)))
    core=cohorts['capture_gedi_core_n5']
    check(describe(core)['pairs']==99 and describe(core)['keys']==29 and describe(core)['landscapes']==9,'independent cohort readback')
    check(describe(cohorts['capture_gedi_diet_n5'])['pairs']==91,'diet cohort readback')
    # Phylogeny: original node-age roster, never fill two missing BM covariance tips.
    z=np.load(inp/'node_ages_archived.npz',allow_pickle=False)
    names=[str(x) for x in z['names']];ages=np.array(z['ages_ma'],dtype=float)
    heights=ages.max(axis=(1,2));Kdraw=1-ages/heights[:,None,None];K=Kdraw.mean(axis=0)
    check(np.isfinite(K).all() and np.max(abs(K-K.T))<1e-10 and np.linalg.eigvalsh(K).min()>-1e-9,'age-derived covariance valid')
    kr=json.loads((HERE/'kernel_reference.json').read_text());ri=[names.index(k) for k in kr['keys']]
    ref=np.zeros((len(ri),len(ri)))
    for i,rr in enumerate(kr['K_triangle']):
        for j,v in enumerate(rr):ref[i,j]=ref[j,i]=v
    error=float(np.max(abs(K[np.ix_(ri,ri)]-ref)))
    check(error<1e-12,'archived JDF kernel reconstruction')
    key_order=sorted({r['taxon_key'] for r in core});ki=[names.index(x) for x in key_order]
    matrix=K[np.ix_(ki,ki)]
    np.savez_compressed(out/'phylogeny_JDF29_verified.npz',names=np.array(key_order),cov=matrix,
                        draw_indices=z['draw_indices'],cov_draws=Kdraw[:,ki][:,:,ki])
    # All full-cohort standardizations below are descriptive design checks only.
    # Fold payloads retain raw values and independently calculated train-only scales.
    features={r['taxon_key']:[r[t] for t in TRAITS] for r in core}
    env={r['landscape_id']:r['foliage_centroid_m'] for r in core}
    raw=np.array([features[k] for k in key_order]);mu=raw.mean(0);sd=raw.std(0)
    check(np.all(sd>1e-10),'nonconstant trait design')
    corr=np.corrcoef(raw.T)
    writecsv(out/'unique_taxon_trait_correlations.csv',[
        dict(trait_a=ta,trait_b=tb,correlation=float(corr[i,j]),unique_taxa=len(key_order))
        for i,ta in enumerate(TRAITS) for j,tb in enumerate(TRAITS)])
    fm=float(np.mean(list(env.values())));fs=float(np.std(list(env.values())))
    check(fs>1e-10,'nonconstant forest descriptor')
    t=np.array([(np.array(features[r['taxon_key']])-mu)/sd for r in core])
    f=np.array([(env[r['landscape_id']]-fm)/fs for r in core])
    X=np.column_stack([np.ones(len(core)),t,f,t[:,2]*f])
    xnames=['intercept',*TRAITS,'GEDI_foliage_centroid','log_LD5_FL_x_centroid']
    check(np.linalg.matrix_rank(X)==X.shape[1],'full fixed design rank')
    design_models=[dict(model='M0',fixed_columns='intercept',random_terms='landscape',offset='log_effort_offset'),
        dict(model='M1',fixed_columns='intercept',random_terms='landscape;species_phylo;species_iid',offset='log_effort_offset'),
        dict(model='M2',fixed_columns=';'.join(xnames[:6]),random_terms='landscape;species_phylo;species_iid',offset='log_effort_offset'),
        dict(model='M3',fixed_columns=';'.join(xnames[:7]),random_terms='landscape;species_phylo;species_iid',offset='log_effort_offset'),
        dict(model='M4',fixed_columns=';'.join(xnames),random_terms='landscape;species_phylo;species_iid',offset='log_effort_offset')]
    for r in design_models:r.update(cohort='capture_gedi_core_n5',pair_count=len(core),fitted=0)
    np.savez_compressed(out/'capture_gedi_core_design.npz',pair_ids=np.array([r['pair_id'] for r in core]),
        taxon_keys=np.array([r['taxon_key'] for r in core]),landscapes=np.array([r['landscape_id'] for r in core]),
        panels=np.array([r['panel_id'] for r in core]),upper_count=np.array([r['upper_count'] for r in core]),
        lower_count=np.array([r['lower_count'] for r in core]),log_effort_offset=np.array([r['log_effort_offset'] for r in core]),
        traits_raw=np.array([[r[t] for t in TRAITS] for r in core]),forest_raw=np.array([r['foliage_centroid_m'] for r in core]),
        trait_names=np.array(TRAITS),descriptive_full_design=X,descriptive_column_names=np.array(xnames))
    # Fixed retrospective support floor from JDF29: >=5 forests, >=8 keys, >=5 genera.
    # Different modes answer different targets; never report failed folds as scores.
    folds=[];fold_payload=[]
    for cohort_name in ['capture_gedi_core_n5','capture_gedi_n10','capture_gedi_vouchers2_n5','capture_gedi_diet_n5']:
        rows=cohorts[cohort_name]
        for held in sorted({r['landscape_id'] for r in rows}):
            target=[r for r in rows if r['landscape_id']==held]
            outside=[r for r in rows if r['landscape_id']!=held]
            for panel in sorted({r['panel_id'] for r in target}):
                test=[r for r in target if r['panel_id']==panel]
                tk={r['taxon_key'] for r in test};tg={r['genus'] for r in test}
                for mode in ['leave_landscape','leave_landscape_and_panel_species','leave_landscape_and_panel_genera']:
                    train=[r for r in outside if (mode!='leave_landscape_and_panel_species' or r['taxon_key'] not in tk)
                           and (mode!='leave_landscape_and_panel_genera' or r['genus'] not in tg)]
                    # Apply the same within-panel support rule after every purge.
                    pc=collections.Counter(r['panel_id'] for r in train)
                    train=[r for r in train if pc[r['panel_id']]>=2]
                    st=describe(train);test_stat=describe(test)
                    why=[]
                    for field,minval in [('landscapes',5),('keys',8),('genera',5)]:
                        if st[field]<minval:why.append('train_'+field+'_below_'+str(minval))
                    if test_stat['keys']<2:why.append('test_panel_keys_below_2')
                    ut={r['taxon_key']:r for r in train};uf={r['landscape_id']:r for r in train}
                    tr=np.array([[r[t] for t in TRAITS] for r in ut.values()])
                    en=np.array([r['foliage_centroid_m'] for r in uf.values()])
                    scale=None
                    if len(tr) and len(en):
                        tm=tr.mean(0);ts=tr.std(0);em=float(en.mean());es=float(en.std())
                        if np.any(ts<=1e-10) or es<=1e-10:why.append('training_predictor_constant')
                        else:
                            scale=dict(trait_mean=tm.tolist(),trait_sd=ts.tolist(),forest_mean=em,forest_sd=es,
                                trait_scaling_keys=sorted(ut),forest_scaling_landscapes=sorted(uf))
                            if cohort_name=='capture_gedi_diet_n5':
                                plant=np.array([r['plant_diet_fraction'] for r in ut.values()])
                                scale.update(plant_fraction_mean=float(plant.mean()),plant_fraction_sd=float(plant.std()))
                                if plant.std()<=1e-10:why.append('training_diet_contrast_constant')
                    else:why.append('empty_training_scale')
                    fid='|'.join([cohort_name,mode,panel])
                    check(not({r['landscape_id'] for r in train}&{held}),'landscape leakage')
                    if mode.endswith('_species'):check(not({r['taxon_key'] for r in train}&tk),'species leakage')
                    if mode.endswith('_genera'):check(not({r['genus'] for r in train}&tg),'genus leakage')
                    test_known=sum(r['taxon_key'] in ut for r in test)
                    folds.append(dict(fold_id=fid,cohort=cohort_name,mode=mode,held_landscape=held,test_panel=panel,
                        train_pairs=len(train),train_keys=st['keys'],train_genera=st['genera'],train_landscapes=st['landscapes'],
                        test_pairs=len(test),test_keys=test_stat['keys'],test_keys_seen_in_training=test_known,
                        support_eligible=int(not why),failure_reasons=';'.join(why),fitted=0))
                    fold_payload.append(dict(fold_id=fid,train_pair_ids=[r['pair_id'] for r in train],
                        test_pair_ids=[r['pair_id'] for r in test],scaling=scale,support_eligible=not why,
                        no_test_outcomes_used_for_scaling=True))
    fold_summary={}
    for cohort_name in sorted({r['cohort'] for r in folds}):
        fold_summary[cohort_name]={}
        for mode in sorted({r['mode'] for r in folds}):
            ff=[r for r in folds if r['cohort']==cohort_name and r['mode']==mode]
            ok=[r for r in ff if r['support_eligible']]
            fold_summary[cohort_name][mode]=dict(candidate_panel_folds=len(ff),supported_panel_folds=len(ok),
                supported_landscapes=len({r['held_landscape'] for r in ok}),
                unsupported_landscapes=sorted({r['held_landscape'] for r in ff if not r['support_eligible']}),
                status='design_support_only_not_scored')
    summary=dict(status='DEVELOPMENT_COHORT_AND_DESIGN_ONLY_NO_FIT',date_jst='2026-12-14',
        model_fitted=False,new_independent_holdout=0,
        input=manifest,original_binary_cells=len(binary),original_binary_pairs=len(pairs),original_native_cells=len(native),
        taxonomy=dict(exact_accepted_spelling=171,exact_with_multiple_authorless_candidates=sum(r['has_exact_accepted_spelling'] and r['has_multiple_authorless_candidates'] for r in taxout),
                      v08_exclusive_states=dict(collections.Counter(r['v08_name_state'] for r in taxout)),automatic_rekeys=0),
        cohort_summary=cohort_summary,fold_support=fold_summary,
        effort_consistency=dict(pairs_with_absolute_effort=sum(r['absolute_effort_present'] for r in pairs),
            conflicting_absolute_ratios=sum(r['absolute_effort_ratio_conflict'] for r in pairs)),
        kernel=dict(tips=len(key_order),draws=20,min_eigenvalue=float(np.linalg.eigvalsh(matrix).min()),
                    max_difference_from_pinned_JDF_kernel=error,formula='mean_draw(1 - MRCA_age / max_age_of_126_tip_draw)',
                    exact_BM_members_in_core=sum(coverage[k]['phylogeny_cov_exact'] for k in key_order)),
        full_fixed_design=dict(rows=len(core),columns=len(xnames),rank=int(np.linalg.matrix_rank(X)),
            condition_number=float(np.linalg.cond(X)),column_names=xnames,standardization='descriptive_only_unique_full_species_and_landscapes'),
        constraints=['No new ecological fit or performance score.','All cohorts development only; original admission gates unchanged.',
            'Capture events and acoustic record units remain separate.','Nine landscape-level GEDI contexts are coarse, not time-matched local structure.',
            'All campaigns of a held landscape stay out of training.','No independent new holdout, taxon rekey, missing-trait imputation, or causal-height interpretation.'])
    writecsv(out/'taxonomy_status_v09.csv',taxout);writecsv(out/'pair_decisions_v09.csv',pairs)
    writecsv(out/'cohort_membership.csv',membership);writecsv(out/'panel_support.csv',panel_summary)
    writecsv(out/'fold_support.csv',folds);writecsv(out/'model_designs.csv',design_models)
    writecsv(out/'capture_gedi_core_n5.csv',core);writecsv(out/'capture_gedi_diet_n5.csv',cohorts['capture_gedi_diet_n5'])
    dump(out/'fold_membership_and_train_scaling.json',fold_payload);dump(out/'cohort_definitions.json',specs)
    dump(out/'summary.json',summary)
    derived=out/'BatVerticalDB_v0.9_design.sqlite';shutil.copyfile(db,derived)
    with sqlite3.connect(derived) as c:
        for name,rows,key in [('v09_taxonomy_status',taxout,['taxon_key']),('v09_pair_decisions',pairs,['pair_id']),
                ('v09_cohort_membership',membership,['cohort','pair_id']),('v09_panel_support',panel_summary,['cohort','panel_id']),
                ('v09_fold_support',folds,['fold_id']),('v09_model_designs',design_models,['model'])]:table(c,name,rows,key)
        c.commit();check(c.execute('PRAGMA integrity_check').fetchone()[0]=='ok','derived integrity')
        # Exact all-row preservation of every original table, not just row totals.
        for t,old in prior_rows.items():check([tuple(r) for r in c.execute('SELECT * FROM '+t)]==old,'source table changed '+t)
    summary['preservation']={'original_tables_exactly_equal':len(prior_tables),'input_sqlite_unchanged':sha(db)==manifest['members'][db.name],
                             'derived_sqlite_integrity':'ok'}
    summary['cohort_roster_sha256']={name:hashlib.sha256(('\n'.join(r['pair_id'] for r in rows)+'\n').encode()).hexdigest()
                                      for name,rows in cohorts.items()}
    dump(out/'summary.json',summary)
    for name in ['input_manifest.json','kernel_reference.json','MODEL_SPEC.md']:
        check((HERE/name).is_file(),'missing design source '+name);shutil.copyfile(HERE/name,out/name)
    (out/'README.txt').write_text('BatVerticalDB v0.9 developmental design, 2026-12-14 JST.\n'
        'Core: 99 paired capture comparisons, 29 archive keys, nine landscapes.\n'
        'Original v0.8 tables preserved exactly. Added cohort, exclusion, taxonomy and fold tables.\n'
        'No model was fit and no new independent validation was performed.\n'
        'Use MODEL_SPEC.md and fold-specific train scaling; full-design scaling is descriptive only.\n'
        'Data rights and source-specific count definitions remain unchanged. Internal research use.\n')
    checksums={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()}
    dump(out/'checksums.json',checksums)
    concise={k:summary[k] for k in ['status','taxonomy','kernel','full_fixed_design','preservation']}
    concise['core']=cohort_summary['capture_gedi_core_n5'];concise['folds']=fold_summary['capture_gedi_core_n5']
    print('V09_DESIGN_SUMMARY '+json.dumps(concise,allow_nan=False))

if __name__=='__main__': main()
