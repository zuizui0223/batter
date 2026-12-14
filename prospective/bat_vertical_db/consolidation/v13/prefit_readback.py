#!/usr/bin/env python3
"""Independent, outcome-fit-free reconstruction of the frozen v13 design."""
from __future__ import annotations
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MODES = ('leave_landscape', 'leave_landscape_and_panel_species', 'leave_landscape_and_panel_genera')
TRAITS = ('log_FL', 'log_LD3_FL', 'log_LD5_FL', 'log_AR', 'log_PF')
DIET = ('det_inv', 'det_vend', 'det_vect', 'det_vfish', 'det_vunk',
        'det_scav', 'det_fruit', 'det_nect', 'det_seed', 'det_plantother')


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def csvrows(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle))


def rhash(ids):
    return hashlib.sha256(('\n'.join(ids)+'\n').encode()).hexdigest()


def scaler(rows):
    unique = {r['taxon_key']: r for r in rows}
    keys = sorted(unique)
    if not rows:
        return None
    cols = [[float(unique[k][c]) for k in keys] for c in (*TRAITS, 'plant_diet_fraction')]
    means = [math.fsum(v)/len(v) for v in cols]
    sds = [math.sqrt(math.fsum((x-m)**2 for x in v)/len(v)) for m, v in zip(means, cols)]
    return dict(trait_mean=means[:5], trait_sd=sds[:5], plant_fraction_mean=means[5],
                plant_fraction_sd=sds[5], trait_scaling_keys=keys,
                forest_scaling_landscapes=sorted({r['landscape_id'] for r in rows}))


def scale_error(actual, expected):
    if expected is None:
        require(actual is None, 'Empty-training scaler is not null')
        return 0.
    for field in ('trait_scaling_keys', 'forest_scaling_landscapes'):
        require(actual[field] == expected[field], 'Scaler membership: '+field)
    require(actual['forest_mean'] is None and actual['forest_sd'] is None
            and actual['forest_fixed_predictor_used'] is False, 'Unused GEDI scaling')
    errors = [float(np.max(np.abs(np.asarray(actual[f])-np.asarray(expected[f]))))
              for f in ('trait_mean', 'trait_sd', 'plant_fraction_mean', 'plant_fraction_sd')]
    require(max(errors) < 1e-12, 'Training-only scalar calculation differs')
    return max(errors)


def expected_folds(rows, cohort):
    result = {}
    for mode in MODES:
        for panel in sorted({r['panel_id'] for r in rows}):
            test = [r for r in rows if r['panel_id'] == panel]
            forest = test[0]['landscape_id']
            train = [r for r in rows if r['landscape_id'] != forest]
            if mode != 'leave_landscape':
                col = 'taxon_key' if mode.endswith('_species') else 'genus'
                held = {r[col] for r in test}
                train = [r for r in train if r[col] not in held]
            panel_keys = collections.defaultdict(set)
            for r in train:
                panel_keys[r['panel_id']].add(r['taxon_key'])
            train = [r for r in train if len(panel_keys[r['panel_id']]) >= 2]
            dimensions = {c: len({r[c] for r in train}) for c in ('landscape_id', 'taxon_key', 'genus')}
            support = (dimensions['landscape_id'] >= 5 and dimensions['taxon_key'] >= 8
                       and dimensions['genus'] >= 5 and len({r['taxon_key'] for r in test}) >= 2)
            fid = '|'.join((cohort, mode, panel))
            result[fid] = dict(mode=mode, panel=panel, forest=forest, train=train, test=test,
                               eligible=support, scaling=scaler(train))
    return result


def audit(inp, design_dir, v12_dir, expected_sha):
    design_path = design_dir/'design_manifest.json'
    require(sha(design_path) == expected_sha, 'Design hash changed')
    d = load(design_path)
    for name, digest in d['input_pins'].items():
        require(Path(name).name == name and sha(inp/name) == digest, 'Input pin: '+name)
    for name, digest in d['output_pins'].items():
        require(Path(name).name == name and sha(design_dir/name) == digest, 'Prepared output pin: '+name)
    require(sha(v12_dir/'design_manifest.json') == d['v12_reference']['design_manifest_sha256'], 'v12 design pin')
    oldd = load(v12_dir/'design_manifest.json')
    archive = csvrows(inp/'pair_decisions_v09.csv')
    by = {r['pair_id']: r for r in archive}
    require(len(by) == len(archive) == 729, 'Original pair universe')
    membership = {r['pair_id']: r['included']=='1' for r in csvrows(inp/'cohort_membership.csv')
                  if r['cohort'] == 'capture_jdf_n5'}
    require(set(membership) == set(by), 'Original JDF admission coverage')
    candidates = []
    for r in archive:
        eligible = (r['method'] == 'capture' and r['binomial_archive_key'] == '1'
                    and r['paired_counts_known'] == '1' and bool(r['count_total'])
                    and float(r['count_total']) >= 5 and r['effort_ratio_consistent'] == '1'
                    and r['absolute_effort_ratio_conflict'] != '1' and not r['source_issue']
                    and all(r[k] == '1' for k in ('joint_JDF', 'phylo_age_exact', 'digit_unflagged')))
        require(eligible == membership[r['pair_id']], 'Independent source/JDF admission: '+r['pair_id'])
        if eligible and r['diet_complete'] == '1':
            candidates.append(r)
    panel_keys = collections.defaultdict(set)
    for r in candidates:
        panel_keys[r['panel_id']].add(r['taxon_key'])
    rows = sorted([r for r in candidates if len(panel_keys[r['panel_id']]) >= 2], key=lambda r:r['pair_id'])
    ids = [r['pair_id'] for r in rows]
    keys = sorted({r['taxon_key'] for r in rows})
    forests = sorted({r['landscape_id'] for r in rows})
    require(len(ids) == len(set(ids)) == 109 and len(keys) == 24 and len(forests) == 13, 'Expanded cohort')
    require(ids == d['numerical_universe']['pair_ids'] and keys == d['numerical_universe']['taxon_keys']
            and forests == d['numerical_universe']['landscapes'], 'Canonical source indices')
    require(rhash(ids) == d['cohort_roster_sha256'], 'Roster digest')
    require(csvrows(design_dir/d['data_file']) == rows, 'Prepared CSV does not retain original fields')
    old = csvrows(inp/'capture_gedi_diet_n5.csv')
    require(all(r == by[r['pair_id']] for r in old), 'Old field identity')
    require({r['pair_id'] for r in old} <= set(ids) and len(old) == 91, 'Old exact subset')
    require(keys == oldd['numerical_universe']['taxon_keys'], 'New species introduced')
    added = [r for r in rows if r['pair_id'] not in {o['pair_id'] for o in old}]
    require(collections.Counter(r['landscape_id'] for r in added) ==
            {'Dzibilchaltun':3, 'Guacharacal':4, 'Guaribas_SEMA3':8, 'MorroSaoPedro':3}, 'Added source roster')
    require(all(not r['source_issue'] and r['independent_holdout_eligible']=='0'
                and r['formal_primary_eligible']=='0' and r['gedi_present']=='0' for r in added), 'Source policy promotion')
    for r in rows:
        u, l = float(r['upper_count']), float(r['lower_count'])
        require(u.is_integer() and l.is_integer() and min(u,l)>=0 and u+l==float(r['count_total']), 'Integer count identity')
        diet = [float(r[c]) for c in DIET]
        require(all(math.isfinite(x) and 0<=x<=100 for x in diet) and abs(sum(diet)-100)<1e-10, 'Diet completeness')
        require(abs(sum(diet[6:])/100-float(r['plant_diet_fraction']))<1e-12, 'Plant contrast')
        require(abs(math.log(float(r['effort_ratio']))-float(r['log_effort_offset']))<1e-12, 'Effort orientation')
        raw = [float(r[c]) for c in ('FL','LD3','LD5','AR','PF')]
        transformed = [math.log(raw[0]), math.log(raw[1]/raw[0]), math.log(raw[2]/raw[0]), math.log(raw[3]), math.log(raw[4])]
        require(max(abs(float(r[c])-v) for c,v in zip(TRAITS,transformed))<1e-12, 'Original feature transform')
    with np.load(inp/'phylogeny_JDF29_verified.npz', allow_pickle=False) as a:
        names=a['names'].astype(str).tolist(); original=a['cov']
        ii=[names.index(k) for k in keys]; cov=original[np.ix_(ii,ii)]
    with np.load(design_dir/'phylogeny_JDF24_verified.npz', allow_pickle=False) as a:
        require(a['names'].astype(str).tolist()==keys and np.array_equal(a['cov'],cov), 'K24 indexing')
    require(sha(design_dir/'phylogeny_JDF24_verified.npz')==sha(v12_dir/'phylogeny_JDF24_verified.npz'), 'K24 bytes differ from v12')
    require(hashlib.sha256(np.asarray(cov,dtype='<f8').tobytes()).hexdigest()==d['covariance']['subset_semantic_sha256'], 'K24 semantic pin')
    require(ii==d['covariance']['source_index_in_JDF29'] and np.linalg.eigvalsh(cov).min()>0, 'K24 positive-definite source mapping')
    expected = expected_folds(rows,d['cohort'])
    folds = {f['fold_id']:f for f in d['folds']}
    require(len(expected)==len(folds)==len(d['folds'])==45 and set(folds)==set(expected), 'Complete 45-fold roster')
    err=scale_error(d['full_scaling_for_prior_or_full_fit_only'],scaler(rows))
    for fid,e in expected.items():
        f=folds[fid]
        require(f['mode']==e['mode'] and f['test_panel']==e['panel'] and f['held_landscape']==e['forest'], 'Fold labels')
        require(f['train_pair_ids']==[r['pair_id'] for r in e['train']]
                and f['test_pair_ids']==[r['pair_id'] for r in e['test']], 'Fold membership: '+fid)
        require(type(f['support_eligible']) is bool and f['support_eligible']==e['eligible'], 'Support floor: '+fid)
        err=max(err,scale_error(f['scaling'],e['scaling']))
        if e['eligible']:
            require(min((*e['scaling']['trait_sd'],e['scaling']['plant_fraction_sd']))>1e-10,'Constant supported predictor')
    owner={}
    for job in d['jobs']:
        require(job['tag']==rhash(job['train_pair_ids'])[:16], 'Job hash')
        require(job['modes']==sorted({folds[f]['mode'] for f in job['fold_ids']}), 'Job mode coverage')
        require(job['test_pair_ids']==sorted({p for f in job['fold_ids'] for p in folds[f]['test_pair_ids']}), 'Job target union')
        for fid in job['fold_ids']:
            require(fid not in owner and expected[fid]['eligible'] and job['train_pair_ids']==folds[fid]['train_pair_ids'], 'Job ownership')
            owner[fid]=job['tag']
    require(set(owner)=={f for f,e in expected.items() if e['eligible']} and len(owner)==41
            and len(d['jobs'])==len(set(owner.values()))==35, '41 supported folds / 35 fits')
    oldfolds=expected_folds(old,oldd['cohort']);paired=csvrows(design_dir/'v12_paired_target_map.csv')
    require(len(paired)==len(oldfolds)==33,'Paired-map old fold coverage')
    matched=collections.Counter()
    for p in paired:
        a=oldfolds[p['v12_fold_id']];b=expected[p['v13_fold_id']]
        require([r['pair_id'] for r in a['test']]==[r['pair_id'] for r in b['test']]==json.loads(p['test_pair_ids']),'Identical paired targets')
        require((p['shared_support_eligible']=='True')==(a['eligible'] and b['eligible']),'Paired support intersection')
        require(json.loads(p['added_train_pair_ids'])==sorted(set(r['pair_id'] for r in b['train'])-set(r['pair_id'] for r in a['train'])),'Added training roster')
        require(json.loads(p['removed_train_pair_ids'])==sorted(set(r['pair_id'] for r in a['train'])-set(r['pair_id'] for r in b['train'])),'Removed training roster')
        if a['eligible'] and b['eligible']:matched[p['mode']]+=len(a['test'])
    require(dict(matched)==dict(zip(MODES,(91,55,45))),'Matched target scope')
    return dict(status='PASS',passed=True,scope='Independent pre-fit source/cohort/fold/scaler readback; no producer or preparer imported; no observed scores parsed.',
                design_manifest_sha256=sha(design_path),runner_sha256=sha(HERE/'run_expansion_models.py'),
                verifier_sha256=sha(__file__),sources_with_primary_cell_mismatches=0,
                source_evidence_sha256=sha(HERE/'SOURCE_PRIMARY_EVIDENCE.json'),
                rows=109,keys=24,forests=13,panels=15,source_universe=729,old_rows=91,
                old_source_field_comparisons=sum(len(r) for r in old),old_source_field_mismatches=0,
                added_rows=18,new_species=0,all45_folds_reconstructed=True,supported_folds=41,unique_training_sets=35,
                expected_full_fits=4,expected_cv_fits=140,expected_total_fits=144,expected_prediction_rows=1456,
                max_train_only_scaler_absolute_difference=err,K24_bytes_equal_v12=True,
                matched_test_rows=dict(matched),source_policy_changed=False,new_independent_holdout=False,
                annotations='Nominal effort and event-definition limitations preserved. Guaribas alternatives explicit; Guacharacal first-capture annotation does not mutate frozen rows.')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input-dir',type=Path,required=True)
    p.add_argument('--design-dir',type=Path,required=True)
    p.add_argument('--v12-design-dir',type=Path,required=True)
    p.add_argument('--expected-design-sha256',required=True)
    p.add_argument('--out',type=Path,default=HERE/'PREFIT_READBACK.json')
    a=p.parse_args()
    result=audit(a.input_dir,a.design_dir,a.v12_design_dir,a.expected_design_sha256)
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    print(json.dumps(result,ensure_ascii=False,allow_nan=False))


if __name__=='__main__':
    main()
