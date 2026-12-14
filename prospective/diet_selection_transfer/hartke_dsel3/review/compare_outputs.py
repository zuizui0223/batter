#!/usr/bin/env python3
"""Compare main DSEL3 outputs with independent source reconstruction.

No import of the main analysis implementation. The common-site resource
recomputation additionally reads original source detections directly.
"""
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path('/workspace/scratch/01c8ab6ba3f4')
REVIEW = ROOT / 'dsel3_review'
MAIN = ROOT / 'dsel3_results'
SOURCE = ROOT / 'paired_guano/admission'


def table(path):
    opener = gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()
    with opener as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def csvtable(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def maxerr(pairs):
    values = [abs(float(a)-float(b)) for a, b in pairs]
    assert values
    err = max(values)
    assert err < 1e-12, err
    return {'count': len(values), 'maximum_absolute_error': err}


def main():
    receipt = json.loads((REVIEW / 'independent_receipt.json').read_text())
    main_predictions = table(MAIN / 'predictions.tsv')
    fl5 = {r['category']: r for r in main_predictions
           if r['setting'] == 'primary' and r['fold'] == 'FL_r5'}
    assert len(fl5) == 335
    independent_preds = table(REVIEW / 'independent_fold_predictions.tsv')
    prediction_check = maxerr((r['predicted'], fl5[r['category']]['p_'+r['model']])
                              for r in independent_preds)
    response_check = maxerr((r['observed'], fl5[r['category']]['d_observed'])
                            for r in independent_preds)
    main_scores = {r['model']: r for r in table(MAIN / 'scores.tsv')
                   if r['setting'] == 'primary' and r['fold'] == 'FL_r5'}
    independent_scores = table(REVIEW / 'independent_fold_scores.tsv')
    score_checks = {metric: maxerr((r[metric], main_scores[r['model']][metric])
                                  for r in independent_scores)
                    for metric in ['H2', 'TV']}

    profiles = table(REVIEW / 'independent_context_profiles.tsv')
    other_profiles = {(r['colony'], r['round'], r['category']): r
                       for r in table(MAIN / 'context_profiles.tsv')
                       if r['setting'] == 'primary'}
    assert len(profiles) == len(other_profiles) == 17*335
    context_checks = {
        'diet': maxerr((r['diet'], other_profiles[(r['colony'], r['round'], r['category'])]['d'])
                       for r in profiles),
        'resource': maxerr((r['resource'], other_profiles[(r['colony'], r['round'], r['category'])]['a'])
                           for r in profiles),
    }

    main_contexts = {(r['colony'], int(r['round'])): r for r in table(MAIN / 'context_support.tsv')
                     if r['setting'] == 'primary'}
    source_support = {(r['colony'], r['round']): r for r in receipt['primary_context_support']}
    assert set(main_contexts) == set(source_support)
    for key, source in source_support.items():
        actual = main_contexts[key]
        assert (actual['eligible'] == 'True') == source['eligible']
        assert int(actual['n_EP_positive']) == source['positive_EP_count']
        assert set(filter(None, actual['complete_sites'].split(';'))) == set(source['complete_sites'])
        assert set(filter(None, actual['guano_sample_ids'].split(';'))) == set(source['positive_EP_ids'])
        expected_ids = {sid for bins in source['complete_site_bottles'].values()
                        for ids in bins.values() for sid in ids}
        assert set(filter(None, actual['resource_sample_ids'].split(';'))) == expected_ids

    expected_folds = {(r['colony'], r['test_round']): r for r in receipt['fold_memberships']}
    folds = table(MAIN / 'folds.tsv')
    primary_folds = [r for r in folds if r['setting'] == 'primary']
    assert len(primary_folds) == len(expected_folds) == 8
    for actual in primary_folds:
        expected = expected_folds[(actual['colony'], int(actual['test_round']))]
        assert [int(x) for x in actual['training_rounds'].split(';')] == expected['training_rounds']
        assert json.loads(actual['other_colony_rounds_json']) == expected['P_other_colonies_training_rounds']

    # Inspect all reported memberships for future/current diet leakage. This
    # validates the implementation's actual support, without fitting new models.
    membership = table(MAIN / 'fold_membership.tsv')
    roles = sorted(set(r['role'] for r in membership))
    training_members = [r for r in membership if 'training' in r['role']]
    assert training_members
    for row in training_members:
        assert int(row['source_round']) < int(row['test_round'])
        if row['setting'] == 'fixed_early_late':
            assert int(row['source_round']) in {2, 3, 4}
    for row in folds:
        assert all(int(r) < int(row['test_round']) for r in row['training_rounds'].split(';'))
        other = json.loads(row['other_colony_rounds_json'])
        assert all(all(r < int(row['test_round']) for r in rs) for rs in other.values())

    common_folds = [r for r in folds if r['setting'] == 'common_physical_sites']
    expected_common = {key: val for key, val in expected_folds.items()
                       if val['common_site_fold_evaluable']}
    assert len(common_folds) == len(expected_common) == 7
    for actual in common_folds:
        expected = expected_common[(actual['colony'], int(actual['test_round']))]
        assert actual['common_sites'].split(';') == expected['common_physical_sites']
        assert actual['test_sites'].split(';') == expected['common_physical_sites']
        assert [int(x) for x in actual['training_rounds'].split(';')] == expected['training_rounds']
    skipped = [r for r in table(MAIN / 'skipped_folds.tsv')
               if r['setting'] == 'common_physical_sites' and r['fold'] == 'FL_r7']
    assert len(skipped) == 1

    # Reconstruct original category detection counts for trap bottles, so
    # testing the changed resource averages does not merely inspect site labels.
    taxonomy = table(SOURCE / 'taxonomy_crosswalk.tsv')
    taxon_family = {r['Species_Name']: '|'.join([r['Class'], r['Order'], r['Family'] or 'UNASSIGNED'])
                    for r in taxonomy}
    categories = sorted(set(taxon_family.values()))
    category_idx = {name: idx for idx, name in enumerate(categories)}
    counts = {}
    with (SOURCE / 'extracted/guano_MT_comm_matrix.csv').open() as handle:
        reader = csv.reader(handle)
        header = next(reader)
        bins = np.asarray([category_idx[taxon_family[t]] for t in header[1:]])
        for row in reader:
            if row[0].startswith('MT'):
                counts[row[0]] = np.bincount(bins, weights=np.asarray(row[1:], dtype=float), minlength=335)

    expected_common_profiles = {}
    for (colony, target), fold in expected_common.items():
        for rnd in fold['training_rounds'] + [target]:
            by_site = []
            for site in fold['common_physical_sites']:
                site_bottles = source_support[(colony, rnd)]['complete_site_bottles'][site]
                by_bin = [np.mean([counts[sid] for sid in ids], axis=0)
                          for ids in site_bottles.values()]
                by_site.append(np.mean(by_bin, axis=0))
            raw_mean = np.mean(by_site, axis=0)
            expected_common_profiles[(colony, target, rnd)] = raw_mean/raw_mean.sum()
    train_rows = [r for r in table(MAIN / 'fold_training_profiles.tsv.gz')
                  if r['setting'] == 'common_physical_sites']
    common_training_check = maxerr((
        r['a_train'],
        expected_common_profiles[(r['colony'], int(r['test_round']), int(r['train_round']))][category_idx[r['category']]]
    ) for r in train_rows)
    common_target_check = maxerr((
        r['a_current_unsmoothed'],
        expected_common_profiles[(r['colony'], int(r['test_round']), int(r['test_round']))][category_idx[r['category']]]
    ) for r in main_predictions if r['setting'] == 'common_physical_sites')

    result = {
        'status': 'PASS', 'method': 'Independent direct-source reconstruction; main code not imported',
        'main_code_sha256': hashlib.sha256((ROOT / 'repo_stage/prospective/diet_selection_transfer/hartke_dsel3/analyze_hartke.py').read_bytes()).hexdigest(),
        'prediction_values_FL5': prediction_check, 'observed_values_FL5': response_check,
        'score_values_FL5': score_checks, 'all_primary_context_profiles': context_checks,
        'primary_context_memberships_checked': len(main_contexts),
        'primary_folds_checked': len(primary_folds),
        'all_setting_folds_time_checked': len(folds),
        'all_setting_training_memberships_time_checked': len(training_members),
        'membership_roles': roles,
        'common_site_fold_sets_checked': len(common_folds),
        'common_site_training_resource_values': common_training_check,
        'common_site_target_resource_values': common_target_check,
        'common_site_FL7_skipped_reason': skipped[0]['reason'],
        'limitations': 'Arithmetic/source-join verification only; no added ecological replication or model selection.',
    }
    (REVIEW / 'comparison_checks.json').write_text(json.dumps(result, indent=2)+'\n')
    receipt['main_output_comparison'] = 'PASS; see comparison_checks.json'
    (REVIEW / 'independent_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
