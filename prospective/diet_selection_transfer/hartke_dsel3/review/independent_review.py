#!/usr/bin/env python3
"""Independent source reconstruction of frozen DSEL3 FL round-5 primary fold.

Uses only csv/json/numpy plus the frozen config. Does not import the main
analysis implementation. Computes one fold's nine predictions, and audits all
primary/common-physical-site fold membership and temporal isolation.
"""
from __future__ import annotations

import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

ROOT = Path('/workspace/scratch/01c8ab6ba3f4')
SOURCE = ROOT / 'paired_guano/admission'
STAGE = ROOT / 'repo_stage/prospective/diet_selection_transfer/hartke_dsel3'
OUT = ROOT / 'dsel3_review'
FREEZE_COMMIT = '6485af0fb5e4190126170d02c3a152dee4b4dade'


def read_table(path: Path, delimiter: str = ',') -> list[dict[str, str]]:
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(x: np.ndarray) -> np.ndarray:
    assert np.all(np.isfinite(x)) and np.all(x >= 0)
    assert float(np.sum(x)) > 0
    return x / float(np.sum(x))


def write_tsv(path: Path, rows: list[dict]) -> None:
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    config = json.loads((STAGE / 'config.json').read_text())
    assert config['primary'] == {
        'taxonomic_level': 'family', 'guano_types': ['EP'], 'epsilon': 0.02,
        'sample_aggregation': 'mean_counts_then_close', 'night_bins': 'six',
        'site_policy': 'available_complete', 'split': 'rolling',
        'exclude_families': [], 'exclude_taxa': [],
    }
    assert config['models'] == ['U', 'A', 'D', 'H', 'L', 'M', 'S', 'S0', 'P']
    inputs = {
        'guano_MT_comm_matrix.csv': SOURCE / 'extracted/guano_MT_comm_matrix.csv',
        'community_matrix_metadata.csv': SOURCE / 'extracted/community_matrix_metadata.csv',
        'taxonomy_crosswalk.tsv': SOURCE / 'taxonomy_crosswalk.tsv',
    }
    actual_hashes = {key: digest(path) for key, path in inputs.items()}
    assert actual_hashes == config['input_sha256']

    taxonomy_rows = read_table(inputs['taxonomy_crosswalk.tsv'], '\t')
    family_for_taxon = {
        row['Species_Name']: '|'.join([
            row['Class'], row['Order'], row['Family'] or 'UNASSIGNED'
        ]) for row in taxonomy_rows
    }
    assert len(taxonomy_rows) == len(family_for_taxon) == 3623
    categories = sorted(set(family_for_taxon.values()))
    assert len(categories) == 335
    category_index = {name: i for i, name in enumerate(categories)}
    sample_counts: dict[str, np.ndarray] = {}
    with inputs['guano_MT_comm_matrix.csv'].open(newline='') as handle:
        reader = csv.reader(handle)
        header = next(reader)
        assert set(header[1:]) == set(family_for_taxon)
        family_indices = np.asarray([category_index[family_for_taxon[t]] for t in header[1:]])
        for row in reader:
            assert row[0] not in sample_counts
            raw = np.asarray([int(value) for value in row[1:]], dtype=np.int64)
            assert np.all((raw == 0) | (raw == 1))
            # Bincount groups the supplied binary taxon columns without ever
            # reading or selecting categories by their observed prevalence.
            counts = np.bincount(family_indices, weights=raw, minlength=len(categories))
            assert counts.sum() == raw.sum()
            sample_counts[row[0]] = counts

    metadata = read_table(inputs['community_matrix_metadata.csv'])
    metadata_by_id = {row['Sample_ID']: row for row in metadata}
    assert len(metadata_by_id) == len(metadata) == len(sample_counts) == 603
    assert set(metadata_by_id) == set(sample_counts)
    colonies = config['colonies']
    rounds = config['rounds']
    bins = config['night_bins']
    contexts = {}
    support = []

    for colony in colonies:
        for rnd in rounds:
            selected = [row for row in metadata if row['Colony'] == colony
                        and int(row['Sampling_round']) == rnd]
            guano_ids = [row['Sample_ID'] for row in selected
                         if row['Type'] == 'Guano' and row['Guano_Type'] == 'EP'
                         and sample_counts[row['Sample_ID']].sum() > 0]
            traps = [row for row in selected if row['Type'] == 'Malaise'
                     and row['Time'] in bins]
            site_profiles = {}
            site_bottles = {}
            incomplete = {}
            for site in sorted({row['Site'] for row in traps}):
                bottles_by_bin = {
                    clock: [row['Sample_ID'] for row in traps
                            if row['Site'] == site and row['Time'] == clock]
                    for clock in bins
                }
                missing = [clock for clock, ids in bottles_by_bin.items() if not ids]
                all_ids = [sid for ids in bottles_by_bin.values() for sid in ids]
                nonpositive = [sid for sid in all_ids if sample_counts[sid].sum() <= 0]
                if missing or nonpositive:
                    incomplete[site] = {'missing_bins': missing, 'nonpositive_ids': nonpositive}
                    continue
                bin_profiles = [np.mean([sample_counts[sid] for sid in bottles_by_bin[clock]], axis=0)
                                for clock in bins]
                site_profiles[site] = np.mean(bin_profiles, axis=0)
                site_bottles[site] = bottles_by_bin
            eligible = len(guano_ids) >= config['minimum_positive_EP'] and bool(site_profiles)
            entry = {
                'colony': colony, 'round': rnd, 'eligible': eligible,
                'positive_EP_count': len(guano_ids), 'positive_EP_ids': guano_ids,
                'complete_sites': sorted(site_profiles),
                'complete_site_bottles': site_bottles,
                'incomplete_sites': incomplete,
            }
            support.append(entry)
            if eligible:
                contexts[(colony, rnd)] = {
                    'd': close(np.mean([sample_counts[sid] for sid in guano_ids], axis=0)),
                    'a': close(np.mean(list(site_profiles.values()), axis=0)),
                    'sites': site_profiles,
                }
    assert len(contexts) == 17
    assert set((c, r) for c in colonies for r in rounds) - set(contexts) == {('BE', 7)}

    fold_audit = []
    for colony in colonies:
        for target in config['test_rounds']:
            if (colony, target) not in contexts:
                continue
            training = sorted(r for c, r in contexts if c == colony and r < target)
            if len(training) < config['minimum_past_rounds']:
                continue
            other_memberships = {
                other: sorted(r for c, r in contexts if c == other and r < target)
                for other in colonies if other != colony
            }
            assert all(r < target for r in training)
            assert all(all(r < target for r in values) for values in other_memberships.values())
            assert all(len(values) >= 3 for values in other_memberships.values())
            site_sets = [set(contexts[(colony, rnd)]['sites']) for rnd in training + [target]]
            common = sorted(set.intersection(*site_sets))
            fold_audit.append({
                'colony': colony, 'test_round': target, 'training_rounds': training,
                'P_other_colonies_training_rounds': other_memberships,
                'site_sets_by_round': {str(r): sorted(contexts[(colony, r)]['sites'])
                                      for r in training + [target]},
                'common_physical_sites': common, 'common_site_fold_evaluable': bool(common),
                'all_training_strictly_earlier': True,
            })
    assert len(fold_audit) == 8
    expected_common = {
        ('BE', 5): ['NG'], ('BE', 6): ['NG'],
        ('FL', 5): ['BF'], ('FL', 6): ['BF'], ('FL', 7): [],
        ('NP', 5): ['FH'], ('NP', 6): ['FH'], ('NP', 7): ['FH'],
    }
    assert {(row['colony'], row['test_round']): row['common_physical_sites']
            for row in fold_audit} == expected_common

    colony, target = 'FL', 5
    training_rounds = [2, 3, 4]
    ds = np.stack([contexts[(colony, r)]['d'] for r in training_rounds])
    aa = np.stack([contexts[(colony, r)]['a'] for r in training_rounds])
    observed = contexts[(colony, target)]['d']
    epsilon = config['primary']['epsilon']
    k = len(categories)

    def smooth(values: np.ndarray) -> np.ndarray:
        return (1 - epsilon) * values + epsilon / k

    def from_log(log_values: np.ndarray) -> np.ndarray:
        return close(np.exp(log_values - np.max(log_values)))

    g = np.mean(np.log(smooth(ds)) - np.log(smooth(aa)), axis=0)
    A = smooth(contexts[(colony, target)]['a'])
    D = smooth(np.mean(ds, axis=0))
    v = np.mean([np.mean(np.sqrt(np.stack([contexts[(other, r)]['d']
                                        for r in training_rounds])), axis=0)
                 for other in ['BE', 'NP']], axis=0)
    predictions = {
        'U': np.full(k, 1/k),
        'A': A,
        'D': D,
        'H': smooth(close(np.square(np.mean(np.sqrt(ds), axis=0)))),
        'L': smooth(ds[-1]),
        'M': 0.5 * (A + D),
        'S': from_log(np.log(A) + g),
        'S0': from_log(np.log(smooth(np.mean(aa, axis=0))) + g),
        'P': smooth(close(np.square(v))),
    }
    assert list(predictions) == config['models']
    score_rows, prediction_rows = [], []
    for model, p in predictions.items():
        assert np.all(p > 0) and abs(p.sum() - 1) < 1e-12
        score_rows.append({'setting': 'primary', 'colony': colony, 'test_round': target,
                           'model': model, 'H2': float(1 - np.dot(np.sqrt(observed), np.sqrt(p))),
                           'TV': float(0.5 * np.abs(observed - p).sum())})
        for category, value, actual in zip(categories, p, observed):
            prediction_rows.append({'setting': 'primary', 'colony': colony, 'test_round': target,
                                    'model': model, 'category': category,
                                    'predicted': float(value), 'observed': float(actual)})

    write_tsv(OUT / 'independent_fold_scores.tsv', score_rows)
    write_tsv(OUT / 'independent_fold_predictions.tsv', prediction_rows)
    write_tsv(OUT / 'independent_fold_parameters.tsv', [
        {'category': cat, 'log_correction_g': float(g[i]),
         'historical_resource_mean': float(np.mean(aa, axis=0)[i]),
         'historical_diet_mean': float(np.mean(ds, axis=0)[i]),
         'last_diet': float(ds[-1, i])}
        for i, cat in enumerate(categories)
    ])
    write_tsv(OUT / 'independent_context_profiles.tsv', [
        {'colony': c, 'round': r, 'category': cat,
         'diet': float(values['d'][i]), 'resource': float(values['a'][i])}
        for (c, r), values in sorted(contexts.items())
        for i, cat in enumerate(categories)
    ])
    receipt = {
        'freeze_commit': FREEZE_COMMIT,
        'protocol_sha256': digest(STAGE / 'PROTOCOL.md'),
        'config_sha256': digest(STAGE / 'config.json'),
        'source_hashes': actual_hashes,
        'independent_code_sha256': digest(Path(__file__)),
        'main_analysis_imported_or_executed': False,
        'python': platform.python_version(), 'numpy': np.__version__,
        'source_samples': len(sample_counts), 'source_taxa': len(family_for_taxon),
        'family_categories': k, 'eligible_primary_contexts': len(contexts),
        'primary_future_contexts': len(fold_audit),
        'common_site_future_contexts': sum(row['common_site_fold_evaluable'] for row in fold_audit),
        'independently_scored_fold': {'colony': colony, 'test_round': target,
                                      'training_rounds': training_rounds},
        'probability_sum_max_error': max(abs(p.sum()-1) for p in predictions.values()),
        'scores': score_rows,
        'fold_memberships': fold_audit,
        'primary_context_support': support,
        'main_output_comparison': 'pending',
    }
    (OUT / 'independent_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({key: receipt[key] for key in [
        'family_categories', 'eligible_primary_contexts', 'primary_future_contexts',
        'common_site_future_contexts', 'probability_sum_max_error', 'scores'
    ]}, indent=2))


if __name__ == '__main__':
    main()
