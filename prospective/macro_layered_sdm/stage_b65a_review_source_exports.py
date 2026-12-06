#!/usr/bin/env python3
"""Independent, lightweight CSV-only review of B65A source extraction outputs.

This file does not import the extraction/reconciliation implementation or parse
RData. It independently reconstructs source-cell joins from exported tables.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import pandas as pd


def path_label(path, root):
    return str(path.relative_to(root)) if path.is_relative_to(root) else str(path)


def rooted(path, root):
    return path.resolve() if path.is_absolute() else (root / path).resolve()


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def rows(frame, columns):
    return Counter(map(tuple, frame[columns].to_numpy()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path.cwd(), help='Repository root.')
    parser.add_argument('--source', type=Path, required=True,
                        help='Directory with extraction and reconciliation CSVs; relative to --root.')
    parser.add_argument('--out', type=Path, required=True,
                        help='Output review JSON file; relative to --root.')
    args = parser.parse_args()
    root = args.root.resolve()
    source = rooted(args.source, root)
    review = rooted(args.out, root)
    used = {}

    def read(name):
        p = source / name
        data = p.read_bytes()
        used[path_label(p, root)] = dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
        return pd.read_csv(p, dtype=str, keep_default_na=False)

    fixed = read('fixed_s1_1917_links.csv')
    canonical_path = root / 'prospective/macro_layered_sdm/B64C_EXTERNAL_BAT_FOOD_LINKS.csv'
    canonical_bytes = canonical_path.read_bytes()
    require(hashlib.sha256(canonical_bytes).hexdigest() ==
            '866e7905456e1b4cd0a745408938bb9a384738ccd54163c6cb600df1aa854048', 'canonical S1 pin')
    used[path_label(canonical_path, root)] = dict(bytes=len(canonical_bytes),
                  sha256=hashlib.sha256(canonical_bytes).hexdigest())
    canonical = pd.read_csv(canonical_path, dtype=str, keep_default_na=False)
    require(len(fixed) == 1917 and fixed.source_excel_row.is_unique, 'fixed 1917 unique source IDs')
    require(set(fixed.columns) <= set(canonical.columns), 'canonical common fields')
    require(rows(fixed, fixed.columns) == rows(canonical, fixed.columns), 'all fixed S1 rows and fields equal canonical')
    keycols = ['net.id', 'study.id', 'animal.accepted.species', 'WCVP_plant_species_name']
    require(len(fixed.drop_duplicates(keycols)) == 1895, 'fixed S1 distinct accepted-name/source keys')
    target_ids = defaultdict(list)
    for r in fixed.to_dict('records'):
        target_ids[tuple(r[c] for c in keycols)].append(r['source_excel_row'])
    animal_targets = set(fixed['animal.accepted.species'])
    plant_targets = set(fixed.WCVP_plant_species_name)
    maps = {}
    ambiguous = {}
    for kind in ['animal', 'plant']:
        cross = read('published_' + kind + '_name_crosswalk.csv')
        mm = defaultdict(set)
        for r in cross.to_dict('records'):
            mm[r['original_name_token']].add(r['published_target_name'])
        maps[kind] = mm
        ambiguous[kind] = {k: sorted(v) for k, v in mm.items() if len(v) > 1}
    require(ambiguous['animal'] == {'Sturnira ludovici': ['Sturnira hondurensis', 'Sturnira ludovici']},
            'one published ambiguous animal token')
    require(not ambiguous['plant'], 'no published ambiguous plant tokens')
    source_results = {}
    whole = {}
    for prefix in ['net_long0', 'net_long']:
        cells = read(prefix + '_fixed_100_all_cells.csv.gz')
        ledger = read(prefix + '_s1_1917_reconciliation.csv')
        match_table = read(prefix + '_s1_source_cell_matches.csv')
        require(set(cells['net.id']) == set(fixed['net.id']), prefix + ' fixed network coverage')
        require(cells.source_r_position.is_unique, prefix + ' original row positions unique')
        rebuilt = defaultdict(list)
        for r in cells.to_dict('records'):
            animal, plant = r['animal.accepted.species'].strip(), r['plant.accepted.species'].strip()
            aa = maps['animal'].get(animal)
            pp = maps['plant'].get(plant)
            if aa is None:
                aa = {animal} if animal in animal_targets else set()
            if pp is None:
                pp = {plant} if plant in plant_targets else set()
            for a in aa:
                for p in pp:
                    k = r['net.id'], r['study.id'], a, p
                    if k in target_ids:
                        value = float(r['value']) if r['value'] else None
                        for sid in target_ids[k]:
                            rebuilt[sid].append(dict(position=r['source_r_position'],
                                value=value, ambiguous=len(aa) != 1 or len(pp) != 1,
                                exact=animal == a and plant == p, animal=animal, plant=plant))
        expected_match_rows = Counter((sid, x['position']) for sid, rr in rebuilt.items() for x in rr)
        actual_match_rows = Counter(map(tuple, match_table[['fixed_s1_excel_row','source_r_position']].to_numpy()))
        require(expected_match_rows == actual_match_rows, prefix + ' every source-cell correspondence')
        by_id = ledger.set_index('source_excel_row', drop=False)
        require(set(by_id.index) == set(fixed.source_excel_row), prefix + ' all source IDs retained')
        counts = Counter()
        unresolved = []
        ambiguous_animals = Counter()
        multiple_positive = both_zero_positive = exact_positive = 0
        for sid in fixed.source_excel_row:
            rr = rebuilt.get(sid, [])
            pos = [r for r in rr if r['value'] is not None and r['value'] > 0]
            zeros = [r for r in rr if r['value'] == 0]
            upos = [r for r in pos if not r['ambiguous']]
            if upos:
                status = 'ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK'
            elif pos:
                status = 'ORIGINAL_POSITIVE_TAXONOMIC_CROSSWALK_AMBIGUOUS'
                ambiguous_animals.update(set(r['animal'] for r in pos))
            elif zeros:
                status = 'ZERO_ONLY_UNDER_PUBLISHED_CROSSWALK_UNRESOLVED'
            elif rr:
                status = 'ORIGINAL_MATCH_WITHOUT_POSITIVE_VALUE'
            else:
                status = 'ORIGINAL_SOURCE_PAIR_UNMATCHED'
            counts[status] += 1
            reported = by_id.loc[sid]
            require(reported.original_source_status == status, prefix + ':' + sid + ' classification')
            for col, val in [('original_candidate_rows',len(rr)),('original_positive_candidate_rows',len(pos)),
                             ('original_zero_candidate_rows',len(zeros)),('original_positive_unambiguous_rows',len(upos))]:
                require(int(reported[col]) == val, prefix + ':' + sid + ':' + col)
            positions = set(filter(None, reported.positive_source_r_positions.split(';')))
            require(positions == {r['position'] for r in pos}, prefix + ':' + sid + ' positive positions')
            multiple_positive += len(pos) > 1
            both_zero_positive += bool(pos and zeros)
            exact_positive += any(r['exact'] for r in pos)
            if not pos:
                unresolved.append({c:reported[c] for c in keycols + ['source_excel_row','original_source_status']})
        expected_counts = {'ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK':1860,
                           'ORIGINAL_POSITIVE_TAXONOMIC_CROSSWALK_AMBIGUOUS':50,
                           'ORIGINAL_SOURCE_PAIR_UNMATCHED':6,
                           'ZERO_ONLY_UNDER_PUBLISHED_CROSSWALK_UNRESOLVED':1}
        require(dict(counts) == expected_counts, prefix + ' fixed decomposition')
        require(ambiguous_animals == {'Sturnira ludovici':50}, prefix + ' ambiguous Sturnira labels')
        # Inspect the apparent zero-only case without changing its taxonomy.
        spelling_candidate = cells[(cells['net.id']=='Olea-Wagner 2007 PDLG wet') &
            (cells['animal.accepted.species']=='Carollia perspicillata') &
            (cells['plant.accepted.species']=='Solanum rudepannum') &
            pd.to_numeric(cells.value, errors='coerce').gt(0)]
        require(len(spelling_candidate) > 0, prefix + ' positive alternate spelling exists')
        wb = read(prefix + '_whole_original_exact_bat_positive.csv')
        require(pd.to_numeric(wb.value, errors='raise').gt(0).all(), prefix + ' whole bat census positive only')
        require((wb.exact_roster_bat == 'True').all(), prefix + ' whole census exact roster only')
        require(wb.source_r_position.is_unique, prefix + ' whole original positions unique')
        # Verify fixed-network positive roster subset against the all-cell export.
        fc = cells[pd.to_numeric(cells.value,errors='coerce').gt(0) & cells.exact_roster_bat.eq('True')]
        wf = wb[wb['net.id'].isin(set(fixed['net.id']))]
        require(rows(fc,list(cells)) == rows(wf,list(cells)), prefix + ' whole/fixed original subset consistency')
        nc = read(prefix + '_whole_original_exact_bat_network_census.csv')
        calculated = wb.groupby(['study.id','net.id']).agg(
            positive_source_rows=('bat','size'), exact_bats=('bat','nunique'),
            original_plant_names=('plant.accepted.species',lambda x: x[x!=''].nunique())).reset_index()
        for r in calculated.to_dict('records'):
            nr = nc[(nc['study.id']==r['study.id']) & (nc['net.id']==r['net.id'])]
            require(len(nr)==1, prefix + ' network census unique key')
            for col in ['positive_source_rows','exact_bats','original_plant_names']:
                require(int(nr.iloc[0][col])==r[col], prefix + ' network census ' + col)
        whole[prefix] = wb
        source_results[prefix] = dict(
            fixed_all_cells=len(cells), source_status_counts=dict(counts),
            fixed_all_animal_original_id_pairs_with_zero_and_positive=int(cells.groupby(
                ['net.id','animal.id','plant.id']).value.agg(
                    lambda x: '0.0' in set(x) and '1.0' in set(x)).sum()),
            unique_accepted_name_source_key_status_counts=ledger.drop_duplicates(keycols).original_source_status.value_counts().to_dict(),
            source_cell_matches=len(match_table),
            positive_source_match_rows=int(pd.to_numeric(match_table.value).gt(0).sum()),
            multiple_positive_original_rows=multiple_positive,
            zero_and_positive_candidates=both_zero_positive,
            exact_original_positive_pair_links=exact_positive,
            ambiguous_original_animals=dict(ambiguous_animals),
            unresolved_no_published_crosswalk_positive=unresolved,
            zero_only_is_not_proven_zero_contamination=True,
            positive_alternative_spelling_source_positions=spelling_candidate.source_r_position.tolist(),
            whole_original=dict(positive_rows=len(wb),
                unique_original_id_pairs=len(wb.drop_duplicates(['net.id','animal.id','plant.id'])),
                duplicate_original_id_pair_rows=int(wb.duplicated(['net.id','animal.id','plant.id']).sum()),
                missing_accepted_plant_rows=int(wb['plant.accepted.species'].eq('').sum()),
                bats=wb.bat.nunique(), networks=wb['net.id'].nunique(), studies=wb['study.id'].nunique(),
                networks_outside_fixed_s1=sorted(set(wb['net.id'])-set(fixed['net.id'])),
                studies_outside_fixed_s1=sorted(set(wb['study.id'])-set(fixed['study.id']))))

    a, b = whole['net_long0'], whole['net_long']
    common = [c for c in a if c not in ['source_r_position','source_r_rowname']]
    require(rows(a[a['plant.accepted.species']!=''],common)==rows(b,common),
            'whole original accepted-plant filtering exactly reproduces identified object positive rows')
    meta = read('all_original_network_metadata.csv')
    require(meta['net.id'].is_unique and len(meta)==410, '410 unique original networks')
    mid = meta.set_index('net.id')
    mismatches = []
    ncomp=0
    field_map={'study.id':'study.id','latitude':'latitude','longitude':'longitude',
               'locality':'locality.id','country ':'locality','year':'year'}
    for net, g in fixed.groupby('net.id'):
        for source_field, orig_field in field_map.items():
            vals=set(g[source_field]); original=str(mid.loc[net,orig_field]); ncomp+=1
            exact=len(vals)==1 and next(iter(vals))==original
            numeric=False
            if source_field in ['latitude','longitude','year'] and len(vals)==1:
                numeric=abs(float(next(iter(vals)))-float(original))<=1e-6
            if not (exact or numeric):
                mismatches.append(dict(network=net,s1_field=source_field,original_field=orig_field,
                                       original=original,s1_values=sorted(vals)))
    require(ncomp==600 and len(mismatches)==2, '600 metadata comparisons, two encoding differences')
    require({m['network'] for m in mismatches}=={'Gomes 2013','Lima 2016'}, 'expected site text differences')
    forbidden=[c for c in meta if any(term in c.casefold() for term in ['height','effort','duration','yearstart','yearend'])]
    require(not forbidden, 'no metadata height/effort/interval fields')
    report=dict(
        review='B65A_INDEPENDENT_CSV_ONLY_SOURCE_REVIEW',
        status='PASS_WITH_EXPLICIT_SOURCE_LIMITATIONS', blocking_code_errors=[],
        original_RData_parser_rerun=False, imported_audited_implementation=False,
        biological_effects_computed=False, source_independence_admitted=False,
        canonical_fixed_s1_rows=1917, canonical_source_ids_and_all_common_columns_equal=True,
        fixed_s1_unique_accepted_name_source_keys=len(target_ids),
        fixed_s1_extra_duplicate_key_rows=int(fixed.duplicated(keycols).sum()),
        fixed_s1_rows_in_duplicate_key_groups=int(fixed.duplicated(keycols,keep=False).sum()),
        published_crosswalk_ambiguities=ambiguous, source_results=source_results,
        whole_raw_to_identified_positive_filter_exact_including_duplicates=True,
        raw_only_bats_lacking_accepted_plant_links=sorted(set(a.bat)-set(b.bat)),
        metadata_comparisons=ncomp, metadata_mismatches=mismatches,
        interpretation_requirements=[
            '1860 unambiguous crosswalk positives are source-record support, not independent validation or biological effect.',
            'The frozen1917 S1 source rows contain1895 accepted-name/source keys and22extra duplicate-key rows; all row-based status denominators retain these duplicates.',
            '50 Sturnira ludovici rows remain ambiguous because the published crosswalk also points to S. hondurensis; literal equality does not resolve taxonomic identity.',
            'Six unmatched rows and one zero-only-under-crosswalk row remain unresolved. The latter has an alternate-spelling positive original record and is not evidence of confirmed zero contamination.',
            'Original value is binary; positive row counts and duplicate source-cell counts are not abundance or sampling effort.',
            'Whole-original census is separate from the frozen S1 cohort. Its extra eight study IDs and extra networks do not enlarge the preregistered outcome universe.',
            '3040 and2091 are raw positive row counts; unique original network-animalID-plantID pair counts are3017 and2070.',
            '949 raw exact-bat rows lack accepted plant names; these do not supply identified plant resources.',
            'Mixed-object source_census bat_unique normalizes all animal labels; only exact-roster subset counts denote bats. Source author has documented this naming limitation.',
            'Original locality.id is site, locality is country, region is biogeographic region; no direct feeding-height, plant-specific feeding-height, effort, or sampling-interval measurement was recovered.'
        ],
        evidence_scope='Exported CSVs and extraction/reconciliation code review; complete RData parsing was not repeated.',
        input_files=used)
    review.parent.mkdir(parents=True, exist_ok=True)
    review.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(dict(status=report['status'], source_status_counts=source_results['net_long0']['source_status_counts'],
                          whole_original={k:v['whole_original'] for k,v in source_results.items()},
                          metadata_mismatches=mismatches),ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
