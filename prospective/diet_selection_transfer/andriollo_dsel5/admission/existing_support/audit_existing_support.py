#!/usr/bin/env python3
"""Audit already-local keys and support only. No predictions, losses or new fits."""
from pathlib import Path
import hashlib
import json
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
INPUTS = []


def table(name):
    path = ROOT / name
    INPUTS.append(path)
    return pd.read_csv(path, sep='\t')


def save(frame, name):
    frame.to_csv(OUT / name, sep='\t', index=False)


def joined(values):
    return ';'.join(sorted(set(str(v) for v in values)))


# Admission keys only; no diet probabilities or resource compositions are used.
all_ctx = table('dsel2_admission/context_composition.tsv')
metadata = ['context_id', 'species', 'site', 'year', 'week', 'season_bin',
            'treatment', 'BL_sample', 'sample_ids', 'n_diet_samples']
ctx = all_ctx.loc[all_ctx.treatment.eq('treatment'), metadata].copy()
samples = table('dsel2_admission/sample_coverage.tsv')
samples = samples.loc[samples.admitted_treatment_only.eq(True)]
dates = samples.set_index('SampleID').diet_date.to_dict()
ctx['diet_dates'] = ctx.sample_ids.map(lambda v: joined(dates[s] for s in v.split(';')))
save(ctx, 'wray_exact_context_keys.tsv')

year_support = []
for (species, site, year), g in ctx.groupby(['species', 'site', 'year']):
    year_support.append(dict(species=species, site=site, year=int(year),
                             n_contexts=len(g), n_samples=int(g.n_diet_samples.sum()),
                             weeks=joined(g.week), context_ids=joined(g.context_id),
                             sample_ids=joined(';'.join(g.sample_ids).split(';')),
                             diet_dates=joined(';'.join(g.diet_dates).split(';'))))
save(pd.DataFrame(year_support), 'wray_site_year_support.tsv')

folds = table('dsel2_results/fold_support.tsv')
primary_folds = folds.loc[folds.cohort.eq('treatment_only') & folds.measurement.eq('reads')
                          & folds.epsilon.eq(.02)].copy()
save(primary_folds, 'wray_previously_scored_primary_fold_support.tsv')
primary_target_ids = set(';'.join(primary_folds.test_context_ids).split(';'))
shared = ctx.groupby(['site', 'year', 'week', 'BL_sample']).filter(lambda g: g.species.nunique() == 2)
save(shared, 'wray_shared_resource_contexts.tsv')

spatial, forward = [], []
site_counts = ctx.groupby(['species', 'site']).size()
eligible_keys = set(site_counts[site_counts >= 5].index)
eligible = ctx.loc[[tuple(x) in eligible_keys for x in ctx[['species', 'site']].values]]
early = ctx.loc[ctx.year.le(2016)]
early_counts = early.groupby(['species', 'site']).size()
early_keys = set(early_counts[early_counts >= 3].index)
early = early.loc[[tuple(x) in early_keys for x in early[['species', 'site']].values]]

for (species, site), targets in eligible.groupby(['species', 'site']):
    same = eligible.loc[eligible.species.eq(species) & eligible.site.ne(site)]
    other = eligible.loc[eligible.species.ne(species) & eligible.site.ne(site)]
    spatial.append(dict(target_species=species, target_site=site, n_targets=len(targets),
                        target_context_ids=joined(targets.context_id),
                        same_donor_sites=joined(same.site), other_donor_sites=joined(other.site),
                        same_n_sites=same.site.nunique(), other_n_sites=other.site.nunique(),
                        same_n_contexts=len(same), other_n_contexts=len(other),
                        same_training_context_ids=joined(same.context_id),
                        other_training_context_ids=joined(other.context_id),
                        all_target_outcomes_already_scored=set(targets.context_id) <= primary_target_ids,
                        design='support_only_potential_new_retrospective_contrast_not_a_frozen_protocol'))
    late = targets.loc[targets.year.ge(2017)]
    if len(late) < 3:
        continue
    self_history = early.loc[early.species.eq(species) & early.site.eq(site)]
    same_early = early.loc[early.species.eq(species) & early.site.ne(site)]
    other_early = early.loc[early.species.ne(species) & early.site.ne(site)]
    forward.append(dict(target_species=species, target_site=site, n_targets=len(late),
                        target_context_ids=joined(late.context_id),
                        own_n_early_contexts=len(self_history),
                        same_donor_sites=joined(same_early.site), other_donor_sites=joined(other_early.site),
                        same_n_sites=same_early.site.nunique(), other_n_sites=other_early.site.nunique(),
                        same_n_contexts=len(same_early), other_n_contexts=len(other_early),
                        same_training_context_ids=joined(same_early.context_id),
                        other_training_context_ids=joined(other_early.context_id),
                        both_donor_sets_meet_original_three_site_rule=(same_early.site.nunique() >= 3 and
                                                                      other_early.site.nunique() >= 3),
                        all_target_outcomes_already_scored=set(late.context_id) <= primary_target_ids,
                        design='support_only_2015_2016_to_2017_2018_with_physical_target_site_excluded'))
save(pd.DataFrame(spatial), 'wray_potential_spatial_same_other_support.tsv')
save(pd.DataFrame(forward), 'wray_potential_forward_same_other_support.tsv')

common_keys = set.intersection(*[set(zip(g.year, g.week)) for _, g in ctx.groupby(['species', 'site'])])
ghana = table('dsel1b_recovered/coverage.tsv')
ghana['previous_primary_eligible'] = ghana.matched_fruit_incidence.ge(5) & ghana.resource_proxy_total.gt(0)
save(ghana, 'ghana_existing_month_support.tsv')
ghana_folds = table('dsel1b_recovered/fold_support.tsv')
save(ghana_folds.loc[ghana_folds.minimum.eq(5) & ghana_folds.scale.eq('raw')
                    & ghana_folds.eps.eq(.02) & ghana_folds.split.eq('year')],
     'ghana_previously_scored_primary_year_support.tsv')

# Fruit corpus: count observed source support; preserve contradictory labels.
mining_path = ROOT/'fruit_source_search/Henriquesetal_DispersalbybatsinNaturallyRestoredMiningAreasoftheEasternAmazon.xlsx'
INPUTS.append(mining_path)
book = load_workbook(mining_path, read_only=True, data_only=True)
values = list(book['Campaigns_hydro'].values)
mining = pd.DataFrame(values[1:], columns=[str(c).strip() for c in values[0]])
for column in mining.columns:
    mining[column] = mining[column].map(lambda value: value.strip() if isinstance(value, str) else value)
mining['source_row'] = range(2, len(mining) + 2)
seed = mining.loc[mining.Seed_Type.fillna('').str.startswith('Type ')].copy()
seed['presence_agrees'] = seed['Presence_of _Seeds'].eq('Yes')
context_support = seed.groupby(['Specie', 'Area', 'Campaign']).agg(
    n_seed_type_rows=('Code', 'size'), n_codes=('Code', 'nunique'),
    n_presence_consistent=('presence_agrees', 'sum'), n_seed_types=('Seed_Type', 'nunique'),
    source_codes=('Code', joined), source_dates=('Date', lambda x: joined(str(v.date()) for v in x))
).reset_index()
save(context_support, 'henriques_species_site_campaign_support.tsv')
species_support = []
for species, g in seed.groupby('Specie'):
    site_n = g.groupby('Area').size()
    sc = context_support.loc[context_support.Specie.eq(species)]
    species_support.append(dict(source_bat_label=species, resolved_to_species=(' sp.' not in species),
                                seed_type_rows=len(g), n_source_codes=g.Code.nunique(),
                                n_presence_consistent=int(g.presence_agrees.sum()),
                                n_sites=g.Area.nunique(), n_campaigns=g.Campaign.nunique(),
                                n_sites_at_least_5_rows=int(site_n.ge(5).sum()),
                                n_site_campaigns=len(sc),
                                n_site_campaigns_at_least_5_rows=int(sc.n_seed_type_rows.ge(5).sum()),
                                source_sites=joined(g.Area), source_campaigns=joined(g.Campaign)))
save(pd.DataFrame(species_support), 'henriques_species_support.tsv')

# Pollen interaction matrices are published habitat marginals, not site/night records.
diniz_base = ROOT/'fruit_source_search/diniz_7814619/ugomd-spatiotemporal-bats-flowers-a46aa7e'
habitats = []
for habitat in ['savanna', 'edge', 'forest']:
    path = diniz_base/f'{habitat}_net.txt'
    INPUTS.append(path)
    matrix = pd.read_csv(path, sep='\t', index_col=0)
    for bat, row in matrix.iterrows():
        habitats.append(dict(habitat=habitat, source_bat_code=bat,
                             n_source_partner_columns=len(row),
                             reported_interaction_total=int(row.sum()),
                             n_positive_partner_columns=int(row.gt(0).sum()),
                             source_partner_labels=joined(matrix.columns),
                             physical_site_key_present=False, calendar_date_key_present=False))
save(pd.DataFrame(habitats), 'diniz_habitat_matrix_support.tsv')

taxonomy = table('paired_guano/admission/taxonomy_crosswalk.tsv')
wray_receipt = json.loads((ROOT/'dsel2_admission/source_receipt.json').read_text())
order_support = []
for order in wray_receipt['orders']:
    selected = taxonomy.loc[taxonomy.Order.eq(order)]
    order_support.append(dict(wray_order=order, hartke_dictionary_taxa=len(selected),
                              hartke_classes=joined(selected.Class),
                              dictionary_match_present=bool(len(selected))))
save(pd.DataFrame(order_support), 'wray_hartke_fixed_order_dictionary_support.tsv')

for name in ['repo_stage/prospective/diet_selection_transfer/wray_dsel2/PROTOCOL.md',
             'repo_stage/prospective/diet_selection_transfer/wray_dsel2/DECISION.md',
             'repo_stage/prospective/diet_selection_transfer/hartke_dsel3/PROTOCOL.md',
             'dsel1b_recovered/DECISION.md', 'dsel1b_recovered/analyze_ghana.py',
             'dsel2_admission/source_receipt.json',
             'fruit_source_search/FRUIT_SOURCE_ADMISSION.md',
             'fruit_source_search/mining_source_audit.json',
             'v12_bridge/dsel_join_inventory_notes.md']:
    INPUTS.append(ROOT/name)
receipt = dict(status='EXISTING_LOCAL_SUPPORT_AUDIT_ONLY', analysis_date_jst='2026-12-14',
               no_new_retrieval=True, no_predictions_or_losses_computed=True,
               code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               normalization='Trim surrounding whitespace in source string values; retain all source rows and contradictory labels.',
               wray_primary_contexts=len(ctx), wray_samples=int(ctx.n_diet_samples.sum()),
               wray_species_sites=len(spatial), wray_physical_sites=ctx.site.nunique(),
               wray_prior_primary_fold_rows=len(primary_folds),
               wray_all_primary_contexts_previously_scored=set(ctx.context_id) <= primary_target_ids,
               wray_shared_resource_keys=shared[['site','year','week','BL_sample']].drop_duplicates().to_dict('records'),
               wray_common_yearweek_keys_across_all_species_site_groups=sorted(common_keys),
               henriques_raw_rows=len(mining), henriques_seed_type_rows=len(seed),
               henriques_presence_consistent_seed_rows=int(seed.presence_agrees.sum()),
               henriques_seed_presence_yes_but_no_type=int((mining['Presence_of _Seeds'].eq('Yes') &
                                                           ~mining.Seed_Type.fillna('').str.startswith('Type ')).sum()),
               sources={str(p.relative_to(ROOT)): dict(bytes=p.stat().st_size,
                         sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(set(INPUTS))})
(OUT/'source_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
print(json.dumps({k:v for k,v in receipt.items() if k != 'sources'}, indent=2))
print(pd.DataFrame(forward).drop(columns=['target_context_ids','same_training_context_ids','other_training_context_ids','design']).to_string(index=False))
print(pd.DataFrame(species_support).drop(columns=['source_sites','source_campaigns']).to_string(index=False))
