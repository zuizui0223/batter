#!/usr/bin/env python3
"""Freeze DW/DA comparisons on the exact v13 cohort; no model fitting."""
from __future__ import annotations

import argparse
import base64
import copy
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
V13 = HERE.parent / 'v13'
V14 = HERE.parent / 'v14'
V13_SOURCE_SHA = 'b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7'
V13_CONTRACT_SHA = '1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd'
V13_DESIGN_SHA = 'a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92'
V14_SOURCE_SHA = 'cc27deef82ce8146d441af27c1981ff0ad6e1a90b8c3e727f3e91c021316ae34'
V14_DESIGN_SHA = 'f15aa47be0c7815151f3924af1ca8dcf0af4744ca4a0fd14e1615e71e3b99a60'
SOURCE_HEAD = 'ba7fc41f1cbe2160e4202adf981993fb5a293f43'
LANDSCAPE = 'Guaribas_SEMA3'
SCENARIOS = (('nominal_6_7', 6, 7), ('ratio_1', 1, 1), ('ratio_5_7', 5, 7))
TRAITS = ['log_FL', 'log_LD3_FL', 'log_LD5_FL', 'log_AR', 'log_PF']
BLOCKS = {'DW': [0, 1, 2, 3], 'DA': [4]}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def json_bytes(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + '\n').encode()


def read_csv(path):
    with Path(path).open(newline='') as stream:
        return list(csv.DictReader(stream))


def csv_bytes(records):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)
    return stream.getvalue().encode()


def offset_sha(values):
    return digest(np.asarray(values, dtype='<f8').tobytes(order='C'))


def deterministic_zip(payloads):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for name, payload in sorted(payloads.items()):
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, payload, compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--original-input-dir', type=Path, required=True)
    parser.add_argument('--v13-input-dir', type=Path, required=True)
    parser.add_argument('--v14-input-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--design-document', type=Path, default=HERE / 'DESIGN_ja.md')
    args = parser.parse_args()
    base_path = args.v13_input_dir / 'design_manifest.json'
    v14_path = args.v14_input_dir / 'design_manifest.json'
    require(sha(base_path) == V13_DESIGN_SHA, 'v13 design changed')
    require(sha(v14_path) == V14_DESIGN_SHA, 'v14 design changed')
    require(sha(V13 / 'run_expansion_models.py') == V13_SOURCE_SHA, 'v13 source changed')
    require(sha(V13 / 'CONTRACT.json') == V13_CONTRACT_SHA, 'v13 contract changed')
    require(sha(V14 / 'run_effort_sensitivity.py') == V14_SOURCE_SHA, 'v14 source changed')
    base = json.loads(base_path.read_text())
    old_effort = json.loads(v14_path.read_text())['effort_sensitivity']
    require(base['trait_columns'] == TRAITS, 'Trait order changed')
    for name, pin in base['input_pins'].items():
        require(Path(name).name == name and sha(args.original_input_dir / name) == pin,
                'Original input changed: ' + name)
    archive = read_csv(args.original_input_dir / 'pair_decisions_v09.csv')
    by_id = {r['pair_id']: r for r in archive}
    require(len(archive) == len(by_id) == 729, 'Source archive roster changed')
    ids = base['numerical_universe']['pair_ids']
    require(ids == sorted(set(ids)) and len(ids) == 109, 'Numerical roster changed')
    rows = [by_id[p] for p in ids]
    require(len({r['taxon_key'] for r in rows}) == 24 and
            len({r['landscape_id'] for r in rows}) == 13, 'Cohort changed')
    overlay_ids = [r['pair_id'] for r in rows if r['landscape_id'] == LANDSCAPE]
    require(len(overlay_ids) == 8 and overlay_ids == old_effort['changed_pair_ids'],
            'Guaribas overlay roster changed')
    old = np.array([float(r['log_effort_offset']) for r in rows], dtype=np.float64)
    affected_index = [ids.index(p) for p in overlay_ids]
    nominal = math.log(6 / 7)
    for pid in overlay_ids:
        row = by_id[pid]
        require(float(row['effort_ratio']) == 6 / 7 and
                float(row['log_effort_offset']) == nominal, 'Nominal offset differs')
        require(json.loads(row['effort_ratio_alternatives']) == [1, 5 / 7], 'Source alternatives changed')
    scenario_records, overlays, census = [], [], []
    for scenario, numerator, denominator in SCENARIOS:
        ratio, value = numerator / denominator, math.log(numerator / denominator)
        offset = old.copy()
        offset[affected_index] = value
        changed = [ids[i] for i in np.flatnonzero(offset != old)]
        require(changed == ([] if scenario == 'nominal_6_7' else overlay_ids), 'Unexpected offset change')
        record = dict(scenario_id=scenario, ratio_numerator=numerator, ratio_denominator=denominator,
                      effort_ratio=ratio, log_effort_offset=value, offset_delta_from_nominal=value-nominal,
                      offset_vector_sha256=offset_sha(offset), changed_pair_ids=changed,
                      overlay_pair_ids=overlay_ids)
        scenario_records.append(record)
        if scenario != 'nominal_6_7':
            prior = next(r for r in old_effort['scenarios'] if r['scenario_id'] == scenario)
            require(all(record[k] == v for k, v in prior.items()), 'v14 effort scenario changed')
        for pid in overlay_ids:
            overlays.append(dict(scenario_id=scenario, pair_id=pid, landscape_id=LANDSCAPE,
                                 nominal_effort_ratio=6/7, nominal_log_effort_offset=nominal,
                                 scenario_effort_ratio=ratio, scenario_log_effort_offset=value,
                                 offset_delta_from_nominal=value-nominal,
                                 numerical_offset_changed=pid in changed, archived_source_row_modified=False))
        for job in sorted(base['jobs'], key=lambda r: r['tag']):
            train_changed = sorted(set(job['train_pair_ids']) & set(changed))
            test_changed = sorted(set(job['test_pair_ids']) & set(changed))
            census.append(dict(scenario_id=scenario, tag=job['tag'],
                               train_changed_rows=len(train_changed), test_changed_rows=len(test_changed),
                               train_pair_ids_changed=';'.join(train_changed),
                               test_pair_ids_changed=';'.join(test_changed),
                               likelihood_affected=bool(train_changed), fit_policy='NEW_FULL_REFIT'))
    affected = [j['tag'] for j in sorted(base['jobs'], key=lambda r:r['tag'])
                if set(j['train_pair_ids']) & set(overlay_ids)]
    unaffected = sorted(set(j['tag'] for j in base['jobs']) - set(affected))
    require(len(base['jobs']) == 35 and len(affected) == 31 and len(unaffected) == 4, 'Job census changed')
    membership = [dict(model=model, original_trait_index=i, trait_column=trait,
                       included=i in indices, plant_fraction_included=True)
                  for model, indices in BLOCKS.items() for i, trait in enumerate(TRAITS)]
    audit_payloads = {'effort_overlay.csv': csv_bytes(overlays),
                      'job_offset_census.csv': csv_bytes(census),
                      'model_block_membership.csv': csv_bytes(membership)}
    contrasts = [dict(name=name, added_model=added, previous_model=previous, role=role,
                      origin='v15_prefit_block_comparison')
                 for name, added, previous, role in [
                     ('wing_beyond_acoustics_and_diet', 'TD', 'DA', 'primary'),
                     ('acoustics_beyond_wing_and_diet', 'TD', 'DW', 'primary'),
                     ('wing_beyond_diet', 'DW', 'D', 'secondary'),
                     ('acoustics_beyond_diet', 'DA', 'D', 'secondary')]]
    design = copy.deepcopy(base)
    design.update(schema_version='batverticaldb_v15_trait_blocks_design_v1',
                  status='PRE_FIT_TRAIT_BLOCK_ABLATION_FROZEN', date_jst='2026-12-15',
                  analysis_role='Retrospective conditional trait-block comparison after v13/v14 exposure',
                  source_head_before_v15=SOURCE_HEAD, builder_sha256=sha(__file__),
                  design_document_sha256=sha(args.design_document), models=list(BLOCKS),
                  model_definitions={m:dict(traits=True, diet=True,
                                           active_trait_indices=ix, active_trait_columns=[TRAITS[i] for i in ix])
                                     for m, ix in BLOCKS.items()},
                  contrasts=contrasts,
                  ownership_policy='New DW/DA fits only; frozen verified D/TD references; no posterior reuse',
                  secondary_evaluation='All three fixed CV modes and all/Guaribas/non-Guaribas groups',
                  observed_scores_read=False, prior_v13_v14_scores_already_exposed=True,
                  v13_reference=dict(source_code_sha256=V13_SOURCE_SHA, contract_sha256=V13_CONTRACT_SHA,
                                     design_manifest_sha256=V13_DESIGN_SHA),
                  v14_reference=dict(source_code_sha256=V14_SOURCE_SHA,
                                     contract_sha256=sha(V14/'CONTRACT.json'),
                                     design_manifest_sha256=V14_DESIGN_SHA,
                                     final_readback_commit=SOURCE_HEAD),
                  v15_output_pins={n:digest(b) for n,b in audit_payloads.items()},
                  trait_blocks=dict(
                      model_trait_columns={m:[TRAITS[i] for i in ix] for m,ix in BLOCKS.items()},
                      model_trait_indices=BLOCKS, scenario_ids=[s[0] for s in SCENARIOS],
                      scenarios=scenario_records, landscape_id=LANDSCAPE, overlay_pair_ids=overlay_ids,
                      nominal_effort_ratio=6/7, nominal_log_effort_offset=nominal,
                      nominal_offset_vector_sha256=offset_sha(old),
                      affected_cv_job_tags=affected, unaffected_cv_job_tags=unaffected,
                      reference_models=['D','TD'], primary_mode='leave_landscape_and_panel_genera',
                      primary_score='posterior_mixture_log_score', secondary_score='fraction_MAE',
                      primary_group='all_forests', model_fits_per_scenario=72,
                      full_fits_per_scenario=2, cv_fits_per_scenario=70, total_new_fits=216,
                      refit_all_scenarios=True, posterior_reuse=False,
                      posterior_arrays_used_for_initialization=False,
                      all_full_fits_required_before_any_cv=6,
                      seed_policy='same_v15_fit_key_attempt_seeds', seed_prefix='BatV15|',
                      prior_predictive_seed=20261215, prior_predictive_draws=6000,
                      bootstrap_replicates=10000,
                      bootstrap_seed_label='v15:{group}:{mode}:{contrast}:{metric}',
                      archived_source_rows_modified=False, cohort_membership_changed=False,
                      likelihood_and_test_prediction_offsets_both_updated=True,
                      outcome_based_choice_of_effort=False, alternatives_exhaust_source_recorded_list=True,
                      no_new_independent_ecological_data=True,
                      drop_column_by_refitting_not_posterior_zeroing=True,
                      common_original_five_column_training_scalers=True,
                      block_dimension={'DW':4,'DA':1}, correlated_blocks_not_additive_partition=True))
    design['counts'].update(planned_cv_fits=210, planned_full_fits=6, planned_total_fits=216,
                            models_per_training_job=2, scenarios=3, reused_fits=0)
    for job in design['jobs']:
        job['models'] = list(BLOCKS)
    design['limits'] += [
        'FL includes linear size; PF is one acoustic trait, not the acoustic system',
        'Four versus one coefficients retain independent N(0,1) priors; no dimension-adjusted prior tuning',
        'Correlated blocks give conditional increments, not an additive allocation of the TD-D gain',
        'Three effort scenarios are alternatives on the same observations, not independent replications',
        'D/TD posterior draws are not regenerated here; fixed verified row predictions are reused as references']
    payloads = dict(audit_payloads, **{'design_manifest.json': json_bytes(design)})
    bundle = deterministic_zip(payloads)
    receipt = dict(status='PREPARED_NO_MODEL_FITTING', model_fitted=False,
                   original_input_pins_verified=len(base['input_pins']), unchanged_archived_cohort_rows=109,
                   unchanged_archived_cohort_fields=sum(len(r) for r in rows),
                   unchanged_folds=45, unchanged_supported_folds=41, unchanged_training_jobs=35,
                   numerical_offset_changes_per_scenario={r['scenario_id']:len(r['changed_pair_ids']) for r in scenario_records},
                   new_full_fits=6, new_cv_fits=210, new_total_fits=216, new_independent_holdout=0,
                   output_pins={n:digest(b) for n,b in payloads.items()},
                   frozen_design_zip_sha256=digest(bundle), builder_sha256=sha(__file__),
                   original_v13_design_sha256=V13_DESIGN_SHA, original_v14_design_sha256=V14_DESIGN_SHA)
    payloads['preparation_receipt.json'] = json_bytes(receipt)
    payloads['frozen_design.zip.b64'] = base64.b64encode(bundle) + b'\n'
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    for name, payload in payloads.items():
        path = out/name
        require(not path.exists() or path.read_bytes() == payload, 'Refusing to replace different frozen output: '+str(path))
    for name, payload in payloads.items():
        (out/name).write_bytes(payload)
    print(json.dumps(dict(status=receipt['status'], design_manifest_sha256=digest(payloads['design_manifest.json']),
                          new_full_fits=6, new_cv_fits=210, new_total_fits=216, output_dir=str(out)), ensure_ascii=False))


if __name__ == '__main__':
    main()
