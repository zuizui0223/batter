#!/usr/bin/env python3
"""Freeze two source-specified Guaribas effort overlays; never fit a model.

The v13 observation archive and every roster/scaler remain unchanged.  Only the
eight numerical log-effort offsets are varied.  This script accepts a v13 input
directory containing just its exact design manifest; all observations are read
from the SHA-pinned original v09 archive named by that manifest.
"""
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
V13 = HERE.parent / "v13"
V13_SOURCE_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V13_FINAL_COMMIT = "b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07"
LANDSCAPE = "Guaribas_SEMA3"
SCENARIOS = (("ratio_1", 1, 1), ("ratio_5_7", 5, 7))
NOMINAL_RATIO = 6 / 7
NOMINAL_OFFSET = -0.15415067982725836


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def json_bytes(value):
    return (json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode()


def csv_bytes(records, fields):
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields)
    writer.writeheader()
    writer.writerows(records)
    return handle.getvalue().encode()


def read_csv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def offset_sha(values):
    return digest(np.asarray(values, dtype="<f8").tobytes(order="C"))


def deterministic_zip(payloads):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for name, payload in sorted(payloads.items()):
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, payload, compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-input-dir", type=Path, required=True)
    parser.add_argument("--v13-input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--design-document", type=Path, default=HERE / "DESIGN_ja.md")
    args = parser.parse_args()
    original = args.original_input_dir.resolve()
    old_path = args.v13_input_dir.resolve() / "design_manifest.json"
    require(sha(old_path) == V13_DESIGN_SHA, "Original v13 design bytes changed")
    require(sha(V13 / "run_expansion_models.py") == V13_SOURCE_SHA, "Original v13 model source changed")
    require(sha(V13 / "CONTRACT.json") == V13_CONTRACT_SHA, "Original v13 contract changed")
    base = json.loads(old_path.read_text())
    for name, pin in base["input_pins"].items():
        require(Path(name).name == name and sha(original / name) == pin, "Original input differs: " + name)
    archive = read_csv(original / "pair_decisions_v09.csv")
    by_id = {row["pair_id"]: row for row in archive}
    require(len(archive) == len(by_id) == 729, "Original observation universe changed")
    ids = base["numerical_universe"]["pair_ids"]
    require(ids == sorted(set(ids)) and len(ids) == 109, "v13 roster changed")
    rows = [by_id[pid] for pid in ids]
    require(len({row["taxon_key"] for row in rows}) == 24 and
            len({row["landscape_id"] for row in rows}) == 13, "v13 numerical universe changed")
    changed_ids = [row["pair_id"] for row in rows if row["landscape_id"] == LANDSCAPE]
    require(len(changed_ids) == 8, "Expected exactly eight Guaribas observations")
    old_offset = np.array([float(row["log_effort_offset"]) for row in rows], dtype=np.float64)
    require(np.isfinite(old_offset).all(), "Original offsets are nonfinite")
    affected_index = [i for i, pid in enumerate(ids) if pid in set(changed_ids)]
    for pid in changed_ids:
        row = by_id[pid]
        require(float(row["effort_ratio"]) == NOMINAL_RATIO and
                float(row["log_effort_offset"]) == NOMINAL_OFFSET,
                "The archived nominal effort differs: " + pid)
        require(json.loads(row["effort_ratio_alternatives"]) == [1, 5 / 7],
                "Source-recorded alternatives changed: " + pid)
    census = []
    for job in sorted(base["jobs"], key=lambda x: x["tag"]):
        train_changed = sorted(set(job["train_pair_ids"]) & set(changed_ids))
        test_changed = sorted(set(job["test_pair_ids"]) & set(changed_ids))
        census.append(dict(tag=job["tag"], train_changed_rows=len(train_changed),
                           test_changed_rows=len(test_changed),
                           train_pair_ids_changed=";".join(train_changed),
                           test_pair_ids_changed=";".join(test_changed),
                           likelihood_affected=bool(train_changed),
                           fit_policy="NEW_FULL_REFIT"))
    affected = [r["tag"] for r in census if r["likelihood_affected"]]
    unaffected = [r["tag"] for r in census if not r["likelihood_affected"]]
    require(len(census) == 35 and len(affected) == 31 and len(unaffected) == 4,
            "Guaribas training-set census changed")
    require(sum(bool(r["test_changed_rows"]) for r in census) == 3,
            "Expected three test-only Guaribas training sets")
    scenario_records, overlay_rows = [], []
    for name, numerator, denominator in SCENARIOS:
        ratio = numerator / denominator
        log_offset = math.log(ratio)
        offsets = old_offset.copy()
        offsets[affected_index] = log_offset
        changed = np.flatnonzero(offsets != old_offset).tolist()
        require(changed == affected_index, "Effort overlay changes an unexpected row")
        scenario_records.append(dict(scenario_id=name, effort_ratio=ratio,
                                     ratio_numerator=numerator, ratio_denominator=denominator,
                                     log_effort_offset=log_offset,
                                     offset_delta_from_nominal=log_offset - NOMINAL_OFFSET,
                                     offset_vector_sha256=offset_sha(offsets),
                                     changed_pair_ids=changed_ids))
        for pid in changed_ids:
            overlay_rows.append(dict(scenario_id=name, pair_id=pid, landscape_id=LANDSCAPE,
                                     nominal_effort_ratio=NOMINAL_RATIO,
                                     nominal_log_effort_offset=NOMINAL_OFFSET,
                                     scenario_effort_ratio=ratio,
                                     scenario_log_effort_offset=log_offset,
                                     offset_delta_from_nominal=log_offset - NOMINAL_OFFSET,
                                     archived_source_row_modified=False))
    audit_payloads = {
        "effort_overlay.csv": csv_bytes(overlay_rows, list(overlay_rows[0])),
        "job_offset_census.csv": csv_bytes(census, list(census[0])),
    }
    design = copy.deepcopy(base)
    design.update(schema_version="batverticaldb_v14_effort_sensitivity_design_v1",
                  status="PRE_FIT_SOURCE_EFFORT_SENSITIVITY_FROZEN",
                  analysis_role="Retrospective source-effort sensitivity after v13 results were inspected",
                  builder_sha256=sha(Path(__file__)), design_document_sha256=sha(args.design_document),
                  source_head_before_v14=V13_FINAL_COMMIT,
                  v13_reference=dict(source_code_sha256=V13_SOURCE_SHA,
                                     contract_sha256=V13_CONTRACT_SHA,
                                     design_manifest_sha256=V13_DESIGN_SHA,
                                     final_readback_commit=V13_FINAL_COMMIT),
                  v14_output_pins={name: digest(value) for name, value in audit_payloads.items()},
                  effort_sensitivity=dict(
                      landscape_id=LANDSCAPE,
                      scenario_ids=[name for name, _, _ in SCENARIOS],
                      scenarios=scenario_records,
                      nominal_effort_ratio=NOMINAL_RATIO,
                      nominal_log_effort_offset=NOMINAL_OFFSET,
                      nominal_offset_vector_sha256=offset_sha(old_offset),
                      changed_pair_ids=changed_ids,
                      affected_cv_job_tags=affected, unaffected_cv_job_tags=unaffected,
                      refit_all_scenarios=True, posterior_reuse=False,
                      seed_policy="same_v13_fit_key_attempt_seeds",
                      seed_prefix="BatV13|",
                      cohort_membership_changed=False,
                      archived_source_rows_modified=False,
                      likelihood_and_test_prediction_offsets_both_updated=True,
                      outcome_based_choice_of_effort=False,
                      alternatives_exhaust_source_recorded_list=True,
                      model_fits_per_scenario=144, cv_fits_per_scenario=140,
                      full_fits_per_scenario=4, total_new_fits=288,
                      posterior_arrays_used_for_initialization=False,
                      unchanged_likelihood_jobs_retained_as_controls=True,
                      no_new_independent_ecological_data=True))
    payloads = dict(audit_payloads, **{"design_manifest.json": json_bytes(design)})
    bundle = deterministic_zip(payloads)
    receipt = dict(status="PREPARED_NO_MODEL_FITTING", model_fitted=False,
                   original_input_pins_verified=len(base["input_pins"]),
                   unchanged_archived_cohort_rows=109,
                   unchanged_archived_cohort_fields=sum(len(row) for row in rows),
                   numerical_offset_changes_per_scenario=8,
                   unaffected_numerical_offsets_per_scenario=101,
                   unchanged_folds=45, unchanged_supported_folds=41,
                   unchanged_training_jobs=35,
                   affected_likelihood_jobs=31, unaffected_likelihood_jobs=4,
                   source_preferred_value_not_replaced=True,
                   new_independent_holdout=0,
                   output_pins={name: digest(value) for name, value in payloads.items()},
                   frozen_design_zip_sha256=digest(bundle),
                   builder_sha256=sha(Path(__file__)),
                   original_v13_design_sha256=V13_DESIGN_SHA)
    payloads["preparation_receipt.json"] = json_bytes(receipt)
    payloads["frozen_design.zip.b64"] = base64.b64encode(bundle) + b"\n"
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    for name, payload in payloads.items():
        path = out / name
        require(not path.exists() or path.read_bytes() == payload,
                "Refusing to replace a different frozen output: " + str(path))
    for name, payload in payloads.items():
        (out / name).write_bytes(payload)
    print(json.dumps(dict(status=receipt["status"], output_dir=str(out),
                          design_manifest_sha256=digest(payloads["design_manifest.json"]),
                          scenario_ids=[r["scenario_id"] for r in scenario_records],
                          affected_cv_jobs=31, unaffected_cv_jobs=4,
                          full_new_fits=8, cv_new_fits=280,
                          reused_posteriors=0), ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
