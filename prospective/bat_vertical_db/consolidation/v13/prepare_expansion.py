#!/usr/bin/env python3
"""Prepare v13's archived, source-policy-preserving 109-row expansion; never fit.

No previous predictive scores or posterior arrays are parsed. Previous readback
files are read as opaque bytes solely to pin the later paired comparison.
"""
from __future__ import annotations

import argparse
import base64
import collections
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sqlite3
import zipfile

import numpy as np


HERE = Path(__file__).resolve().parent
COHORT = "capture_jdf_diet_n5"
BASE = "capture_jdf_n5"
V12_COHORT = "capture_gedi_diet_n5"
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
DIET = ["det_inv", "det_vend", "det_vect", "det_vfish", "det_vunk",
        "det_scav", "det_fruit", "det_nect", "det_seed", "det_plantother"]
PLANT = ["det_fruit", "det_nect", "det_seed", "det_plantother"]
MODES = ["leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera"]
MODELS = ["B", "T", "D", "TD"]
ROSTER_SHA = "3ed6b0cac34de7d948aa42301b17a93385f7bc14ae83d936e37e19d902741082"
V12_DESIGN_SHA = "5c1d4e880021c1b59ff3904c5f8b57c82aa380b4e6b9eecc96679fc3ae2d0933"
V12_ROSTER_SHA = "485ffe85247d01e0848ec6309e828382294717c7403db8218a8728b3f67abfea"
K29_SEMANTIC_SHA = "0f7718ee2c996f7849101aced9d0e9a7f7a46ab4d7983cc21c223a8a2a266320"
K24_SEMANTIC_SHA = "f58daab461bc477e12b393dea92fc5a46669f2aab45610b35b447573e8bb1ac2"
ADDED_FORESTS = {"Dzibilchaltun": 3, "Guacharacal": 4, "Guaribas_SEMA3": 8, "MorroSaoPedro": 3}
SOURCE_ISSUES = {
    ("capture", "PedrasGrandes"): "stratum_confounded_with_survey_year",
    ("capture", "Tolima"): "effort_ratio_unverified",
    ("capture", "Pinkaiti"): "archived_cells_margin_conflict_and_rounded_effort",
    ("capture", "Catuaba"): "effort_ratio_conflict_0.625_vs_0.25",
    ("acoustic", "Greensboro"): "horizontal_habitat_confounded_with_height",
}
PINS = {
    "BatVerticalDB_v0.9_design.sqlite": "de745d79dec06de424dacbc64810f71232f746bee1e0a3b6ca99717aaff9f39a",
    "capture_gedi_diet_n5.csv": "ce587c60982cee4c0d3552979a00e0c2de28c1f89e1d3278b7826baf3da43720",
    "capture_gedi_core_n5.csv": "e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d",
    "phylogeny_JDF29_verified.npz": "6a21132167aa1fa5f3b67af39044ed5aabe06621318ce710ab50ccc13f8730f2",
    "fold_membership_and_train_scaling.json": "a3df3737feb1dd5f50dc29ba9cda763f1f89d83882e7d72f6303926d2bf9fc24",
    "fold_support.csv": "02dd59cc63b8774820a24d22d8ac0fdba4f8c739a96fefd8d3f3df8f3c366b85",
    "cohort_membership.csv": "8d6dcd1d7b5880e475bbbb3dd30635953faf43116c6a27d5bb96c3d8bd66befa",
    "pair_decisions_v09.csv": "35cdcd64fad85c7210da2eb05773922d238ac83b79518e622a37123899a5a96d",
    "cohort_definitions.json": "5648aa4efbc72c752414dde4309c5878ca1dc07e4e67a294c616ac10114c291c",
    "summary.json": "ed2fa56f65c06866cb816494d6374cda958b409a6875fe800cd29a87b1931b12",
    "MODEL_SPEC.md": "2d5e99558d002a7af6da8c6bdf7819df3b9a49d5ffaf337880a18fb5a4bb6e13",
}
V12_READBACK_PINS = {
    "row_predictions.csv": "7791be21955baa28ae6451f4a31cbca8f8d7482928c59750b4a0422ff3215bf6",
    "summary.json": "7b8d71966a75e985caada0410d8154a4282b5c4a1d60b93bf282bdfd7d6ece3d",
    "model_comparison.csv": "adf720922880eef6ac88d7440d04ac5a3cdcb0e0f78a3cd6c7fc93c5c1bfb5ae",
    "per_landscape_scores.csv": "bc7d486861c8a5f08e9c7608cf937d64108b1bbf126b7ba62a66127d7bdbcb20",
    "per_landscape_comparisons.csv": "3034a400f12969e20b023a67cf0edf48fe50dedac49ae8a3a99c0a805f6eb792",
    "execution_completeness.json": "c55482e519d1fd6ecf993356889134606b7e3f911fe02f4866fb377755ac6d12",
    "scoring_receipt.json": "7ed6c32138cdd9fda3b63d9a761138997539ee186f5ff63c648b3535c7fa13cb",
}
SOURCE_ANNOTATIONS = {
    "Dzibilchaltun": {
        "primary_url": "https://revista.ib.unam.mx/index.php/bio/article/view/683",
        "primary_pdf": "https://pdfs.semanticscholar.org/2fe2/483aa93fe067620ec0097cf1ba08e224f278.pdf",
        "locator": "Original article pp.897,899; methods and Table 1",
        "status": "primary_counts_and_equal_effort_confirmed_archived_policy_preserved",
        "effort_annotation": "24 nights, three 12x2.6 m nets per stratum, six hours per night; upper nets at 8 m. Table's 72 denotes net deployments (3 nets x 24 nights), not 72 net-hours. Equal geometry/time confirms ratio 1; archived effort note is unchanged.",
        "count_annotation": "Original lower/upper net columns match the archived 24 cells; harp-trap column excluded. Marking does not establish recapture exclusion; archived unknown flag retained.",
        "remaining_limit": "Sampling on forest paths around the cenote; paired net coordinates not independently resolved. Historical taxon concepts and rights remain unresolved.",
    },
    "Guacharacal": {
        "primary_url": "https://doi.org/10.14709/BarbJ.12.1.2019.11",
        "primary_pdf": "https://secemu.org/wp-content/uploads/2022/05/Olaya_et_al_2019.pdf",
        "locator": "Original article pp.85-86; methods and Table 1",
        "status": "primary_counts_and_effort_confirmed_archived_policy_preserved",
        "effort_annotation": "Reported lower 1246 and upper 890 net-hours confirm upper/lower 5/7. The archived decimal is retained exactly. Upper sampled heights 5.4-8.4 m are not necessarily canopy.",
        "count_annotation": "Original 26 lower/upper cells match the archive. Primary text reports no recaptures; v09 recapture_status_unknown remains unchanged, with this improvement recorded only as an audit annotation.",
        "remaining_limit": "Original sampling-height contrast and historical taxon concepts remain; no local detection correction or automatic concept certification.",
    },
    "Guaribas_SEMA3": {
        "primary_url": "https://repositorio.ufpb.br/jspui/bitstream/tede/4132/1/arquivototal.pdf",
        "locator": "Nunes thesis methods and Table 2 p.32 (PDF index 33); v06 source recovery",
        "status": "archived_preferred_effort_and_explicit_alternatives_retained",
        "effort_annotation": "Preferred archived area efforts lower45360 and upper38880 m2h imply 6/7. Conflicting printed net-size descriptions imply alternatives 1 and 5/7, retained as metadata; no effort value selected using outcomes.",
        "count_annotation": "Author excludes recaptures and 22 individuals with unknown capture method. Original source-recorded counts retained; campaign already exposed in JDF29 analyses since 2026-12-05.",
        "remaining_limit": "Effort alternatives remain unresolved; preferred v09 value is a developmental convention, not unique source truth. Taxonomy and redistribution admission remain pending.",
    },
    "MorroSaoPedro": {
        "primary_url": "https://periodicos.ufsc.br/index.php/biotemas/article/view/2175-7925.2013v26n4p121",
        "locator": "Original article pp.124-125; Table 1",
        "status": "primary_event_count_and_equal_effort_confirmed_archived_policy_preserved",
        "effort_annotation": "36 nights, five nets per stratum; archived 58320 m2h per stratum confirms ratio 1. Sampled lower1-5 m and upper10-15 m.",
        "count_annotation": "Capture-event counts include recaptures. Separately documented first captures remain separate; do not replace event columns or add them to event counts. Campaign already exposed in JDF29 analyses since 2026-12-05.",
        "remaining_limit": "Events are not independent animals; count type differs from author-excluded-recapture sources, as in the unchanged archived observation definition.",
    },
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def roster_hash(ids):
    return hashlib.sha256(("\n".join(ids) + "\n").encode()).hexdigest()


def matrix_sha(matrix):
    return hashlib.sha256(np.asarray(matrix, dtype="<f8").tobytes(order="C")).hexdigest()


def readcsv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def load(path):
    return json.loads(Path(path).read_text())


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def writecsv(path, rows, fields=None):
    require(rows or fields, "Empty CSV requires explicit fields")
    fields = fields or list(rows[0])
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({key: row.get(key) for key in fields} for row in rows)


def deterministic_npz(path, arrays):
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for name, value in arrays.items():
            payload = io.BytesIO()
            np.lib.format.write_array(payload, np.asarray(value), allow_pickle=False)
            info = zipfile.ZipInfo(name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, payload.getvalue(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)


def describe(rows):
    return {"pairs": len(rows), "keys": len({r["taxon_key"] for r in rows}),
            "genera": len({r["genus"] for r in rows}), "landscapes": len({r["landscape_id"] for r in rows}),
            "campaigns": len({r["campaign_id"] for r in rows}), "panels": len({r["panel_id"] for r in rows})}


def checked_v12_design(directory):
    payload = ((directory / "design_manifest.json").read_bytes() if directory is not None else
               gzip.decompress(base64.b64decode((HERE.parent / "v12" / "design_manifest.json.gz.b64").read_bytes())))
    require(hashlib.sha256(payload).hexdigest() == V12_DESIGN_SHA, "Frozen v12 design bytes changed")
    old = json.loads(payload)
    require(old["cohort"] == V12_COHORT and old["cohort_roster_sha256"] == V12_ROSTER_SHA,
            "Unexpected v12 reference cohort")
    return old


def source_base_reasons(row):
    reasons = []
    if row["method"] != "capture": reasons.append("different_observation_method")
    if row["binomial_archive_key"] != "1": reasons.append("unresolved_archive_label")
    if row["paired_counts_known"] != "1": reasons.append("missing_or_noninteger_counts")
    if not row["count_total"] or float(row["count_total"]) < 5: reasons.append("below_count_threshold_or_missing")
    if row["effort_ratio_consistent"] != "1": reasons.append("effort_ratio_missing_or_inconsistent")
    if row["absolute_effort_ratio_conflict"] == "1": reasons.append("absolute_effort_ratio_conflict")
    require(row["source_issue"] == SOURCE_ISSUES.get((row["method"], row["landscape_id"]), ""),
            row["pair_id"] + ": frozen source disposition differs")
    if row["source_issue"]: reasons.append(row["source_issue"])
    if not all(row[k] == "1" for k in ["joint_JDF", "phylo_age_exact", "digit_unflagged"]):
        reasons.append("incomplete_JDF_or_node_age_or_flagged_digit")
    return reasons


def checked_rows(inp, old):
    archive = readcsv(inp / "pair_decisions_v09.csv")
    by_id = {r["pair_id"]: r for r in archive}
    require(len(by_id) == len(archive) == 729, "Original729-row universe changed")
    source_members = readcsv(inp / "cohort_membership.csv")
    base = {r["pair_id"]: r for r in source_members if r["cohort"] == BASE}
    old_members = {r["pair_id"]: r for r in source_members if r["cohort"] == V12_COHORT}
    require(len(base) == len(old_members) == 729, "Incomplete original admission tables")
    reasons = {}
    for row in archive:
        pid = row["pair_id"]
        base_reasons = source_base_reasons(row)
        require(";".join(base_reasons) == base[pid]["exclusion_reasons"], pid + ": base policy replay differs")
        require((not base_reasons) == (base[pid]["included"] == "1"), pid + ": base membership differs")
        reasons[pid] = base_reasons + ([] if row["diet_complete"] == "1" else ["incomplete_functional_diet"])
    preliminary = [r for r in archive if not reasons[r["pair_id"]]]
    panel_counts = collections.Counter(r["panel_id"] for r in preliminary)
    for row in preliminary:
        if panel_counts[row["panel_id"]] < 2:
            reasons[row["pair_id"]].append("fewer_than_2_keys_in_same_panel")
    raw = sorted([r for r in archive if not reasons[r["pair_id"]]], key=lambda r: r["pair_id"])
    ids = [r["pair_id"] for r in raw]
    require(roster_hash(ids) == ROSTER_SHA, "Expanded109-row roster changed")
    old_rows = readcsv(inp / "capture_gedi_diet_n5.csv")
    old_ids = [r["pair_id"] for r in old_rows]
    require(old_ids == old["numerical_universe"]["pair_ids"] and roster_hash(old_ids) == V12_ROSTER_SHA,
            "Old91-row identity changed")
    require(all(row == by_id[row["pair_id"]] for row in old_rows), "Original v12 records changed")
    require(set(old_ids) <= set(ids), "Expanded roster must preserve every old row")
    additions = [r for r in raw if r["pair_id"] not in set(old_ids)]
    require(dict(collections.Counter(r["landscape_id"] for r in additions)) == ADDED_FORESTS,
            "Unexpected added forests/rows")
    require(sorted({r["taxon_key"] for r in raw}) == old["numerical_universe"]["taxon_keys"], "Taxon universe changed")
    require(describe(raw) == {"pairs": 109, "keys": 24, "genera": 16, "landscapes": 13, "campaigns": 14, "panels": 15},
            "Expanded roster counts differ")
    require(len({(r["panel_id"], r["taxon_key"]) for r in raw}) == len(raw), "Duplicate panel/taxon")
    require(len({(r["source_url"], r["campaign_id"], r["condition"], r["method"], r["taxon_key"]) for r in raw}) == len(raw),
            "Duplicate source/campaign/condition/method/taxon")
    rows, seen = [], {}
    numeric = ["lower_count", "upper_count", "count_total", "effort_ratio", "log_effort_offset",
               "FL", "LD3", "LD5", "AR", "PF", *TRAITS, *DIET, "plant_diet_fraction"]
    for original in raw:
        row = dict(original); pid = row["pair_id"]
        for name in numeric:
            row[name] = float(row[name])
            require(math.isfinite(row[name]), pid + ": nonfinite " + name)
        for name in ["lower_count", "upper_count", "count_total"]:
            require(row[name] >= 0 and row[name].is_integer(), pid + ": invalid integer count")
            row[name] = int(row[name])
        require(row["count_total"] == row["lower_count"] + row["upper_count"] >= 5, pid + ": total mismatch")
        require(row["effort_ratio"] > 0 and math.isclose(row["log_effort_offset"], math.log(row["effort_ratio"]),
                rel_tol=1e-12, abs_tol=1e-12), pid + ": offset mismatch")
        require(bool(re.fullmatch(r"[a-z-]+_[a-z-]+", row["taxon_key"])) and
                row["genus"] == row["taxon_key"].split("_")[0], pid + ": archive identifier differs")
        require(all(row[n] > 0 for n in ["FL", "LD3", "LD5", "AR", "PF"]), pid + ": invalid raw traits")
        transformed = [math.log(row["FL"]), math.log(row["LD3"] / row["FL"]), math.log(row["LD5"] / row["FL"]),
                       math.log(row["AR"]), math.log(row["PF"])]
        require(np.allclose([row[t] for t in TRAITS], transformed, rtol=1e-12, atol=1e-12), pid + ": trait transform mismatch")
        require(all(0 <= row[t] <= 100 for t in DIET) and math.isclose(sum(row[t] for t in DIET), 100., abs_tol=1e-8),
                pid + ": invalid ten-category diet")
        require(math.isclose(row["plant_diet_fraction"], sum(row[t] for t in PLANT) / 100., rel_tol=1e-12, abs_tol=1e-12),
                pid + ": plant fraction mismatch")
        feature = tuple(row[t] for t in [*TRAITS, *DIET, "plant_diet_fraction"])
        require(seen.setdefault(row["taxon_key"], feature) == feature, pid + ": inconsistent source features")
        require(row["formal_primary_eligible"] == row["independent_holdout_eligible"] == "0", "Admission falsely promoted")
        rows.append(row)
    admission = []
    for row in archive:
        pid = row["pair_id"]
        admission.append({"cohort": COHORT, "pair_id": pid, "included": int(not reasons[pid]),
                          "exclusion_reasons": ";".join(reasons[pid]), "v09_jdf_included": base[pid]["included"],
                          "v12_included": old_members[pid]["included"], "added_to_v12": int(pid in set(ids)-set(old_ids)),
                          "source_admission_changed": False, "formal_primary_eligible": 0,
                          "independent_holdout_eligible": 0, "source_issue": row["source_issue"],
                          "placement_issue": row["placement_issue"], "prior_analysis_exposure": row["prior_analysis_exposure"],
                          "archive_zero_unverified": row["archive_zero_unverified"], "gedi_present": row["gedi_present"]})
    exclusions = [{"pair_id": r["pair_id"], "taxon_key": r["taxon_key"], "landscape_id": r["landscape_id"],
                   "panel_id": r["panel_id"], "exclusion_reasons": ";".join(reasons[r["pair_id"]])}
                  for r in archive if base[r["pair_id"]]["included"] == "1" and reasons[r["pair_id"]]]
    require(len(exclusions) == 11, "Expected9 incomplete-diet plus2 singleton exclusions")
    core = {r["pair_id"] for r in readcsv(inp / "capture_gedi_core_n5.csv")}
    base_rows = [r for r in archive if base[r["pair_id"]]["included"] == "1"]
    base_panels = collections.Counter(r["panel_id"] for r in base_rows)
    candidates = [dict(r, v13_included=int(not reasons[r["pair_id"]]), v13_exclusion_reasons=";".join(reasons[r["pair_id"]]))
                  for r in base_rows if base_panels[r["panel_id"]] >= 2 and r["pair_id"] not in core]
    require(len(candidates) == 19 and sum(r["v13_included"] for r in candidates) == 18, "Expansion candidate accounting differs")
    return rows, raw, additions, admission, exclusions, candidates, source_members


def scaling_and_diagnostics(train):
    by_key = {r["taxon_key"]: r for r in train}
    keys = sorted(by_key)
    if not keys: return None, ["empty_training_scale"], None
    x = np.array([[by_key[k][t] for t in TRAITS] for k in keys], dtype=float)
    plant = np.array([by_key[k]["plant_diet_fraction"] for k in keys], dtype=float)
    mean, sd, pm, ps = x.mean(0), x.std(0), float(plant.mean()), float(plant.std())
    scaling = {"trait_mean": mean.tolist(), "trait_sd": sd.tolist(), "trait_scaling_keys": keys,
               "plant_fraction_mean": pm, "plant_fraction_sd": ps,
               "forest_mean": None, "forest_sd": None,
               "forest_scaling_landscapes": sorted({r["landscape_id"] for r in train}),
               "forest_fixed_predictor_used": False}
    reasons = []
    if np.any(sd <= 1e-10): reasons.append("training_predictor_constant")
    if ps <= 1e-10: reasons.append("training_diet_contrast_constant")
    if reasons: return scaling, reasons, None
    z = np.column_stack(((x - mean) / sd, (plant - pm) / ps))
    fixed = np.column_stack((np.ones(len(z)), z)); corr = np.corrcoef(z, rowvar=False)
    condition = float(np.linalg.cond(fixed))
    diagnostics = {"rows_unique_taxa": len(z), "columns": 7,
                   "column_names": ["intercept", *TRAITS, "plant_diet_fraction"],
                   "rank": int(np.linalg.matrix_rank(fixed)),
                   "condition_number": condition if math.isfinite(condition) else None,
                   "condition_number_infinite": not math.isfinite(condition),
                   "plant_trait_correlations": {t: float(corr[i, 5]) for i, t in enumerate(TRAITS)},
                   "predictor_only": True, "additional_support_gate": False,
                   "interpretation": "Descriptive predictor collinearity; not coefficient identifiability or causation"}
    return scaling, [], diagnostics


def make_folds(rows):
    folds = []
    for held in sorted({r["landscape_id"] for r in rows}):
        target = [r for r in rows if r["landscape_id"] == held]
        outside = [r for r in rows if r["landscape_id"] != held]
        for panel in sorted({r["panel_id"] for r in target}):
            test = [r for r in target if r["panel_id"] == panel]
            test_keys = {r["taxon_key"] for r in test}; test_genera = {r["genus"] for r in test}
            for mode in MODES:
                purged = [r for r in outside
                          if (mode != MODES[1] or r["taxon_key"] not in test_keys)
                          and (mode != MODES[2] or r["genus"] not in test_genera)]
                panel_counts = collections.Counter(r["panel_id"] for r in purged)
                train = [r for r in purged if panel_counts[r["panel_id"]] >= 2]
                st, tt = describe(train), describe(test); reasons = []
                for field, floor in [("landscapes", 5), ("keys", 8), ("genera", 5)]:
                    if st[field] < floor: reasons.append("train_" + field + "_below_" + str(floor))
                if tt["keys"] < 2: reasons.append("test_panel_keys_below_2")
                scaling, scale_reasons, diagnostics = scaling_and_diagnostics(train); reasons.extend(scale_reasons)
                train_keys = {r["taxon_key"] for r in train}; train_genera = {r["genus"] for r in train}
                require(held not in {r["landscape_id"] for r in train}, "Held forest leaked")
                if mode == MODES[1]: require(test_keys.isdisjoint(train_keys), "Held species leaked")
                if mode == MODES[2]: require(test_genera.isdisjoint(train_genera), "Held genera leaked")
                folds.append({"fold_id": "|".join([COHORT, mode, panel]), "cohort": COHORT, "mode": mode,
                              "held_landscape": held, "test_panel": panel,
                              "train_pair_ids": [r["pair_id"] for r in train], "test_pair_ids": [r["pair_id"] for r in test],
                              "train_pairs": len(train), "train_keys": st["keys"], "train_genera": st["genera"],
                              "train_landscapes": st["landscapes"], "test_pairs": len(test), "test_keys": tt["keys"],
                              "test_keys_seen_in_training": sum(r["taxon_key"] in train_keys for r in test),
                              "support_eligible": not reasons, "failure_reasons": ";".join(reasons), "scaling": scaling,
                              "no_test_outcomes_used_for_scaling": True, "fitted": False,
                              "training_panel_singletons_removed": [r["pair_id"] for r in purged if panel_counts[r["panel_id"]] < 2],
                              "held_panel_taxon_keys": sorted(test_keys), "held_panel_genera": sorted(test_genera),
                              "predictor_design_diagnostics": diagnostics})
    require(len(folds) == 45, "Expected15 panels x3 candidate modes")
    return folds


def build_jobs(folds):
    grouped = {}
    for fold in folds:
        if not fold["support_eligible"]: continue
        train = sorted(fold["train_pair_ids"]); tag = roster_hash(train)[:16]
        job = grouped.setdefault(tag, {"tag": tag, "train_pair_ids": train, "test_pair_ids": set(),
                                       "fold_ids": [], "modes": set(), "scaling": fold["scaling"]})
        require(job["train_pair_ids"] == train and job["scaling"] == fold["scaling"], "Training job identity collision")
        job["test_pair_ids"].update(fold["test_pair_ids"]); job["fold_ids"].append(fold["fold_id"]); job["modes"].add(fold["mode"])
    jobs = []
    for job in grouped.values():
        for name in ["test_pair_ids", "fold_ids", "modes"]: job[name] = sorted(job[name])
        require(set(job["train_pair_ids"]).isdisjoint(job["test_pair_ids"]), "Test/training overlap")
        job.update(owner="NEW", models=MODELS, train_roster_sha256=roster_hash(job["train_pair_ids"]),
                   test_roster_sha256=roster_hash(job["test_pair_ids"]),
                   ownership_reason="All four models fitted afresh on the expanded training rows; no score-based reuse")
        jobs.append(job)
    return sorted(jobs, key=lambda j: (0 if MODES[0] in j["modes"] else 1, j["tag"]))


def support_summary(folds):
    support = {}
    for mode in MODES:
        candidates = [f for f in folds if f["mode"] == mode]; kept = [f for f in candidates if f["support_eligible"]]
        support[mode] = {"candidate_panel_folds": len(candidates), "supported_panel_folds": len(kept),
                         "supported_landscapes": len({f["held_landscape"] for f in kept}),
                         "supported_test_pairs": len({p for f in kept for p in f["test_pair_ids"]}),
                         "unsupported_landscapes": sorted({f["held_landscape"] for f in candidates if not f["support_eligible"]}),
                         "unsupported_fold_ids": [f["fold_id"] for f in candidates if not f["support_eligible"]]}
    return support


def paired_targets(old, folds):
    lookup = {(f["mode"], f["test_panel"]): f for f in folds}; entries = []
    for before in old["folds"]:
        after = lookup[(before["mode"], before["test_panel"])]
        require(before["test_pair_ids"] == after["test_pair_ids"], "Old evaluation panel changed")
        removed = sorted(set(before["train_pair_ids"]) - set(after["train_pair_ids"]))
        require(not removed, "An old training row was removed during expansion")
        entries.append({"mode": before["mode"], "test_panel": before["test_panel"], "held_landscape": before["held_landscape"],
                        "v12_fold_id": before["fold_id"], "v13_fold_id": after["fold_id"],
                        "test_pair_ids": before["test_pair_ids"], "v12_support_eligible": before["support_eligible"],
                        "v13_support_eligible": after["support_eligible"],
                        "shared_support_eligible": before["support_eligible"] and after["support_eligible"],
                        "v12_failure_reasons": before["failure_reasons"], "v13_failure_reasons": after["failure_reasons"],
                        "v12_train_roster_sha256": roster_hash(before["train_pair_ids"]),
                        "v13_train_roster_sha256": roster_hash(after["train_pair_ids"]),
                        "added_train_pair_ids": sorted(set(after["train_pair_ids"]) - set(before["train_pair_ids"])),
                        "removed_train_pair_ids": removed})
    old_keys = {(e["mode"], e["test_panel"]) for e in entries}
    new = [{k: f[k] for k in ["mode", "test_panel", "held_landscape", "fold_id", "test_pair_ids", "support_eligible", "failure_reasons"]}
           for f in folds if (f["mode"], f["test_panel"]) not in old_keys]
    require(len(entries) == 33 and len(new) == 12, "Old/new panel-fold accounting differs")
    summary = {}
    for mode in MODES:
        e = [r for r in entries if r["mode"] == mode]; shared = [r for r in e if r["shared_support_eligible"]]
        changed = [r for r in e if not r["v12_support_eligible"] and r["v13_support_eligible"]]
        summary[mode] = {"shared_eligible_panels": len(shared), "shared_eligible_forests": len({r["held_landscape"] for r in shared}),
                         "shared_test_rows": len({p for r in shared for p in r["test_pair_ids"]}),
                         "newly_supported_old_panels": [r["test_panel"] for r in changed],
                         "newly_supported_old_rows": len({p for r in changed for p in r["test_pair_ids"]}),
                         "added_forests_rows": len({p for r in new if r["mode"] == mode and r["support_eligible"] for p in r["test_pair_ids"]})}
    require([summary[m]["shared_test_rows"] for m in MODES] == [91, 55, 45], "Matched-v12 scoring targets changed")
    return {"schema_version": "batverticaldb_v13_v12_paired_target_map_v1", "v12_cohort": V12_COHORT,
            "v13_cohort": COHORT, "v12_design_manifest_sha256": V12_DESIGN_SHA,
            "entries": entries, "new_v13_panels": new, "summary_by_mode": summary,
            "old_scores_parsed": False, "comparison_role": "Secondary paired target comparison; expanded training sets differ"}


def source_audit(inp, raw, additions, source_members):
    database = sqlite3.connect("file:" + str(inp / "BatVerticalDB_v0.9_design.sqlite") + "?mode=ro", uri=True)
    database.row_factory = sqlite3.Row
    require(database.execute("PRAGMA integrity_check").fetchone()[0] == "ok", "Source SQLite integrity failed")
    audits = []
    for forest, expected in ADDED_FORESTS.items():
        selected = [r for r in additions if r["landscape_id"] == forest]
        cells = [dict(r) for r in database.execute("SELECT * FROM binary_observations WHERE landscape_id=?", (forest,))]
        require(len({(r["pair_id"], r["layer"]) for r in cells}) == len(cells), "Duplicate original binary cell")
        group = collections.defaultdict(list)
        for cell in cells: group[cell["pair_id"]].append(cell)
        for row in selected:
            original = group[row["pair_id"]]
            require(len(original) == 2 and {r["layer"] for r in original} == {"lower", "upper"}, "Incomplete original pair")
            for cell in original:
                require(float(row[cell["layer"] + "_count"]) == cell["count"], "Archived count changed")
                require(math.isclose(float(row["effort_ratio"]), cell["effort_upper_lower_ratio"], rel_tol=0., abs_tol=1e-12),
                        "Archived effort changed")
                require(all(row[k] == cell[k] for k in ["taxon_key", "landscape_id", "campaign_id", "condition", "method", "source_url"]),
                        "Original pair source/campaign metadata differs")
        urls = sorted({r["source_url"] for r in selected}); require(len(urls) == 1, "Mixed source URLs")
        linked = [dict(r) for r in database.execute("SELECT DISTINCT landscape_id,campaign_id FROM binary_observations WHERE source_url=?", (urls[0],))]
        require({r["landscape_id"] for r in linked} == {forest} and len(linked) == 1, "Source campaign overlaps forests")
        native_n = database.execute("SELECT count(*) FROM native_observations WHERE landscape_id=?", (forest,)).fetchone()[0]
        representations = [dict(r) for r in database.execute("SELECT * FROM representation_registry WHERE landscape_id=?", (forest,))]
        require(native_n == 0 and not representations, "New source has native/binary overlap requiring adjudication")
        require(all(not r["source_issue"] and not r["placement_issue"] for r in selected), "New unadjudicated quality flag")
        record = {"landscape_id": forest, "added_rows": len(selected), "added_keys": sorted({r["taxon_key"] for r in selected}),
                  "panel_ids": sorted({r["panel_id"] for r in selected}), "campaign_ids": sorted({r["campaign_id"] for r in selected}),
                  "source_url": urls[0], "source_locator": selected[0]["source_locator"],
                  "effort_ratio": selected[0]["effort_ratio"], "effort_note": selected[0]["effort_note"],
                  "effort_ratio_alternatives": selected[0]["effort_ratio_alternatives"],
                  "absolute_effort_present": selected[0]["absolute_effort_present"],
                  "lower_effort_m2h": selected[0]["lower_effort_m2h"], "upper_effort_m2h": selected[0]["upper_effort_m2h"],
                  "capture_count_type": selected[0]["capture_count_type"],
                  "prior_analysis_exposure": selected[0]["prior_analysis_exposure"],
                  "archive_zero_unverified_rows": sum(r["archive_zero_unverified"] == "1" for r in selected),
                  "recapture_unknown_rows": sum(r["recapture_status_unknown"] == "1" for r in selected),
                  "concept_verified_rows": sum(r["concept_verified"] == "1" for r in selected),
                  "exact_spelling_rows": sum(r["exact_accepted_spelling"] == "1" for r in selected),
                  "source_binary_pairs": len(group), "native_rows": native_n, "native_representations": len(representations),
                  "duplicate_source_campaign_taxon": 0, "independent_holdout_eligible": 0, "formal_primary_eligible": 0,
                  "source_rights": sorted({r["rights"] for r in cells}), "primary_source_annotation": SOURCE_ANNOTATIONS[forest]}
        require(record["added_rows"] == expected, "Added source row accounting differs")
        audits.append(record)
    database.close()
    universe = {r["pair_id"]: r for r in readcsv(inp / "pair_decisions_v09.csv")}
    cohort_sets = collections.defaultdict(set)
    for row in source_members:
        if row["included"] == "1": cohort_sets[row["cohort"]].add(row["pair_id"])
    cohort_audit = {}
    for name in ["capture_base_n5", BASE, "capture_gedi_core_n5", V12_COHORT, "capture_gedi_n1",
                 "capture_gedi_include_pinkaiti_n5", "capture_first_capture_known_n5"]:
        selected = [universe[p] for p in sorted(cohort_sets[name])]
        cohort_audit[name] = {**describe(selected), "missing": {k: sum(r[k] != "1" for r in selected)
            for k in ["joint_JDF", "diet_complete", "gedi_present", "phylo_age_exact", "phylo_bm_exact"]},
            "added_to_core99": len(cohort_sets[name] - cohort_sets["capture_gedi_core_n5"]),
            "removed_from_core99": len(cohort_sets["capture_gedi_core_n5"] - cohort_sets[name])}
    return {"status": "PASSED_SOURCE_POLICY_AND_DUPLICATION_AUDIT", "model_fitted": False,
            "original_candidates": 729, "expanded_cohort": describe(raw), "source_quality_policy_changed": False,
            "source_record_fields_changed": False, "new_independent_holdout": 0,
            "source_annotations_do_not_mutate_frozen_rows": True, "source_primary_audit_complete": True,
            "counts_inspected_for_identity_and_admission_only": True, "outcome_associations_inspected": False,
            "sources": audits, "defined_cohort_audit": cohort_audit,
            "deferred": {"n1": "Changes minimum total threshold; separate unexecuted sensitivity",
                         "Pinkaiti": "Explicit source issue, cannot enter the unchanged-policy main expansion",
                         "first_captures": "Separate response and only two source forests; do not replace missing first counts",
                         "Guaribas_effort_alternatives": "Existing alternatives1 and5/7 preserved; separate named sensitivity if executed"}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--v12-design-dir", type=Path)
    parser.add_argument("--v12-readback-dir", type=Path, default=HERE.parent / "v12" / "readback")
    args = parser.parse_args(); inp, out = args.input_dir.resolve(), args.out_dir.resolve()
    require(inp != out and inp not in out.parents, "Use output outside original input directory")
    require(not out.exists() or not any(out.iterdir()), "Refusing to overwrite a nonempty preparation directory")
    for name, digest in PINS.items(): require(sha(inp / name) == digest, "Input pin differs: " + name)
    old = checked_v12_design(args.v12_design_dir)
    # Opaque byte hashes only: no parsing previous performance or selecting from it.
    for name, digest in V12_READBACK_PINS.items():
        require(sha(args.v12_readback_dir / name) == digest, "v12 hash-only reference pin differs: " + name)
    rows, raw, additions, admission, exclusions, candidates, source_members = checked_rows(inp, old)
    ids = [r["pair_id"] for r in rows]; keys = sorted({r["taxon_key"] for r in rows}); forests = sorted({r["landscape_id"] for r in rows})
    audit = source_audit(inp, raw, additions, source_members)
    with np.load(inp / "phylogeny_JDF29_verified.npz", allow_pickle=False) as original:
        names = [str(n) for n in original["names"]]; all_cov = np.asarray(original["cov"], dtype=float)
        require(len(set(names)) == 29 and all_cov.shape == (29, 29) and matrix_sha(all_cov) == K29_SEMANTIC_SHA,
                "Original covariance pin/shape differs")
        indices = np.array([names.index(k) for k in keys], dtype=np.int64)
        cov = all_cov[np.ix_(indices, indices)]; draws = np.asarray(original["cov_draws"], dtype=float)[:, indices][:, :, indices]
        draw_indices = np.array(original["draw_indices"], copy=True)
    require(matrix_sha(cov) == K24_SEMANTIC_SHA == old["covariance"]["subset_semantic_sha256"], "K24 differs from v12")
    require(np.isfinite(cov).all() and np.max(abs(cov-cov.T)) < 1e-12 and np.allclose(np.diag(cov), 1., rtol=0., atol=1e-12),
            "Invalid K24 symmetry/diagonal")
    minimum_eigenvalue = float(np.linalg.eigvalsh(cov).min()); require(minimum_eigenvalue > 0, "K24 not positive definite")
    require(draws.shape == (20, 24, 24) and np.allclose(draws.mean(0), cov, rtol=0., atol=1e-14), "Twenty-tree K24 differs")
    chol = np.linalg.cholesky(cov); require(np.allclose(chol @ chol.T, cov, rtol=1e-12, atol=1e-12), "Cholesky mismatch")
    folds = make_folds(rows); jobs = build_jobs(folds); support = support_summary(folds); paired = paired_targets(old, folds)
    full_scaling, failures, diagnostics = scaling_and_diagnostics(rows); require(not failures, "Full scaling invalid")
    out.mkdir(parents=True, exist_ok=True)
    writecsv(out / (COHORT + ".csv"), raw)
    deterministic_npz(out / "phylogeny_JDF24_verified.npz", {"names": np.array(keys), "cov": cov, "cholesky": chol,
                      "draw_indices": draw_indices, "cov_draws": draws, "source_indices_in_JDF29": indices})
    require(sha(out / "phylogeny_JDF24_verified.npz") == old["output_pins"]["phylogeny_JDF24_verified.npz"],
            "Exported K24 bytes differ from v12")
    writecsv(out / "cohort_admission.csv", admission); writecsv(out / "additions_from_v12.csv", additions)
    writecsv(out / "exclusions_from_jdf.csv", exclusions); writecsv(out / "expansion_candidates_from_jdf.csv", candidates)
    fold_fields = ["fold_id", "cohort", "mode", "held_landscape", "test_panel", "train_pairs", "train_keys", "train_genera",
                   "train_landscapes", "test_pairs", "test_keys", "test_keys_seen_in_training", "support_eligible", "failure_reasons", "fitted"]
    writecsv(out / "fold_support.csv", folds, fold_fields); dump(out / "fold_membership_and_train_scaling.json", folds)
    dump(out / "job_manifest.json", {"cohort": COHORT, "models": MODELS, "jobs": jobs,
                                     "unsupported": [f for f in folds if not f["support_eligible"]]})
    dump(out / "source_audit.json", audit)
    writecsv(out / "source_audit.csv", [{**{k: v for k, v in r.items() if not isinstance(v, (dict, list))},
                "primary_status": r["primary_source_annotation"]["status"],
                "primary_locator": r["primary_source_annotation"]["locator"],
                "primary_effort_annotation": r["primary_source_annotation"]["effort_annotation"],
                "primary_count_annotation": r["primary_source_annotation"]["count_annotation"]} for r in audit["sources"]])
    dump(out / "v12_paired_target_map.json", paired)
    writecsv(out / "v12_paired_target_map.csv", [{k: json.dumps(v) if isinstance(v, list) else v for k, v in r.items()}
                                               for r in paired["entries"]])
    exported = {p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()}
    counts = {"cohort": describe(rows), "candidate_panel_folds": len(folds),
              "supported_panel_folds": sum(f["support_eligible"] for f in folds),
              "unsupported_panel_folds": sum(not f["support_eligible"] for f in folds),
              "unique_training_jobs": len(jobs), "planned_cv_fits": len(jobs)*4, "planned_full_fits": 4,
              "planned_total_fits": len(jobs)*4+4, "models_per_training_job": 4, "reused_fits": 0,
              "added_to_v12_rows": 18, "removed_from_v12_rows": 0, "source_candidates": 729,
              "original_jdf_candidates": 120, "jdf_same_panel_candidates": 118}
    design = {"schema_version": "batverticaldb_v13_expansion_design_v1", "status": "PRE_FIT_INPUT_DESIGN_VERIFIED",
              "date_jst": "2026-12-14", "analysis_role": "Retrospective expansion of previously exposed development records",
              "source_repo": "zuizui0223/batter", "source_branch": "analysis/bat-vertical-db-consolidation-20261213",
              "source_head_before_v13": "a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf", "cohort": COHORT,
              "data_file": COHORT + ".csv", "full_fit_tag": "all109",
              "cohort_definition": {"base": BASE, "method": "capture", "cut": 5, "jdf": True, "diet": True,
                                    "min_panel": 2, "gedi": False, "source_quality_policy": "unchanged_v09"},
              "cohort_roster_sha256": ROSTER_SHA, "input_pins": PINS, "output_pins": exported,
              "models": MODELS, "model_definitions": old["model_definitions"], "contrasts": old["contrasts"],
              "response": old["response"], "common_hierarchy": old["common_hierarchy"], "diet_definition": old["diet_definition"],
              "trait_columns": TRAITS, "forest_fixed_predictor_in_any_v13_model": False,
              "numerical_universe": {"pair_ids": ids, "taxon_keys": keys, "landscapes": forests,
                                     "all_models_use_same_rows": True, "latent_species_count": len(keys), "latent_landscape_count": len(forests)},
              "covariance": {"file": "phylogeny_JDF24_verified.npz", "names": keys, "source_index_in_JDF29": indices.tolist(),
                             "source_semantic_sha256": K29_SEMANTIC_SHA, "subset_semantic_sha256": K24_SEMANTIC_SHA,
                             "minimum_eigenvalue": minimum_eigenvalue, "tree_draws": 20,
                             "operation": "Exact same principal K24 submatrix and NPZ bytes as v12; no renormalization"},
              "frozen_rules": {"min_training_landscapes": 5, "min_training_keys": 8, "min_training_genera": 5,
                               "min_test_panel_keys": 2, "post_purge_training_panel_min_keys": 2, "training_constant_threshold": 1e-10,
                               "scaling": "Unique training taxa, population SD, sorted taxon-key order",
                               "constant_trait_or_diet_policy": "Common failure for all four models; retain failed folds",
                               "support_floors_changed": False, "source_quality_policy_changed": False,
                               "cohort_changed": True, "unused_GEDI_availability_and_scaling_gate_removed_explicitly": True},
              "priors": old["priors"], "sampling": old["sampling"], "diagnostic_gate": old["diagnostic_gate"],
              "scoring": old["scoring"], "uncertainty": old["uncertainty"], "prediction_rules": old["prediction_rules"],
              "counts": counts, "support": support, "folds": folds, "jobs": jobs,
              "unsupported_folds": [f for f in folds if not f["support_eligible"]],
              "full_scaling_for_prior_or_full_fit_only": full_scaling, "full_predictor_design_diagnostics": diagnostics,
              "v12_reference": {"cohort": V12_COHORT, "design_manifest_sha256": V12_DESIGN_SHA,
                                "cohort_roster_sha256": V12_ROSTER_SHA, "final_readback_commit": "a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf",
                                "readback_pins": V12_READBACK_PINS, "readback_files_hashed_only_not_parsed": True,
                                "paired_target_map": "v12_paired_target_map.json", "paired_target_summary": paired["summary_by_mode"]},
              "policy_preservation": {"v12_exact_subset": True, "unchanged_previous_rows": 91, "removed_previous_rows": 0,
                                      "added_rows": 18, "changed_source_row_fields": 0, "new_taxon_keys": 0,
                                      "same_K24_file_bytes": True, "source_quality_exclusions_unchanged": True,
                                      "only_missing_feature_in_added_rows": "GEDI, not a predictor in these four models",
                                      "source_primary_audit_complete": True, "new_independent_holdout": 0},
              "ownership_policy": "All four models refitted on the109-row numerical universe; no prior performance selection",
              "secondary_evaluation": "Compare v12/v13 on exact shared eligible old panels; show added-forest and newly-supported-old targets separately",
              "model_fitted": False, "new_independent_holdout": 0, "observed_scores_read": False,
              "builder_sha256": sha(Path(__file__)), "design_document_sha256": sha(HERE / "DESIGN_ja.md"),
              "limits": [*old["limits"], "Added forests are already outcome-exposed, not prospective test data",
                         "Guaribas preferred effort retains unresolved alternatives1 and5/7; source-record units differ",
                         "No GEDI imputation, forest mechanism, or comparison of109-row aggregate with91-row aggregate as if paired"]}
    dump(out / "design_manifest.json", design)
    dump(out / "data_hash_pins.json", {"input_pins": PINS, "output_pins": exported,
                                       "design_manifest_sha256": sha(out / "design_manifest.json"),
                                       "builder_sha256": design["builder_sha256"], "v12_reference": design["v12_reference"]})
    require(all(sha(inp/name) == digest for name, digest in PINS.items()), "Original input changed during preparation")
    receipt = {"status": "PASSED_PRE_FIT_INPUT_PREPARATION", "model_fitted": False, "new_independent_holdout": 0,
               "counts": counts, "support": support, "paired_target_summary": paired["summary_by_mode"],
               "source_policy_audit": audit["status"], "whole_source_rows_unchanged": True,
               "all_source_pins_unchanged": True, "original_input_directory": str(inp), "input_paths_are_provenance_only": True,
               "old_scores_parsed": False, "old_readback_hashed_only": True,
               "builder_sha256": design["builder_sha256"],
               "output_sha256": {p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()}}
    dump(out / "preparation_receipt.json", receipt)
    print(json.dumps({"status": receipt["status"], "counts": counts, "support": support,
                      "paired_target_summary": paired["summary_by_mode"], "design_manifest_sha256": sha(out/"design_manifest.json")}, indent=2))


if __name__ == "__main__":
    main()
