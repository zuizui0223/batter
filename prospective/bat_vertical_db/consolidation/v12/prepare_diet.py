#!/usr/bin/env python3
"""Prepare the frozen v09 diet cohort for the retrospective v12 comparison.

No ecological model is fitted and no prior fitted scores or posteriors are read.
Counts, source admission, taxonomy, fold membership and support floors stay fixed.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import shutil
import zipfile

import numpy as np


HERE = Path(__file__).resolve().parent
COHORT = "capture_gedi_diet_n5"
CORE = "capture_gedi_core_n5"
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
DIET = ["det_inv", "det_vend", "det_vect", "det_vfish", "det_vunk",
        "det_scav", "det_fruit", "det_nect", "det_seed", "det_plantother"]
PLANT = ["det_fruit", "det_nect", "det_seed", "det_plantother"]
MODES = ["leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera"]
MODELS = ["B", "T", "D", "TD"]
ROSTER_SHA = "485ffe85247d01e0848ec6309e828382294717c7403db8218a8728b3f67abfea"
K29_SEMANTIC_SHA = "0f7718ee2c996f7849101aced9d0e9a7f7a46ab4d7983cc21c223a8a2a266320"
PINS = {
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
MODEL_DEFINITIONS = {
    "B": {"v10_correspondence": "M1", "traits": False, "diet": False},
    "T": {"v10_correspondence": "M2", "traits": True, "diet": False},
    "D": {"v10_correspondence": "M1 plus plant diet fraction", "traits": False, "diet": True},
    "TD": {"v10_correspondence": "M2 plus plant diet fraction", "traits": True, "diet": True},
}
CONTRASTS = [
    {"name": "diet_beyond_traits", "added_model": "TD", "previous_model": "T",
     "role": "primary", "origin": "v09_MODEL_SPEC_section6_planned_increment"},
    {"name": "traits_beyond_diet", "added_model": "TD", "previous_model": "D",
     "role": "primary", "origin": "v12_explicit_extension_before_new_fits"},
    {"name": "traits_without_diet", "added_model": "T", "previous_model": "B",
     "role": "secondary", "origin": "v12_common_diet_roster_baseline_comparison"},
    {"name": "diet_without_traits", "added_model": "D", "previous_model": "B",
     "role": "secondary", "origin": "v12_explicit_extension_before_new_fits"},
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def matrix_sha(matrix):
    return hashlib.sha256(np.asarray(matrix, dtype="<f8").tobytes(order="C")).hexdigest()


def roster_hash(ids):
    return hashlib.sha256(("\n".join(ids) + "\n").encode()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def readcsv(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f))


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def writecsv(path, rows, fields=None):
    require(bool(rows) or fields is not None, "Empty CSV needs explicit fields")
    fields = fields or list(rows[0])
    with Path(path).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows({k: row.get(k) for k in fields} for row in rows)


def deterministic_npz(path, arrays):
    """Stable bytes permit exact reproduction of the indexed covariance export."""
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for name, value in arrays.items():
            payload = io.BytesIO()
            np.lib.format.write_array(payload, np.asarray(value), allow_pickle=False)
            info = zipfile.ZipInfo(name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, payload.getvalue(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)


def describe(rows):
    return {
        "pairs": len(rows), "keys": len({r["taxon_key"] for r in rows}),
        "genera": len({r["genus"] for r in rows}),
        "landscapes": len({r["landscape_id"] for r in rows}),
        "campaigns": len({r["campaign_id"] for r in rows}),
        "panels": len({r["panel_id"] for r in rows}),
    }


def checked_rows(inp):
    original = readcsv(inp / "capture_gedi_diet_n5.csv")
    core = readcsv(inp / "capture_gedi_core_n5.csv")
    archive = readcsv(inp / "pair_decisions_v09.csv")
    ids = [r["pair_id"] for r in original]
    require(ids == sorted(set(ids)) and len(ids) == 91, "Exactly 91 unique ordered diet rows required")
    require(roster_hash(ids) == ROSTER_SHA, "Frozen v09 diet roster changed")
    core_by_id = {r["pair_id"]: r for r in core}
    archive_by_id = {r["pair_id"]: r for r in archive}
    require(len(core_by_id) == 99 and len(archive_by_id) == 729, "Source universes changed")
    membership = [r for r in readcsv(inp / "cohort_membership.csv") if r["cohort"] == COHORT]
    member_map = {r["pair_id"]: r for r in membership}
    require(len(member_map) == len(membership) == 729, "Exact diet admission roster required")
    require({r["pair_id"] for r in membership if r["included"] == "1"} == set(ids), "Admission and CSV disagree")
    rows = []
    seen_traits, seen_forests = {}, {}
    numeric = ["lower_count", "upper_count", "count_total", "effort_ratio", "log_effort_offset",
               "FL", "LD3", "LD5", "AR", "PF", *TRAITS, *DIET,
               "plant_diet_fraction", "foliage_centroid_m"]
    for original_row in original:
        pid = original_row["pair_id"]
        require(pid in core_by_id and pid in archive_by_id, pid + ": not in source core")
        # Whole-record string equality preserves audit fields as well as numeric values.
        require(original_row == core_by_id[pid] == archive_by_id[pid], pid + ": archived row changed")
        row = dict(original_row)
        for name in numeric:
            row[name] = float(row[name])
            require(math.isfinite(row[name]), pid + ": nonfinite " + name)
        for name in ["lower_count", "upper_count", "count_total"]:
            require(row[name] >= 0 and row[name].is_integer(), pid + ": noninteger count")
            row[name] = int(row[name])
        require(row["count_total"] == row["lower_count"] + row["upper_count"] >= 5,
                pid + ": total/count threshold mismatch")
        require(row["effort_ratio"] > 0 and math.isclose(
            row["log_effort_offset"], math.log(row["effort_ratio"]), rel_tol=1e-12, abs_tol=1e-12),
            pid + ": effort offset mismatch")
        require(row["method"] == "capture" and row["genus"] == row["taxon_key"].split("_")[0],
                pid + ": observation channel or literal genus changed")
        require(all(row[name] > 0 for name in ["FL", "LD3", "LD5", "AR", "PF"]),
                pid + ": nonpositive raw trait")
        expected = [math.log(row["FL"]), math.log(row["LD3"] / row["FL"]),
                    math.log(row["LD5"] / row["FL"]), math.log(row["AR"]), math.log(row["PF"])]
        require(np.allclose([row[name] for name in TRAITS], expected, rtol=1e-12, atol=1e-12),
                pid + ": transformed traits differ")
        require(all(0 <= row[name] <= 100 for name in DIET) and
                math.isclose(sum(row[name] for name in DIET), 100., rel_tol=0., abs_tol=1e-8),
                pid + ": invalid complete ten-part diet")
        fraction = sum(row[name] for name in PLANT) / 100.
        require(0 <= fraction <= 1 and math.isclose(row["plant_diet_fraction"], fraction,
                                                  rel_tol=1e-12, abs_tol=1e-12),
                pid + ": plant fraction differs from declared four-category sum")
        feature_tuple = tuple(row[name] for name in [*TRAITS, *DIET, "plant_diet_fraction"])
        previous = seen_traits.setdefault(row["taxon_key"], feature_tuple)
        require(previous == feature_tuple, pid + ": taxon features vary across observations")
        forest = seen_forests.setdefault(row["landscape_id"], row["foliage_centroid_m"])
        require(forest == row["foliage_centroid_m"], pid + ": archived forest covariate varies")
        rows.append(row)
    require(len({(r["panel_id"], r["taxon_key"]) for r in rows}) == 91,
            "Duplicate taxon within a panel would change frozen panel support")
    require(all(n >= 2 for n in collections.Counter(r["panel_id"] for r in rows).values()),
            "Frozen same-panel two-key floor not satisfied")
    counts = describe(rows)
    require(counts == {"pairs": 91, "keys": 24, "genera": 16, "landscapes": 9,
                       "campaigns": 10, "panels": 11}, "Diet cohort counts differ")
    summary = load(inp / "summary.json")
    require(summary["cohort_roster_sha256"][COHORT] == ROSTER_SHA, "Source roster pin disagrees")
    for name, count in counts.items():
        require(summary["cohort_summary"][COHORT][name] == count, "Source cohort count differs: " + name)
    exclusions = []
    for pid in sorted(set(core_by_id) - set(ids)):
        row = core_by_id[pid]
        exclusions.append({"pair_id": pid, "taxon_key": row["taxon_key"], "genus": row["genus"],
                           "landscape_id": row["landscape_id"], "panel_id": row["panel_id"],
                           "source_cohort": CORE, "destination_cohort": COHORT,
                           "exclusion_reasons": member_map[pid]["exclusion_reasons"],
                           "source_admission_changed": False})
    return rows, membership, exclusions, summary


def scaling_and_diagnostics(train):
    # v09 insertion order is retained exactly; keys in the metadata are sorted.
    unique_taxa = {r["taxon_key"]: r for r in train}
    unique_forests = {r["landscape_id"]: r for r in train}
    x = np.array([[r[t] for t in TRAITS] for r in unique_taxa.values()], dtype=float)
    forest = np.array([r["foliage_centroid_m"] for r in unique_forests.values()], dtype=float)
    if not len(x) or not len(forest):
        return None, ["empty_training_scale"], None
    mean, sd = x.mean(axis=0), x.std(axis=0, ddof=0)
    fm, fs = float(forest.mean()), float(forest.std(ddof=0))
    if np.any(sd <= 1e-10) or fs <= 1e-10:
        return None, ["training_predictor_constant"], None
    plant = np.array([r["plant_diet_fraction"] for r in unique_taxa.values()], dtype=float)
    pm, ps = float(plant.mean()), float(plant.std(ddof=0))
    scaling = {"trait_mean": mean.tolist(), "trait_sd": sd.tolist(),
               "forest_mean": fm, "forest_sd": fs,
               "trait_scaling_keys": sorted(unique_taxa),
               "forest_scaling_landscapes": sorted(unique_forests),
               "plant_fraction_mean": pm, "plant_fraction_sd": ps}
    if ps <= 1e-10:
        return scaling, ["training_diet_contrast_constant"], None
    z = np.column_stack(((x - mean) / sd, (plant - pm) / ps))
    fixed = np.column_stack((np.ones(len(z)), z))
    corr = np.corrcoef(z, rowvar=False)
    condition = float(np.linalg.cond(fixed))
    diagnostics = {"rows_unique_taxa": len(z), "columns": 7,
                   "column_names": ["intercept", *TRAITS, "plant_diet_fraction"],
                   "rank": int(np.linalg.matrix_rank(fixed)),
                   "condition_number": condition if math.isfinite(condition) else None,
                   "condition_number_infinite": not math.isfinite(condition),
                   "plant_trait_correlations": {name: float(corr[i, 5]) for i, name in enumerate(TRAITS)},
                   "predictor_only": True, "additional_support_gate": False,
                   "interpretation": "Descriptive collinearity check; not coefficient identifiability or a causal test"}
    return scaling, [], diagnostics


def make_folds(rows, inp):
    archived_folds = {f["fold_id"]: f for f in load(inp / "fold_membership_and_train_scaling.json")
                      if f["fold_id"].startswith(COHORT + "|")}
    archived_support = {f["fold_id"]: f for f in readcsv(inp / "fold_support.csv") if f["cohort"] == COHORT}
    require(len(archived_folds) == len(archived_support) == 33, "Frozen 33 diet folds required")
    folds, differences = [], []
    for held in sorted({r["landscape_id"] for r in rows}):
        target = [r for r in rows if r["landscape_id"] == held]
        outside = [r for r in rows if r["landscape_id"] != held]
        for panel in sorted({r["panel_id"] for r in target}):
            test = [r for r in target if r["panel_id"] == panel]
            test_keys, test_genera = {r["taxon_key"] for r in test}, {r["genus"] for r in test}
            for mode in MODES:
                purged = [r for r in outside
                          if (mode != "leave_landscape_and_panel_species" or r["taxon_key"] not in test_keys)
                          and (mode != "leave_landscape_and_panel_genera" or r["genus"] not in test_genera)]
                panel_counts = collections.Counter(r["panel_id"] for r in purged)
                train = [r for r in purged if panel_counts[r["panel_id"]] >= 2]
                st, tt = describe(train), describe(test)
                reasons = []
                for field, floor in [("landscapes", 5), ("keys", 8), ("genera", 5)]:
                    if st[field] < floor:
                        reasons.append("train_" + field + "_below_" + str(floor))
                if tt["keys"] < 2:
                    reasons.append("test_panel_keys_below_2")
                scaling, scale_reasons, diagnostics = scaling_and_diagnostics(train)
                reasons.extend(scale_reasons)
                train_keys = {r["taxon_key"] for r in train}
                train_genera = {r["genus"] for r in train}
                require(held not in {r["landscape_id"] for r in train}, "Held landscape leaked")
                if mode.endswith("_species"):
                    require(test_keys.isdisjoint(train_keys), "Held panel species leaked")
                if mode.endswith("_genera"):
                    require(test_genera.isdisjoint(train_genera), "Held panel genera leaked")
                fid = "|".join([COHORT, mode, panel])
                fold = {"fold_id": fid, "cohort": COHORT, "mode": mode, "held_landscape": held,
                        "test_panel": panel, "train_pair_ids": [r["pair_id"] for r in train],
                        "test_pair_ids": [r["pair_id"] for r in test],
                        "train_pairs": len(train), "train_keys": st["keys"], "train_genera": st["genera"],
                        "train_landscapes": st["landscapes"], "test_pairs": len(test), "test_keys": tt["keys"],
                        "test_keys_seen_in_training": sum(r["taxon_key"] in train_keys for r in test),
                        "support_eligible": not reasons, "failure_reasons": ";".join(reasons),
                        "scaling": scaling, "no_test_outcomes_used_for_scaling": True, "fitted": False,
                        "training_panel_singletons_removed": [r["pair_id"] for r in purged if panel_counts[r["panel_id"]] < 2],
                        "held_panel_taxon_keys": sorted(test_keys), "held_panel_genera": sorted(test_genera),
                        "predictor_design_diagnostics": diagnostics}
                old, support = archived_folds[fid], archived_support[fid]
                for name in ["train_pair_ids", "test_pair_ids", "support_eligible", "no_test_outcomes_used_for_scaling"]:
                    require(fold[name] == old[name], fid + ": frozen " + name + " differs")
                require(fold["failure_reasons"] == support["failure_reasons"], fid + ": frozen reasons differ")
                for name in ["train_pairs", "train_keys", "train_genera", "train_landscapes", "test_pairs",
                             "test_keys", "test_keys_seen_in_training"]:
                    require(fold[name] == int(support[name]), fid + ": frozen " + name + " differs")
                require((scaling is None) == (old["scaling"] is None), fid + ": scale presence differs")
                if scaling is not None:
                    for name in ["trait_scaling_keys", "forest_scaling_landscapes"]:
                        require(scaling[name] == old["scaling"][name], fid + ": scaling identities differ")
                    for name in ["trait_mean", "trait_sd", "forest_mean", "forest_sd", "plant_fraction_mean", "plant_fraction_sd"]:
                        difference = float(np.max(np.abs(np.asarray(scaling[name]) - np.asarray(old["scaling"][name]))))
                        differences.append(difference)
                        require(difference < 1e-12, fid + ": train-only scaling differs: " + name)
                folds.append(fold)
    require({f["fold_id"] for f in folds} == set(archived_folds), "Fold universe differs")
    return folds, max(differences, default=0.)


def build_jobs(folds):
    grouped = {}
    for fold in folds:
        if not fold["support_eligible"]:
            continue
        train = sorted(fold["train_pair_ids"])
        tag = roster_hash(train)[:16]
        job = grouped.setdefault(tag, {"tag": tag, "train_pair_ids": train, "test_pair_ids": set(),
                                       "fold_ids": [], "modes": set(), "scaling": fold["scaling"]})
        require(job["train_pair_ids"] == train, "Training ID hash collision")
        require(job["scaling"] == fold["scaling"], "Identical training data produced different scaling")
        job["test_pair_ids"].update(fold["test_pair_ids"])
        job["fold_ids"].append(fold["fold_id"])
        job["modes"].add(fold["mode"])
    jobs = []
    for job in grouped.values():
        for name in ["test_pair_ids", "fold_ids", "modes"]:
            job[name] = sorted(job[name])
        require(set(job["train_pair_ids"]).isdisjoint(job["test_pair_ids"]), "Union test IDs overlap training")
        job.update(owner="NEW", models=MODELS, train_roster_sha256=roster_hash(job["train_pair_ids"]),
                   test_roster_sha256=roster_hash(job["test_pair_ids"]),
                   ownership_reason="All four models are freshly fitted on this common diet training roster; no outcome-based reuse")
        jobs.append(job)
    jobs.sort(key=lambda j: (0 if "leave_landscape" in j["modes"] else 1, j["tag"]))
    return jobs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    inp, out = args.input_dir.resolve(), args.out_dir.resolve()
    require(inp != out and inp not in out.parents, "Use a fresh output outside the source inputs")
    require(not out.exists() or not any(out.iterdir()), "Refusing to overwrite a nonempty preparation directory")
    for name, digest in PINS.items():
        require(sha(inp / name) == digest, "Input pin differs: " + name)
    rows, membership, exclusions, summary = checked_rows(inp)
    ids = [r["pair_id"] for r in rows]
    keys = sorted({r["taxon_key"] for r in rows})
    forests = sorted({r["landscape_id"] for r in rows})
    with np.load(inp / "phylogeny_JDF29_verified.npz", allow_pickle=False) as original:
        names = [str(n) for n in original["names"]]
        all_cov = np.asarray(original["cov"], dtype=float)
        require(len(names) == len(set(names)) == 29 and all_cov.shape == (29, 29), "Original kernel shape/identities differ")
        require(matrix_sha(all_cov) == K29_SEMANTIC_SHA, "Original covariance semantic pin differs")
        require(set(keys) <= set(names), "Diet key absent from verified kernel")
        indices = np.array([names.index(k) for k in keys], dtype=np.int64)
        cov = all_cov[np.ix_(indices, indices)]
        draws = np.asarray(original["cov_draws"], dtype=float)[:, indices][:, :, indices]
        draw_indices = np.array(original["draw_indices"], copy=True)
    require(np.isfinite(cov).all() and np.max(abs(cov - cov.T)) < 1e-12 and
            np.allclose(np.diag(cov), 1., rtol=0., atol=1e-12), "Invalid subset kernel")
    minimum_eigenvalue = float(np.linalg.eigvalsh(cov).min())
    require(minimum_eigenvalue > 0, "Subset covariance is not positive definite")
    require(draws.shape == (20, 24, 24) and np.allclose(draws.mean(axis=0), cov, rtol=0., atol=1e-14),
            "Twenty-tree subset does not reproduce frozen mean covariance")
    chol = np.linalg.cholesky(cov)
    require(np.allclose(chol @ chol.T, cov, rtol=1e-12, atol=1e-12), "Cholesky reconstruction differs")
    folds, max_scale_difference = make_folds(rows, inp)
    jobs = build_jobs(folds)
    support = {}
    for mode in MODES:
        candidate = [f for f in folds if f["mode"] == mode]
        eligible = [f for f in candidate if f["support_eligible"]]
        support[mode] = {"candidate_panel_folds": len(candidate), "supported_panel_folds": len(eligible),
                         "supported_landscapes": len({f["held_landscape"] for f in eligible}),
                         "supported_test_pairs": len({p for f in eligible for p in f["test_pair_ids"]}),
                         "unsupported_landscapes": sorted({f["held_landscape"] for f in candidate if not f["support_eligible"]}),
                         "unsupported_fold_ids": [f["fold_id"] for f in candidate if not f["support_eligible"]]}
        archived = summary["fold_support"][COHORT][mode]
        for name in ["candidate_panel_folds", "supported_panel_folds", "supported_landscapes", "unsupported_landscapes"]:
            require(support[mode][name] == archived[name], "Archived mode support differs: " + mode + "/" + name)
    full_scaling, full_failures, full_diagnostics = scaling_and_diagnostics(rows)
    require(not full_failures, "Whole-cohort predictor scaling is invalid")
    out.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(inp / "capture_gedi_diet_n5.csv", out / "capture_gedi_diet_n5.csv")
    deterministic_npz(out / "phylogeny_JDF24_verified.npz",
                      {"names": np.array(keys), "cov": cov, "cholesky": chol,
                       "draw_indices": draw_indices, "cov_draws": draws,
                       "source_indices_in_JDF29": indices})
    writecsv(out / "cohort_admission.csv", membership)
    writecsv(out / "exclusions_from_v10_core.csv", exclusions)
    fold_fields = ["fold_id", "cohort", "mode", "held_landscape", "test_panel", "train_pairs", "train_keys",
                   "train_genera", "train_landscapes", "test_pairs", "test_keys", "test_keys_seen_in_training",
                   "support_eligible", "failure_reasons", "fitted"]
    writecsv(out / "fold_support.csv", folds, fold_fields)
    dump(out / "fold_membership_and_train_scaling.json", folds)
    dump(out / "job_manifest.json", {"cohort": COHORT, "models": MODELS, "jobs": jobs,
                                     "unsupported": [f for f in folds if not f["support_eligible"]]})
    definitions = {d["name"]: d for d in load(inp / "cohort_definitions.json")}
    exported = {name: sha(out / name) for name in ["capture_gedi_diet_n5.csv", "phylogeny_JDF24_verified.npz",
                "cohort_admission.csv", "exclusions_from_v10_core.csv", "fold_support.csv",
                "fold_membership_and_train_scaling.json", "job_manifest.json"]}
    counts = {"cohort": describe(rows), "candidate_panel_folds": len(folds),
              "supported_panel_folds": sum(f["support_eligible"] for f in folds),
              "unsupported_panel_folds": sum(not f["support_eligible"] for f in folds),
              "unique_training_jobs": len(jobs), "planned_cv_fits": len(jobs) * len(MODELS),
              "models_per_training_job": len(MODELS), "reused_fits": 0,
              "removed_from_v10_core_rows": len(exclusions)}
    design = {
        "schema_version": "batverticaldb_v12_diet_design_v1", "status": "PRE_FIT_INPUT_DESIGN_VERIFIED",
        "date_jst": "2026-12-14", "analysis_role": "Retrospective extension on outcome-exposed development data",
        "source_repo": "zuizui0223/batter", "source_branch": "analysis/bat-vertical-db-consolidation-20261213",
        "source_head_before_v12": "bd561f209386ab7d3f8b81fb1cb4217bb8db8231",
        "v10_result_commit": "1a4f2f7dac2d6556b884c1c1f836d7e0a9186073",
        "v10_model_freeze_commit": "1b42f45b1b9b3abb39adfa1f899a22f2350eeff8",
        "cohort": COHORT, "cohort_definition": definitions[COHORT],
        "cohort_roster_sha256": ROSTER_SHA, "input_pins": PINS, "output_pins": exported,
        "models": MODELS, "model_definitions": MODEL_DEFINITIONS, "contrasts": CONTRASTS,
        "response": "Upper captured records conditional on total lower+upper records and reported effort ratio",
        "common_hierarchy": "log(effort_upper/lower) + alpha + landscape + phylogenetic taxon + iid taxon",
        "diet_definition": {"column": "plant_diet_fraction", "numerator_categories": PLANT,
                            "denominator": 100., "complete_source_categories": DIET,
                            "source": "archived functional trait source; no local resource measurement"},
        "trait_columns": TRAITS, "forest_fixed_predictor_in_any_v12_model": False,
        "numerical_universe": {"pair_ids": ids, "taxon_keys": keys, "landscapes": forests,
                               "all_models_use_same_rows": True, "latent_species_count": 24,
                               "latent_landscape_count": 9},
        "covariance": {"file": "phylogeny_JDF24_verified.npz", "names": keys,
                       "source_index_in_JDF29": indices.tolist(), "source_semantic_sha256": K29_SEMANTIC_SHA,
                       "subset_semantic_sha256": matrix_sha(cov), "minimum_eigenvalue": minimum_eigenvalue,
                       "tree_draws": 20, "operation": "Exact principal submatrix of the previously verified mean covariance; no renormalization"},
        "frozen_rules": {"min_training_landscapes": 5, "min_training_keys": 8, "min_training_genera": 5,
                         "min_test_panel_keys": 2, "post_purge_training_panel_min_keys": 2,
                         "training_constant_threshold": 1e-10,
                         "scaling": "Unique training taxa/forests only, population SD; exact v09 insertion-order replay",
                         "constant_trait_or_diet_policy": "Common failure for all four models; retain failed folds",
                         "cohort_and_support_changes": False},
        "priors": {"alpha": "Normal(0,2)", "trait_beta": "independent Normal(0,1)",
                   "plant_beta": "Normal(0,1)", "random_effect_sd": "HalfNormal(1)",
                   "rho": "Beta(1,4)", "kappa": "(1-rho)/rho"},
        "sampling": {"chains": 4, "attempts": [{"warmup": 1500, "draws": 1000, "target_accept": 0.95},
                                                {"warmup": 2500, "draws": 2000, "target_accept": 0.99}],
                     "repair_policy": "One prespecified repair only following diagnostic failure; preserve all attempts"},
        "diagnostic_gate": "rank Rhat<1.01; bulk/tail ESS>=400; divergences=0; BFMI>=0.3; latent effects and predictive eta",
        "scoring": "Posterior-mixture beta-binomial log predictive density and fraction MAE; row->panel->forest; equal forest weight",
        "uncertainty": "10000 paired forest bootstrap replicates, descriptive only; retain every planned contrast",
        "prediction_rules": "Training-only likelihood and scaling; integrate unseen forest/taxon effects; no test counts or totals in training likelihood",
        "counts": counts, "support": support, "folds": folds, "jobs": jobs,
        "unsupported_folds": [f for f in folds if not f["support_eligible"]],
        "full_scaling_for_prior_or_full_fit_only": full_scaling,
        "full_predictor_design_diagnostics": full_diagnostics,
        "archived_fold_equivalence": {"folds": len(folds), "all_ids_support_reasons_equal": True,
                                      "maximum_scaling_abs_difference": max_scale_difference},
        "ownership_policy": "All four models fitted afresh on the same91-row numerical universe, no prior result selection",
        "model_fitted": False, "new_independent_holdout": 0, "observed_scores_read": False,
        "builder_sha256": sha(Path(__file__)), "design_document_sha256": sha(HERE / "DESIGN_ja.md"),
        "limits": ["Source-coded plant fraction does not measure local prey/fruit supply",
                   "Conditional prediction does not establish causation or mediation",
                   "Plant fraction and morphology can be phylogenetically correlated",
                   "Few landscapes and overlapping training sets; modes cover different populations",
                   "Recorded capture allocation is not detection-corrected use, continuous height, or 3D occupancy",
                   "Source admission and taxon concepts remain unchanged; original99-row v10/v11 results remain intact"],
    }
    dump(out / "design_manifest.json", design)
    dump(out / "data_hash_pins.json", {"input_pins": PINS, "output_pins": exported,
                                       "design_manifest_sha256": sha(out / "design_manifest.json"),
                                       "builder_sha256": design["builder_sha256"]})
    # Recheck all sources to make preservation a verified statement.
    require(all(sha(inp / name) == digest for name, digest in PINS.items()), "Source inputs changed during preparation")
    receipt = {"status": "PASSED_PRE_FIT_INPUT_PREPARATION", "model_fitted": False,
               "new_independent_holdout": 0, "counts": counts, "support": support,
               "archived_fold_equivalence": design["archived_fold_equivalence"],
               "complete_diet_categories_verified": True, "whole_source_rows_unchanged": True,
               "all_source_pins_unchanged": True, "input_paths_are_provenance_only": True,
               "input_directory": str(inp), "builder_sha256": design["builder_sha256"],
               "output_sha256": {p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()}}
    dump(out / "preparation_receipt.json", receipt)
    print(json.dumps({"status": receipt["status"], "counts": counts, "support": support,
                      "maximum_scaling_abs_difference": max_scale_difference,
                      "design_manifest_sha256": sha(out / "design_manifest.json")}, indent=2))


if __name__ == "__main__":
    main()
