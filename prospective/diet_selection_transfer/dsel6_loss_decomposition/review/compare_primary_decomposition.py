#!/usr/bin/env python3
"""Compare already saved independent primary DSEL6 arrays with main outputs.

This comparison reads no main implementation. The independent execution receipt
and its output hashes must already exist and match before any comparison occurs.
The main all-nine self-check receipt is recorded as a separate scope.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


TOL = 1e-12
MODELS = ("MATCHED", "POOL", "SWAPPED", "U")
COMPARATORS = ("POOL", "SWAPPED")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return [r for r in csv.DictReader(handle, delimiter="\t")
                if r.get("setting", "primary") == "primary"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--independent", type=Path, required=True)
    parser.add_argument("--main", type=Path, required=True)
    args = parser.parse_args()
    started = datetime.now(timezone.utc).isoformat()
    independent_receipt_path = args.independent / "independent_execution_receipt.json"
    independent_receipt = json.loads(independent_receipt_path.read_text())
    checks, input_hashes = [], {}

    def exact(name, actual, expected):
        passed = actual == expected
        checks.append({"check": name, "kind": "exact", "passed": bool(passed),
                       "n_values": len(actual) if isinstance(actual, (list, tuple, dict, set)) else 1,
                       "max_abs_difference": 0.0 if passed else None})
        if not passed:
            raise AssertionError(name)

    def close(name, actual, expected, allow_nan=False):
        a, b = np.asarray(actual, dtype=float), np.asarray(expected, dtype=float)
        exact(name + ":shape", a.shape, b.shape)
        both_nan = np.isnan(a) & np.isnan(b)
        if allow_nan:
            valid = np.isfinite(a) & np.isfinite(b)
            exact(name + ":matching_undefined", bool((both_nan | valid).all()), True)
            delta = np.abs(a[valid] - b[valid])
        else:
            exact(name + ":finite", bool(np.isfinite(a).all() and np.isfinite(b).all()), True)
            delta = np.abs(a - b)
        difference = float(delta.max()) if delta.size else 0.0
        checks.append({"check": name, "kind": "absolute_tolerance", "passed": difference <= TOL,
                       "n_values": int(a.size), "max_abs_difference": difference})
        if difference > TOL:
            raise AssertionError(f"{name}: {difference} > {TOL}")

    exact("independent_reconstruction_passed", independent_receipt["status"], "PASS")
    exact("independent_protected_from_main_code", independent_receipt["main_dsel6_code_read_or_imported"], False)
    exact("independent_saved_before_main_output_read", independent_receipt["main_dsel6_numeric_outputs_read_before_this_execution"], False)
    exact("independent_executed_code_unchanged",
          digest(args.independent / "independent_primary_decomposition.py"),
          independent_receipt["executed_code_sha256"])
    for name, expected in independent_receipt["outputs"].items():
        p = args.independent / name
        actual = {"bytes": p.stat().st_size, "sha256": digest(p)}
        exact("independent_output_identity:" + name, actual, expected)

    def load(which, name):
        p = (args.independent if which == "independent" else args.main) / name
        input_hashes[which + "/" + name] = {"bytes": p.stat().st_size, "sha256": digest(p)}
        return rows(p)

    def mapping(records, key, label):
        result = {key(r): r for r in records}
        exact(label + ":unique_keys", len(result), len(records))
        return result

    def compare_fields(label, left, right, field_pairs, allow_nan=False):
        exact(label + ":keys", set(left), set(right))
        ordered = sorted(left)
        close(label + ":values", [[left[key][a] for a, b in field_pairs] for key in ordered],
              [[right[key][b] for a, b in field_pairs] for key in ordered], allow_nan=allow_nan)

    def context_key(r):
        return r["species"], r["colony"], r["date"], r["category"]

    ic = mapping(load("independent", "independent_primary_context_contributions.tsv.gz"), context_key, "independent_contexts")
    mc = mapping(load("main", "context_contributions.tsv.gz"), context_key, "main_contexts")
    context_fields = ["d", "target_weight", "equal_colony_descriptive_weight"]
    context_fields += [x + m for m in MODELS for x in ["p_", "loss_"]]
    context_fields += [x + c for c in COMPARATORS for x in ["gain_", "overlap_gain_", "probability_offset_"]]
    compare_fields("all_primary_context_vectors_losses_gains_weights", ic, mc, [(f, f) for f in context_fields])
    exact("context_row_count", len(ic), 26400)
    exact("context_ids_match", [ic[k]["context_id"] for k in sorted(ic)], [mc[k]["context_id"] for k in sorted(ic)])

    def own_aggregate_key(r):
        return r["aggregation"], r["group"], r["category"]

    def main_group(r):
        return r["colony"] if r["aggregation"] == "colony" else (r["species"] if r["aggregation"] == "species" else "ALL")

    def main_aggregate_key(r):
        return r["aggregation"], main_group(r), r["category"]

    ia = mapping(load("independent", "independent_primary_category_aggregates.tsv.gz"), own_aggregate_key, "independent_aggregates")
    ma = mapping(load("main", "category_summaries.tsv.gz"), main_aggregate_key, "main_aggregates")
    aggregate_fields = ["mean_d"]
    aggregate_fields += [x + m for m in MODELS for x in ["mean_p_", "mean_loss_"]]
    aggregate_fields += [x + c for c in COMPARATORS for x in ["mean_gain_", "mean_overlap_gain_", "mean_probability_offset_"]]
    compare_fields("all_primary_colony_species_overall_category_aggregates", ia, ma,
                   [(f, f) for f in aggregate_fields])
    exact("aggregate_category_rows", len(ia), 3872)
    for own_field, main_field in [("unseen_in_source_training", "unseen_in_source_training"),
                                 ("absent_from_source_dictionary", "absent_from_hartke_dictionary")]:
        exact("aggregate_support_flags:" + own_field,
              [ia[k][own_field] for k in sorted(ia)], [ma[k][main_field] for k in sorted(ia)])

    long_main = mapping(load("main", "category_contrast_summaries.tsv.gz"),
                        lambda r: (*main_aggregate_key(r), r["comparator"]), "main_long_contrasts")
    long_own = {}
    for key, r in ia.items():
        for comp in COMPARATORS:
            long_own[(*key, comp)] = {f: r[f + "_" + comp]
                for f in ["mean_gain", "mean_overlap_gain", "mean_probability_offset", "positive_share", "negative_share"]}
    compare_fields("all_primary_long_allocations_and_budget_shares", long_own, long_main,
                   [(f, f) for f in ["mean_gain", "mean_overlap_gain", "mean_probability_offset", "positive_share", "negative_share"]],
                   allow_nan=True)

    ib = mapping(load("independent", "independent_primary_budgets.tsv"),
                 lambda r: (r["aggregation"], r["group"], r["comparator"]), "independent_budgets")
    mb = mapping(load("main", "gain_budgets.tsv"),
                 lambda r: (r["aggregation"], main_group(r), r["comparator"]), "main_budgets")
    compare_fields("all_22_primary_signed_budgets", ib, mb,
                   [(f, f) for f in ["net_gain", "positive_budget", "negative_budget", "absolute_budget", "n_contexts", "n_categories"]])

    im = mapping(load("independent", "independent_primary_target_membership.tsv"),
                 lambda r: r["context_id"], "independent_target_memberships")
    mm = mapping(load("main", "target_memberships_weights.tsv"),
                 lambda r: r["context_id"], "main_target_memberships")
    exact("target_membership_key_set", set(im), set(mm))
    membership_text = ["setting", "context_id", "colony", "species", "date", "season", "dataset", "n_samples", "sample_ids",
                       "retained_label_detections", "original_label_detections"]
    exact("all_75_target_memberships_and_support",
          [[im[k][f] for f in membership_text] for k in sorted(im)],
          [[mm[k][f] for f in membership_text] for k in sorted(im)])
    compare_fields("all_target_weights_and_support_masses", im, mm,
        [(f, f) for f in ["mass_unseen_in_source_training", "mass_absent_from_source_dictionary",
                         "target_weight", "equal_colony_descriptive_weight"]])

    ism = mapping(load("independent", "independent_primary_source_membership.tsv"),
                  lambda r: (r["species"], r["colony"], r["round"]), "independent_source_memberships")
    msm = mapping(load("main", "source_context_memberships.tsv"),
                  lambda r: (r["species"], r["colony"], r["round"]), "main_source_memberships")
    exact("source_member_keys", set(ism), set(msm))
    source_fields = ["setting", "species", "colony", "round", "n_candidate_EP", "n_positive_EP", "eligible", "sample_ids", "reason"]
    exact("all_20_source_context_memberships",
          [[ism[k][f] for f in source_fields] for k in sorted(ism)],
          [[msm[k][f] for f in source_fields] for k in sorted(ism)])

    own_family_rows = load("independent", "independent_primary_species_family.tsv.gz")
    families = mapping([r for r in own_family_rows if r["comparator"] == "POOL"],
                       lambda r: (r["species"], r["category"]), "independent_species_families")
    main_families = mapping(load("main", "primary_family_table.tsv"),
                           lambda r: (r["species"], r["category"]), "main_species_families")
    family_fields = [("source_arithmetic_mean_d", "source_species_arithmetic_mean_d"),
                     ("target_arithmetic_mean_d", "target_species_arithmetic_mean_d")]
    family_fields += [("predicted_" + m, "saved_p_" + m) for m in MODELS]
    family_fields += [("mean_loss_" + m, "mean_loss_" + m) for m in MODELS]
    compare_fields("primary_all_species_source_target_compositions_saved_predictions_losses", families, main_families, family_fields)
    main_source_means = mapping(load("main", "primary_source_species_arithmetic_means.tsv"),
                               lambda r: (r["species"], r["category"]), "main_source_arithmetic_means")
    compare_fields("source_arithmetic_species_mean_table", families, main_source_means,
                   [("source_arithmetic_mean_d", "source_species_arithmetic_mean_d")])
    for comp in COMPARATORS:
        own_for_comp = mapping([r for r in own_family_rows if r["comparator"] == comp],
                               lambda r: (r["species"], r["category"]), "independent_species_families:" + comp)
        compare_fields("family_contrasts_and_colony_signs:" + comp, own_for_comp, main_families,
                       [("gain", "mean_gain_" + comp), ("overlap_gain", "mean_overlap_gain_" + comp),
                        ("probability_offset", "mean_probability_offset_" + comp),
                        ("n_positive_colonies", "n_colonies_positive_" + comp),
                        ("n_negative_colonies", "n_colonies_negative_" + comp),
                        ("n_neutral_colonies", "n_colonies_neutral_" + comp)])

    own_top = mapping(load("independent", "independent_primary_top10.tsv"),
                      lambda r: (r["species"], r["comparator"], r["category"]), "independent_top10")
    main_top = mapping(load("main", "primary_top10_species_contributors.tsv"),
                       lambda r: (r["species"], r["comparator"], r["category"]), "main_top10")
    compare_fields("all_40_top10_ranks_gains_directions_and_shares", own_top, main_top,
                   [("rank_abs_gain", "absolute_gain_rank"), ("gain", "mean_gain"),
                    ("overlap_gain", "mean_overlap_gain"), ("probability_offset", "mean_probability_offset"),
                    ("positive_share", "positive_share"), ("negative_share", "negative_share"),
                    ("primary_direction", "gain_sign"), ("overlap_direction", "overlap_sign")], allow_nan=True)

    own_rank = mapping(load("independent", "independent_primary_shared_rank.tsv"), lambda r: r["category"], "independent_shared_rank")
    main_rank = mapping(load("main", "display_ranking.tsv"), lambda r: r["category"], "main_shared_rank")
    compare_fields("shared_352_category_ranking_score", own_rank, main_rank,
                   [("mean_absolute_species_gain", "mean_absolute_gain_across_species")])
    own_selected = [r["category"] for r in sorted(own_rank.values(), key=lambda r: int(r["shared_rank"]))
                    if r["selected_for_figure"] == "True"]
    main_selected = [r["category"] for r in sorted(main_rank.values(), key=lambda r: int(r["rank"]))
                    if r["selected_for_display"] == "True"]
    exact("ordered_shared_top8_categories", own_selected, main_selected)
    exact("complete_shared_rank_order", [r["category"] for r in sorted(own_rank.values(), key=lambda r: int(r["shared_rank"]))],
          [r["category"] for r in sorted(main_rank.values(), key=lambda r: int(r["rank"]))])

    own_fig = mapping(load("independent", "independent_primary_figure_rows.tsv"),
                      lambda r: (r["species"], r["category"]), "independent_display")
    main_fig = mapping(load("main", "display_top8_other.tsv"),
                       lambda r: (r["species"], r["category"]), "main_display")
    compare_fields("all_18_display_rows_and_other_aggregation", own_fig, main_fig,
                   [("display_position", "display_order"), ("gain", "mean_gain"),
                    ("overlap_gain", "mean_overlap_gain"), ("probability_offset", "mean_probability_offset"),
                    ("n_categories_merged", "n_categories")])

    own_unseen = mapping(load("independent", "independent_primary_unseen.tsv"),
                         lambda r: (r["aggregation"], r["group"], r["subset"]), "independent_unseen")
    subset_map = {"all_training_unseen": "unseen_in_selected_training",
                  "absent_from_hartke_dictionary": "absent_from_full_source_dictionary"}
    main_unseen_rows = [r for r in load("main", "unseen_category_summary.tsv") if r["support_group"] in subset_map]
    main_unseen = mapping(main_unseen_rows,
                          lambda r: (r["aggregation"], main_group(r), subset_map[r["support_group"]]), "main_unseen")
    unseen_fields = [("n_categories", "n_categories"), ("target_mean_mass", "mean_d")]
    unseen_fields += [("absolute_loss_" + m, "mean_loss_" + m) for m in MODELS]
    unseen_fields += [("predicted_mass_" + m, "mean_p_" + m) for m in MODELS]
    unseen_fields += [("gain_" + c, "mean_gain_" + c) for c in COMPARATORS]
    compare_fields("all_primary_unseen_mass_absolute_losses_zero_gains", own_unseen, main_unseen, unseen_fields)

    own_scores = mapping(load("independent", "independent_primary_scores.tsv"),
                         lambda r: (r["species"], r["colony"], r["date"], r["model"]), "independent_scores")
    main_scores = mapping(load("main", "context_score_reconstruction.tsv"),
                          lambda r: (r["species"], r["colony"], r["date"], r["model"]), "main_scores")
    compare_fields("all_300_score_reconstructions", own_scores, main_scores,
                   [("saved_H2", "saved_H2"), ("reconstructed_H2", "reconstructed_H2")])

    record_path = args.main / "execution_record.json"
    main_record = json.loads(record_path.read_text())
    exact("main_same_frozen_commit", main_record["protocol_commit"], independent_receipt["protocol_commit"])
    exact("main_same_frozen_config", main_record["config_sha256"], independent_receipt["config_sha256"])
    exact("main_same_frozen_protocol", main_record["protocol_sha256"], independent_receipt["protocol_sha256"])
    main_self_receipt_path = args.main / "validation_receipt.json"
    main_self_receipt = json.loads(main_self_receipt_path.read_text())
    for p in [record_path, main_self_receipt_path]:
        input_hashes["main/" + p.name] = {"bytes": p.stat().st_size, "sha256": digest(p)}

    (args.independent / "comparison_checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    receipt = {
        "stage": "DSEL6", "status": "PASS", "scope": "independent primary only",
        "protocol_commit": independent_receipt["protocol_commit"],
        "started_utc": started, "completed_utc": datetime.now(timezone.utc).isoformat(),
        "independent_execution_receipt_sha256": digest(independent_receipt_path),
        "independent_executed_code_sha256": independent_receipt["executed_code_sha256"],
        "comparison_executed_code_sha256": digest(Path(__file__)),
        "main_executed_code_sha256_from_receipt": main_record["executed_code_sha256"],
        "main_diagnostic_code_read_or_imported": False,
        "main_outputs_read_only_after_independent_outputs_saved": True,
        "new_models_fits_tests_tuning": False,
        "n_checks": len(checks), "n_failed_checks": sum(not c["passed"] for c in checks),
        "maximum_primary_comparison_abs_difference": max(c["max_abs_difference"] or 0 for c in checks),
        "absolute_tolerance": TOL,
        "comparison_input_hashes": input_hashes,
        "check_log_sha256": digest(args.independent / "comparison_checks.json"),
        "independent_primary_coverage": {
            "target_contexts": 75, "source_contexts": 20, "categories": 352,
            "loss_cells": 105600, "gain_cells": 52800, "scores": 300,
            "group_category_rows": 3872, "budgets": 22,
            "species_top10_rows": 40, "shared_ranking_categories": 352, "figure_rows": 18},
        "main_self_check_separate_scope": {k: main_self_receipt.get(k)
            for k in ["status", "scope", "absolute_tolerance", "n_checks", "maximum_abs_error"]},
        "independently_reimplemented_sensitivity_settings": False,
        "interpretation": "This PASS verifies primary numerical accounting and fixed presentation rules, not a causal mechanism or a new predictive validation."
    }
    (args.independent / "independent_comparison_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: receipt[k] for k in ["status", "scope", "n_checks", "n_failed_checks",
        "maximum_primary_comparison_abs_difference", "comparison_executed_code_sha256", "independent_primary_coverage"]}, indent=2))


if __name__ == "__main__":
    main()
