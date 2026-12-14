#!/usr/bin/env python3
"""Independent DSEL6 primary accounting, using only frozen DSEL5 outputs.

Written without reading/importing the main DSEL6 implementation or diagnostics.
This script does not fit a prediction, change an endpoint, or run an inferential
test. It verifies a complete additive representation of saved primary losses.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import platform
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


FROZEN_COMMIT = "51c520abc19e7ca01365a724dcaeda8c46caa473"
CONFIG_SHA256 = "902e5122e9f205421a7c69d3d4486d77be1fcd2d35c5c3e14d2de555f0d223e2"
PROTOCOL_SHA256 = "57d70dc48473902ddf219fc8e7ab7d0fad48dcd9ba0278d279c76e7325edc493"
MODELS = ("MATCHED", "POOL", "SWAPPED", "U")
COMPARATORS = ("POOL", "SWAPPED")
TOL = 1e-12


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_primary(path: Path) -> list[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t")
                if row.get("setting") == "primary"]


def write_table(path: Path, rows: list[dict]) -> None:
    assert rows, path
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--specification", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = datetime.now(timezone.utc).isoformat()
    args.output.mkdir(parents=True, exist_ok=True)

    checks = []

    def exact(name, actual, expected) -> None:
        passed = actual == expected
        checks.append({"check": name, "kind": "exact", "n_values": 1,
                       "max_abs_difference": 0.0 if passed else None,
                       "passed": bool(passed)})
        if not passed:
            raise AssertionError(f"{name}: actual={actual!r}, expected={expected!r}")

    def close(name, actual, expected) -> float:
        a, b = np.broadcast_arrays(np.asarray(actual, dtype=float),
                                   np.asarray(expected, dtype=float))
        difference = float(np.max(np.abs(a - b))) if a.size else 0.0
        passed = bool(np.isfinite(a).all() and np.isfinite(b).all()
                      and difference <= TOL)
        checks.append({"check": name, "kind": "absolute_tolerance",
                       "n_values": int(a.size), "max_abs_difference": difference,
                       "passed": passed})
        if not passed:
            raise AssertionError(f"{name}: max abs difference {difference} > {TOL}")
        return difference

    config_path = args.specification / "config.json"
    protocol_path = args.specification / "PROTOCOL.md"
    exact("frozen_config_sha256", digest(config_path), CONFIG_SHA256)
    exact("frozen_protocol_sha256", digest(protocol_path), PROTOCOL_SHA256)
    config = json.loads(config_path.read_text())
    exact("fixed_absolute_tolerance", config["absolute_tolerance"], TOL)
    exact("independent_scope_primary", config["independent_review_scope"], "primary only")
    exact("no_fitting_authorized", config["fitting_or_tuning_permitted"], False)
    exact("input_file_count", len(config["inputs"]), 13)
    input_receipts = {}
    for name, expected in config["inputs"].items():
        path = args.input / name
        observed = {"bytes": path.stat().st_size, "sha256": digest(path)}
        exact("input_identity:" + name, observed, expected)
        input_receipts[name] = observed

    table_names = ["category_dictionary.tsv", "target_context_support.tsv",
                   "source_context_support.tsv", "target_profiles.tsv.gz",
                   "source_profiles.tsv.gz", "predictions.tsv", "scores.tsv",
                   "colony_scores.tsv", "species_scores.tsv",
                   "summary_scores.tsv", "comparisons.tsv"]
    tables = {name: read_primary(args.input / name) for name in table_names}
    dictionary = {r["category"]: r for r in tables["category_dictionary.tsv"]}
    categories = sorted(dictionary)
    K = len(categories)
    category_index = {key: k for k, key in enumerate(categories)}
    exact("unique_category_dictionary", len(dictionary), len(tables["category_dictionary.tsv"]))
    exact("primary_category_count", K, 352)

    def context_key(row):
        return (row["species"], row["colony"], row["date"])

    contexts = sorted(tables["target_context_support.tsv"], key=context_key)
    context_index = {context_key(row): i for i, row in enumerate(contexts)}
    N = len(contexts)
    exact("primary_context_count", N, 75)
    exact("unique_context_membership", len(context_index), N)
    exact("unique_context_ids", len({r["context_id"] for r in contexts}), N)
    species = sorted({r["species"] for r in contexts})
    species_index = {name: s for s, name in enumerate(species)}
    colonies = sorted({r["colony"] for r in contexts})
    exact("species", species, ["Plecotus auritus", "Plecotus austriacus"])
    exact("colony_count", len(colonies), 7)
    species_of_colony = {}
    for row in contexts:
        old = species_of_colony.setdefault(row["colony"], row["species"])
        exact("colony_species_consistency:" + row["context_id"], row["species"], old)
    n_dates = Counter(row["colony"] for row in contexts)
    n_colonies = Counter(species_of_colony.values())
    weights = np.array([float(r["target_weight"]) for r in contexts])
    equal_colony_weights = np.array([float(r["equal_colony_descriptive_weight"])
                                     for r in contexts])
    formula_weights = np.array([1 / (2 * n_colonies[r["species"]] * n_dates[r["colony"]])
                                for r in contexts])
    formula_equal_colony = np.array([1 / (7 * n_dates[r["colony"]]) for r in contexts])
    close("species_balanced_weight_formula", weights, formula_weights)
    close("equal_colony_weight_formula", equal_colony_weights, formula_equal_colony)
    close("overall_target_weights_sum", weights.sum(), 1)
    close("overall_equal_colony_weights_sum", equal_colony_weights.sum(), 1)

    D = np.full((N, K), np.nan)
    for row in tables["target_profiles.tsv.gz"]:
        i, k = context_index[context_key(row)], category_index[row["category"]]
        assert np.isnan(D[i, k]), ("duplicate target profile", row)
        D[i, k] = float(row["d"])
    exact("target_profile_complete_finite", bool(np.isfinite(D).all()), True)
    exact("target_profile_nonnegative", bool((D >= 0).all()), True)
    close("target_profile_closure", D.sum(axis=1), np.ones(N))

    Pspecies = np.full((2, len(MODELS), K), np.nan)
    for row in tables["predictions.tsv"]:
        s = species_index[row["target_species"]]
        m, k = MODELS.index(row["model"]), category_index[row["category"]]
        assert np.isnan(Pspecies[s, m, k]), ("duplicate prediction", row)
        Pspecies[s, m, k] = float(row["predicted"])
    exact("saved_prediction_complete_finite", bool(np.isfinite(Pspecies).all()), True)
    exact("saved_prediction_nonnegative", bool((Pspecies >= 0).all()), True)
    close("saved_prediction_closure", Pspecies.sum(axis=2), np.ones((2, 4)))
    close("swapped_predictions_exchange_roles", Pspecies[:, 2], Pspecies[::-1, 0])
    close("pool_prediction_species_invariant", Pspecies[0, 1], Pspecies[1, 1])
    P = Pspecies[[species_index[r["species"]] for r in contexts], :, :]

    # Primary allocations are computed for each complete context before averaging.
    sqrt_d, sqrt_p = np.sqrt(D), np.sqrt(P)
    loss = 0.5 * (sqrt_d[:, None, :] - sqrt_p) ** 2
    gain = loss[:, [1, 2], :] - loss[:, [0], :]
    overlap = sqrt_d[:, None, :] * (sqrt_p[:, [0], :] - sqrt_p[:, [1, 2], :])
    offset = 0.5 * (P[:, [1, 2], :] - P[:, [0], :])
    totals = loss.sum(axis=2)
    close("context_loss_equals_hellinger_overlap", totals,
          1 - np.sum(sqrt_d[:, None, :] * sqrt_p, axis=2))
    close("context_gain_overlap_offset_identity", gain, overlap + offset)
    close("context_probability_offset_total_zero", offset.sum(axis=2), 0)
    close("context_gain_sum", gain.sum(axis=2), totals[:, [1, 2]] - totals[:, [0]])
    close("context_overlap_sum", overlap.sum(axis=2), gain.sum(axis=2))
    exact("primary_loss_cells", loss.size, 105600)
    exact("primary_gain_cells", gain.size, 52800)

    original_scores = np.full((N, len(MODELS)), np.nan)
    original_score_by_key = {}
    for row in tables["scores.tsv"]:
        key = context_key(row)
        i, m = context_index[key], MODELS.index(row["model"])
        assert np.isnan(original_scores[i, m]), ("duplicate saved score", row)
        original_scores[i, m] = float(row["H2"])
        original_score_by_key[(key, row["model"])] = row
        for field in ["context_id", "season", "dataset", "n_samples", "sample_ids"]:
            exact("score_member:" + row["context_id"] + ":" + row["model"] + ":" + field,
                  row[field], contexts[i][field])
        close("score_weight:" + row["context_id"] + ":" + row["model"],
              [float(row["target_weight"]), float(row["equal_colony_descriptive_weight"])],
              [weights[i], equal_colony_weights[i]])
    exact("saved_primary_score_count", len(tables["scores.tsv"]), 300)
    close("recover_all_300_saved_primary_H2", totals, original_scores)
    close("recover_all_150_context_contrasts", gain.sum(axis=2),
          original_scores[:, [1, 2]] - original_scores[:, [0]])

    source_support = [r for r in tables["source_context_support.tsv"] if r["eligible"] == "True"]
    source_support.sort(key=lambda r: (r["species"], r["colony"], int(r["round"])))
    source_index = {(r["species"], r["colony"], r["round"]): j
                    for j, r in enumerate(source_support)}
    exact("eligible_source_context_count", len(source_support), 20)
    exact("eligible_source_contexts_unique", len(source_index), 20)
    source_D = np.full((20, K), np.nan)
    for row in tables["source_profiles.tsv.gz"]:
        j = source_index[(row["species"], row["colony"], row["round"])]
        k = category_index[row["category"]]
        assert np.isnan(source_D[j, k]), ("duplicate source profile", row)
        source_D[j, k] = float(row["d"])
    exact("source_profile_complete_finite", bool(np.isfinite(source_D).all()), True)
    exact("source_profile_nonnegative", bool((source_D >= 0).all()), True)
    close("source_profile_closure", source_D.sum(axis=1), 1)
    exact("source_positive_EP_count", sum(int(r["n_positive_EP"]) for r in source_support), 185)
    source_mean = {}
    source_membership_rows = []
    for sp in species:
        sc = sorted({r["colony"] for r in source_support if r["species"] == sp})
        colony_means = []
        for co in sc:
            idx = [j for j, r in enumerate(source_support) if r["colony"] == co]
            exact("source_rounds:" + co, sorted(int(source_support[j]["round"]) for j in idx),
                  [3, 4, 5, 6, 7])
            colony_means.append(source_D[idx].mean(axis=0))
            for j in idx:
                source_membership_rows.append({**source_support[j],
                    "descriptive_within_species_weight": 1 / (len(sc) * len(idx))})
        source_mean[sp] = np.stack(colony_means).mean(axis=0)
        close("source_arithmetic_composition_closure:" + sp, source_mean[sp].sum(), 1)
    unseen = np.max(source_D, axis=0) == 0
    dictionary_unseen = np.array([dictionary[c]["unseen_in_source_training"] == "True" for c in categories])
    absent_dictionary = np.array([int(dictionary[c]["n_hartke_dictionary_labels"]) == 0 for c in categories])
    exact("source_training_unseen_dictionary_agrees", unseen.tolist(), dictionary_unseen.tolist())
    exact("source_dictionary_absence_flags_agree", absent_dictionary.tolist(),
          [dictionary[c]["absent_from_hartke_dictionary"] == "True" for c in categories])
    exact("dictionary_absent_implies_training_unseen", bool(np.all(unseen[absent_dictionary])), True)
    learned_unseen = Pspecies[:, :3, :][:, :, unseen]
    close("unseen_learned_probabilities_identical", learned_unseen,
          np.full_like(learned_unseen, Pspecies[0, 0, np.flatnonzero(unseen)[0]]))
    close("unseen_context_gains_zero", gain[:, :, unseen], 0)
    close("unseen_context_overlap_gains_zero", overlap[:, :, unseen], 0)
    close("context_unseen_target_mass", D[:, unseen].sum(axis=1),
          [float(r["mass_unseen_in_source_training"]) for r in contexts])
    close("context_dictionary_absent_target_mass", D[:, absent_dictionary].sum(axis=1),
          [float(r["mass_absent_from_source_dictionary"]) for r in contexts])

    # Conditional means renormalize original global weights within each group.
    groups = []
    for co in colonies:
        idx = np.array([i for i, r in enumerate(contexts) if r["colony"] == co])
        groups.append(("colony", co, species_of_colony[co], idx, weights[idx] / weights[idx].sum()))
    for sp in species:
        idx = np.array([i for i, r in enumerate(contexts) if r["species"] == sp])
        groups.append(("species", sp, sp, idx, weights[idx] / weights[idx].sum()))
    groups.append(("overall_species_balanced", "ALL", "ALL", np.arange(N), weights / weights.sum()))
    groups.append(("overall_equal_colony", "ALL", "ALL", np.arange(N),
                   equal_colony_weights / equal_colony_weights.sum()))
    aggregate_values = {}
    aggregate_rows, budget_rows, group_weight_rows = [], [], []
    saved_aggregates = {
        ("colony", r["colony"], r["model"]): float(r["H2"])
        for r in tables["colony_scores.tsv"]}
    saved_aggregates.update({("species", r["species"], r["model"]): float(r["H2"])
                            for r in tables["species_scores.tsv"]})
    saved_aggregates.update({("overall_species_balanced", "ALL", r["model"]): float(r["H2"])
                            for r in tables["summary_scores.tsv"]})
    for aggregation, group, sp, idx, w in groups:
        close("group_weight_closure:" + aggregation + ":" + group, w.sum(), 1)
        mean_d = np.einsum("i,ik->k", w, D[idx])
        mean_p = np.einsum("i,imk->mk", w, P[idx])
        mean_loss = np.einsum("i,imk->mk", w, loss[idx])
        mean_gain = np.einsum("i,ick->ck", w, gain[idx])
        mean_overlap = np.einsum("i,ick->ck", w, overlap[idx])
        mean_offset = np.einsum("i,ick->ck", w, offset[idx])
        weighted_scores = np.einsum("i,im->m", w, original_scores[idx])
        close("group_saved_score_recovery:" + aggregation + ":" + group,
              mean_loss.sum(axis=1), weighted_scores)
        close("group_gain_sum:" + aggregation + ":" + group,
              mean_gain.sum(axis=1), weighted_scores[[1, 2]] - weighted_scores[[0]])
        close("group_overlap_identity:" + aggregation + ":" + group,
              mean_gain, mean_overlap + mean_offset)
        close("group_offset_sum:" + aggregation + ":" + group, mean_offset.sum(axis=1), 0)
        close("group_unseen_zero:" + aggregation + ":" + group, mean_gain[:, unseen], 0)
        for m, model in enumerate(MODELS):
            saved_key = (aggregation, group, model)
            if saved_key in saved_aggregates:
                close("saved_aggregate:" + ":".join(saved_key),
                      mean_loss[m].sum(), saved_aggregates[saved_key])
        budgets = []
        for j, comp in enumerate(COMPARATORS):
            G = mean_gain[j]
            positive = float(np.maximum(G, 0).sum())
            negative = float(np.maximum(-G, 0).sum())
            net = float(G.sum())
            close("budget_identity:" + aggregation + ":" + group + ":" + comp,
                  net, positive - negative)
            b = {"setting": "primary", "aggregation": aggregation, "group": group,
                 "species": sp, "comparator": comp, "net_gain": net,
                 "positive_budget": positive, "negative_budget": negative,
                 "absolute_budget": positive + negative,
                 "n_contexts": len(idx), "n_categories": K,
                 "positive_share_denominator": positive,
                 "negative_share_denominator": negative}
            budget_rows.append(b)
            budgets.append(b)
        for k, category in enumerate(categories):
            row = {"setting": "primary", "aggregation": aggregation, "group": group,
                   "species": sp, "category": category, "mean_d": float(mean_d[k]),
                   "unseen_in_source_training": bool(unseen[k]),
                   "absent_from_source_dictionary": bool(absent_dictionary[k])}
            for m, model in enumerate(MODELS):
                row["mean_p_" + model] = float(mean_p[m, k])
                row["mean_loss_" + model] = float(mean_loss[m, k])
            for j, comp in enumerate(COMPARATORS):
                row["mean_gain_" + comp] = float(mean_gain[j, k])
                row["mean_overlap_gain_" + comp] = float(mean_overlap[j, k])
                row["mean_probability_offset_" + comp] = float(mean_offset[j, k])
                positive, negative = budgets[j]["positive_budget"], budgets[j]["negative_budget"]
                row["positive_share_" + comp] = max(float(mean_gain[j, k]), 0) / positive if positive > 0 else float("nan")
                row["negative_share_" + comp] = max(float(-mean_gain[j, k]), 0) / negative if negative > 0 else float("nan")
            aggregate_rows.append(row)
        for i, wi in zip(idx, w):
            group_weight_rows.append({"setting": "primary", "aggregation": aggregation,
                "group": group, "context_id": contexts[i]["context_id"],
                "colony": contexts[i]["colony"], "species": contexts[i]["species"],
                "date": contexts[i]["date"], "conditional_weight": float(wi)})
        aggregate_values[(aggregation, group)] = {
            "d": mean_d, "p": mean_p, "loss": mean_loss, "gain": mean_gain,
            "overlap": mean_overlap, "offset": mean_offset, "budgets": budgets}

    overall = aggregate_values[("overall_species_balanced", "ALL")]
    close("swapped_species_balanced_category_offset_cancels", overall["offset"][1], 0)
    close("swapped_species_balanced_allocations_identical", overall["gain"][1], overall["overlap"][1])
    for row in tables["comparisons.tsv"]:
        j = COMPARATORS.index(row["comparator"])
        close("saved_primary_overall_contrast:" + row["comparator"],
              overall["gain"][j].sum(), float(row["H2_gain"]))

    # Context outputs preserve exact saved memberships, weights and probabilities.
    context_rows = []
    for i, member in enumerate(contexts):
        for k, category in enumerate(categories):
            row = {"setting": "primary", "context_id": member["context_id"],
                   "species": member["species"], "colony": member["colony"],
                   "date": member["date"], "category": category, "d": float(D[i, k]),
                   "target_weight": float(weights[i]),
                   "equal_colony_descriptive_weight": float(equal_colony_weights[i])}
            for m, model in enumerate(MODELS):
                row["p_" + model] = float(P[i, m, k])
                row["loss_" + model] = float(loss[i, m, k])
            for j, comp in enumerate(COMPARATORS):
                row["gain_" + comp] = float(gain[i, j, k])
                row["overlap_gain_" + comp] = float(overlap[i, j, k])
                row["probability_offset_" + comp] = float(offset[i, j, k])
            context_rows.append(row)

    score_rows = []
    for i, member in enumerate(contexts):
        for m, model in enumerate(MODELS):
            score_rows.append({"setting": "primary", "context_id": member["context_id"],
                "species": member["species"], "colony": member["colony"],
                "date": member["date"], "model": model,
                "saved_H2": float(original_scores[i, m]),
                "reconstructed_H2": float(totals[i, m]),
                "difference": float(totals[i, m] - original_scores[i, m]),
                "target_weight": float(weights[i]),
                "equal_colony_descriptive_weight": float(equal_colony_weights[i])})

    # Descriptive source arithmetic means are not fitted centroid predictions.
    species_family_rows, top10_rows = [], []
    for sp in species:
        agg = aggregate_values[("species", sp)]
        target_cols = sorted(co for co in colonies if species_of_colony[co] == sp)
        close("target_arithmetic_hierarchical_mean:" + sp, agg["d"],
              np.stack([aggregate_values[("colony", co)]["d"] for co in target_cols]).mean(axis=0))
        for j, comp in enumerate(COMPARATORS):
            order = sorted(range(K), key=lambda k: (-abs(float(agg["gain"][j, k])), categories[k]))
            rank = {k: r + 1 for r, k in enumerate(order)}
            colony_gains = np.stack([aggregate_values[("colony", co)]["gain"][j] for co in target_cols])
            positive_counts = (colony_gains > TOL).sum(axis=0)
            negative_counts = (colony_gains < -TOL).sum(axis=0)
            neutral_counts = (np.abs(colony_gains) <= TOL).sum(axis=0)
            exact("colony_sign_partition:" + sp + ":" + comp,
                  (positive_counts + negative_counts + neutral_counts).tolist(),
                  [len(target_cols)] * K)
            for k, category in enumerate(categories):
                row = {"setting": "primary", "species": sp, "comparator": comp,
                       "category": category, "rank_abs_gain": rank[k],
                       "source_arithmetic_mean_d": float(source_mean[sp][k]),
                       "target_arithmetic_mean_d": float(agg["d"][k]),
                       "gain": float(agg["gain"][j, k]),
                       "overlap_gain": float(agg["overlap"][j, k]),
                       "probability_offset": float(agg["offset"][j, k]),
                       "n_positive_colonies": int(positive_counts[k]),
                       "n_negative_colonies": int(negative_counts[k]),
                       "n_neutral_colonies": int(neutral_counts[k]),
                       "n_colonies": len(target_cols),
                       "unseen_in_source_training": bool(unseen[k]),
                       "absent_from_source_dictionary": bool(absent_dictionary[k])}
                for m, model in enumerate(MODELS):
                    row["predicted_" + model] = float(Pspecies[species_index[sp], m, k])
                    row["mean_loss_" + model] = float(agg["loss"][m, k])
                b = agg["budgets"][j]
                row["positive_share"] = max(row["gain"], 0) / b["positive_budget"] if b["positive_budget"] > 0 else float("nan")
                row["negative_share"] = max(-row["gain"], 0) / b["negative_budget"] if b["negative_budget"] > 0 else float("nan")
                def sign(value):
                    return 1 if value > TOL else (-1 if value < -TOL else 0)
                row["primary_direction"] = sign(row["gain"])
                row["overlap_direction"] = sign(row["overlap_gain"])
                row["direction_agrees"] = row["primary_direction"] == row["overlap_direction"]
                species_family_rows.append(row)
                if rank[k] <= 10:
                    top10_rows.append(row.copy())
    top10_rows.sort(key=lambda r: (r["species"], r["comparator"], r["rank_abs_gain"]))

    shared_importance = np.mean(np.stack([np.abs(aggregate_values[("species", sp)]["gain"][0])
                                          for sp in species]), axis=0)
    shared_order = sorted(range(K), key=lambda k: (-float(shared_importance[k]), categories[k]))
    shared_top8 = shared_order[:8]
    remaining = shared_order[8:]
    shared_rank_rows = [{"setting": "primary", "comparator": "POOL", "category": categories[k],
                         "shared_rank": r + 1, "mean_absolute_species_gain": float(shared_importance[k]),
                         "selected_for_figure": r < 8}
                        for r, k in enumerate(shared_order)]
    figure_rows = []
    for sp in species:
        agg = aggregate_values[("species", sp)]
        for position, k in enumerate(shared_top8):
            figure_rows.append({"setting": "primary", "species": sp, "comparator": "POOL",
                "display_position": position + 1, "category": categories[k],
                "gain": float(agg["gain"][0, k]),
                "overlap_gain": float(agg["overlap"][0, k]),
                "probability_offset": float(agg["offset"][0, k]),
                "n_categories_merged": 1})
        figure_rows.append({"setting": "primary", "species": sp, "comparator": "POOL",
            "display_position": 9, "category": "All other categories",
            "gain": float(agg["gain"][0, remaining].sum()),
            "overlap_gain": float(agg["overlap"][0, remaining].sum()),
            "probability_offset": float(agg["offset"][0, remaining].sum()),
            "n_categories_merged": len(remaining)})
        close("figure_rows_recover_species_contrast:" + sp,
              sum(r["gain"] for r in figure_rows if r["species"] == sp), agg["gain"][0].sum())

    unseen_rows = []
    for (aggregation, group), agg in aggregate_values.items():
        for subset, mask in [("unseen_in_selected_training", unseen),
                             ("absent_from_full_source_dictionary", absent_dictionary)]:
            row = {"setting": "primary", "aggregation": aggregation, "group": group,
                   "subset": subset, "n_categories": int(mask.sum()),
                   "target_mean_mass": float(agg["d"][mask].sum())}
            for m, model in enumerate(MODELS):
                row["absolute_loss_" + model] = float(agg["loss"][m, mask].sum())
                row["predicted_mass_" + model] = float(agg["p"][m, mask].sum())
            for j, comp in enumerate(COMPARATORS):
                row["gain_" + comp] = float(agg["gain"][j, mask].sum())
            unseen_rows.append(row)

    output_tables = {
        "independent_primary_context_contributions.tsv.gz": context_rows,
        "independent_primary_scores.tsv": score_rows,
        "independent_primary_category_aggregates.tsv.gz": aggregate_rows,
        "independent_primary_budgets.tsv": budget_rows,
        "independent_primary_target_membership.tsv": contexts,
        "independent_primary_source_membership.tsv": source_membership_rows,
        "independent_primary_group_weights.tsv": group_weight_rows,
        "independent_primary_species_family.tsv.gz": species_family_rows,
        "independent_primary_top10.tsv": top10_rows,
        "independent_primary_shared_rank.tsv": shared_rank_rows,
        "independent_primary_figure_rows.tsv": figure_rows,
        "independent_primary_unseen.tsv": unseen_rows,
    }
    for name, rows in output_tables.items():
        write_table(args.output / name, rows)
    (args.output / "independent_checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    outputs = {p.name: {"bytes": p.stat().st_size, "sha256": digest(p)}
               for p in sorted(args.output.iterdir())
               if p.name in output_tables or p.name == "independent_checks.json"}
    report = {
        "stage": "DSEL6", "review": "independent primary reconstruction",
        "status": "PASS", "scope": "primary only; no independent sensitivity reconstruction",
        "protocol_commit": FROZEN_COMMIT, "source_result_commit": config["source_result_commit"],
        "protocol_sha256": digest(protocol_path), "config_sha256": digest(config_path),
        "executed_code_sha256": digest(Path(__file__)),
        "started_utc": started, "completed_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version.split()[0], "numpy": np.__version__, "platform": platform.platform(),
        "main_dsel6_code_read_or_imported": False,
        "main_dsel6_numeric_outputs_read_before_this_execution": False,
        "new_models_fits_tests_tuning": False,
        "n_input_files_verified": len(input_receipts), "inputs": input_receipts,
        "n_checks": len(checks), "n_failed_checks": sum(not c["passed"] for c in checks),
        "maximum_identity_or_saved_value_difference": max(c["max_abs_difference"] or 0 for c in checks),
        "counts": {"target_contexts": N, "source_contexts": len(source_support),
                   "source_positive_EP": 185, "categories": K, "models": 4,
                   "loss_cells": int(loss.size), "contrast_gain_cells": int(gain.size),
                   "saved_scores_recovered": 300, "aggregate_groups": len(groups),
                   "aggregate_category_rows": len(aggregate_rows), "budgets": len(budget_rows)},
        "shared_top8": [categories[k] for k in shared_top8],
        "outputs": outputs,
        "interpretation_limit": "Numerical accounting of saved losses, not new predictive or biological evidence."
    }
    (args.output / "independent_execution_receipt.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ["status", "scope", "executed_code_sha256", "n_checks",
                                            "n_failed_checks", "maximum_identity_or_saved_value_difference", "counts"]}, indent=2))


if __name__ == "__main__":
    main()
