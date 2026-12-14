#!/usr/bin/env python3
"""DSEL4 frozen retrospective diet-only conspecific transfer; no resource fits."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd

PROTOCOL_COMMIT = "0e9e45c0e23088cf298ab9b3046ce1706d1953fa"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def save_table(path, rows):
    (rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)).to_csv(path, sep="\t", index=False)


def close(vector):
    x = np.asarray(vector, dtype=float)
    assert np.all(np.isfinite(x)) and np.all(x >= 0) and x.sum() > 0
    return x / x.sum()


def smooth(p, epsilon):
    return (1.0 - epsilon) * p + epsilon / len(p)


def loss(observed, prediction):
    assert np.all(prediction >= 0) and abs(prediction.sum() - 1.0) < 1e-12
    h2 = float(1.0 - np.sqrt(observed * prediction).sum())
    assert -1e-12 <= h2 <= 1.0 + 1e-12
    return h2, float(0.5 * np.abs(observed - prediction).sum())


def load_sources(source, config):
    paths = {"guano_MT_comm_matrix.csv": source / "extracted/guano_MT_comm_matrix.csv",
             "community_matrix_metadata.csv": source / "extracted/community_matrix_metadata.csv",
             "taxonomy_crosswalk.tsv": source / "taxonomy_crosswalk.tsv"}
    hashes = {name: sha256(path) for name, path in paths.items()}
    assert hashes == config["input_sha256"], "Source hash mismatch"
    matrix = pd.read_csv(paths["guano_MT_comm_matrix.csv"], index_col=0)
    metadata = pd.read_csv(paths["community_matrix_metadata.csv"]).set_index("Sample_ID")
    taxonomy = pd.read_csv(paths["taxonomy_crosswalk.tsv"], sep="\t", keep_default_na=False)
    assert matrix.index.is_unique and metadata.index.is_unique and taxonomy.Species_Name.is_unique
    assert list(matrix.index) == list(metadata.index)
    assert set(matrix.columns) == set(taxonomy.Species_Name)
    assert set(np.unique(matrix.to_numpy())).issubset({0, 1})
    taxonomy = taxonomy.set_index("Species_Name").loc[matrix.columns].reset_index()
    guano_meta = metadata.loc[metadata.Type.eq("Guano")].copy()
    guano_meta["Sampling_round"] = guano_meta.Sampling_round.astype(int)
    assert set(guano_meta.Colony) == set(config["colonies"])
    guano_matrix = matrix.loc[guano_meta.index].to_numpy(dtype=float)
    assert len(guano_meta) == 233 and int(guano_meta.Guano_Type.eq("EP").sum()) == 213
    return guano_meta, guano_matrix, taxonomy, hashes, len(matrix)


def build_profiles(name, spec, config, meta, matrix, tax, records):
    retained = ~tax.Family.isin(spec["exclude_families"]) & ~tax.Species_Name.isin(spec["exclude_taxa"])
    keys = tax.Class + "|" + tax.Order
    if spec["taxonomic_level"] == "family":
        keys = keys + "|" + tax.Family.where(tax.Family.ne(""), "UNASSIGNED")
    keys = keys.loc[retained]
    counts = pd.DataFrame(matrix[:, retained.to_numpy()], index=meta.index, columns=keys.to_list()).T.groupby(level=0, sort=True).sum().T
    categories = list(counts.columns)
    assert len(categories) == (34 if spec["taxonomic_level"] == "order" else (333 if spec["exclude_families"] else 335))
    raw_total = pd.Series(matrix.sum(axis=1), index=meta.index)
    kept_total = counts.sum(axis=1)
    for sample_id, row in meta.iterrows():
        records["coverage"].append({"setting": name, "Sample_ID": sample_id, "colony": row.Colony,
            "round": int(row.Sampling_round), "guano_type": row.Guano_Type, "raw_detections": int(raw_total[sample_id]),
            "retained_detections": int(kept_total[sample_id]), "excluded_detections": int(raw_total[sample_id] - kept_total[sample_id]),
            "retained_fraction": float(kept_total[sample_id] / raw_total[sample_id]) if raw_total[sample_id] else 0.0})
    kept_tax = tax.loc[retained].copy()
    kept_tax["category"] = keys.to_numpy()
    for category, g in kept_tax.groupby("category", sort=True):
        records["categories"].append({"setting": name, "category": category,
                                      "source_taxon_count": len(g), "source_taxa": ";".join(g.Species_Name)})
    profiles, support = {}, {}
    for (colony, round_id), group in meta.groupby(["Colony", "Sampling_round"], sort=True):
        round_id = int(round_id)
        positive = kept_total.loc[group.index].gt(0)
        ep = group.Guano_Type.eq("EP") & positive
        selected = group.Guano_Type.isin(spec["guano_types"]) & positive
        in_window = round_id in config["common_rounds"]
        eligible = in_window and int(ep.sum()) >= config["minimum_positive_EP"] and bool(selected.any())
        reason = "" if eligible else ("outside_common_round_window" if not in_window else "insufficient_positive_EP_or_selected_samples")
        sample_ids = group.index[selected].tolist() if eligible else []
        row = {"setting": name, "colony": colony, "species": config["species"][colony], "round": round_id,
               "source_guano_samples": len(group), "positive_EP_samples": int(ep.sum()),
               "selected_guano_samples": len(sample_ids), "selected_SP_samples": int(group.loc[sample_ids].Guano_Type.eq("SP").sum()),
               "in_common_window": in_window, "eligible": eligible, "reason": reason,
               "sample_ids": ";".join(sample_ids),
               "raw_selected_detections": int(raw_total.loc[sample_ids].sum()),
               "retained_selected_detections": int(kept_total.loc[sample_ids].sum())}
        records["support"].append(row)
        support[(colony, round_id)] = row
        for sample_id, sample in group.iterrows():
            included = sample_id in sample_ids
            exclusion = "" if included else (reason or ("guano_type_not_selected" if sample.Guano_Type not in spec["guano_types"] else "zero_retained_taxa"))
            records["samples"].append({"setting": name, "Sample_ID": sample_id, "colony": colony, "species": config["species"][colony],
                "round": round_id, "guano_type": sample.Guano_Type, "positive_retained_taxa": bool(positive[sample_id]),
                "included": included, "exclusion_reason": exclusion})
        if not eligible:
            continue
        sample_vectors = counts.loc[sample_ids].to_numpy(dtype=float)
        if spec["sample_aggregation"] == "close_then_average":
            sample_vectors = sample_vectors / sample_vectors.sum(axis=1, keepdims=True)
        preclosure = sample_vectors.mean(axis=0)
        d = close(preclosure)
        profiles[(colony, round_id)] = d
        for category, value, avg in zip(categories, d, preclosure):
            records["profiles"].append({"setting": name, "colony": colony, "species": config["species"][colony],
                "round": round_id, "category": category, "d": float(value), "profile_preclosure_value": float(avg)})
    return categories, profiles, support, int(retained.sum())


def evaluate_setting(name, spec, config, categories, profiles, support, records):
    colonies, models = config["colonies"], config["models"]
    targets = 0
    for target in colonies:
        for test_round in config["test_rounds"]:
            fold = f"{target}_r{test_round}"
            past = [r for r in config["common_rounds"] if r < test_round]
            if spec["split"] == "fixed_3_5":
                past = [3, 4, 5]
            assert all(r < test_round for r in past)
            missing = [(c, r) for c in colonies for r in past if (c, r) not in profiles]
            reason = ""
            if (target, test_round) not in profiles:
                reason = "target_context_ineligible"
            elif missing or len(past) < config["minimum_shared_past_rounds"]:
                reason = "required_shared_historical_context_missing"
            if reason:
                records["skipped"].append({"setting": name, "fold": fold, "colony": target, "test_round": test_round,
                                           "reason": reason, "missing_required_history": json.dumps(missing)})
                continue
            targets += 1
            records["folds"].append({"setting": name, "fold": fold, "colony": target, "species": config["species"][target],
                "test_round": test_round, "training_rounds": ";".join(map(str, past)), "n_shared_past_rounds": len(past),
                "n_target_samples": support[(target, test_round)]["selected_guano_samples"],
                "target_sample_ids": support[(target, test_round)]["sample_ids"]})
            v = {c: np.mean([np.sqrt(profiles[(c, r)]) for r in past], axis=0) for c in colonies}
            for donor in colonies:
                for category, value in zip(categories, v[donor]):
                    records["centroids"].append({"setting": name, "fold": fold, "colony": target, "test_round": test_round,
                         "donor_colony": donor, "category": category, "mean_sqrt_diet": float(value)})
            same = config["conspecific_donor"][target]
            assert same != target and config["species"][same] == config["species"][target]
            donors = {"SELF": [target], "SAME": [same],
                      "OTHER": [c for c in colonies if config["species"][c] != config["species"][target]],
                      "SPECIES_POOL": [target, same], "GLOBAL_POOL": colonies, "LAST": [target], "U": []}
            assert len(donors["OTHER"]) == 2
            prediction = {}
            for model in models:
                used_rounds = [past[-1]] if model == "LAST" else (past if model != "U" else [])
                used_donors = donors[model]
                records["donors"].append({"setting": name, "fold": fold, "colony": target, "species": config["species"][target],
                    "test_round": test_round, "model": model, "donor_colonies": ";".join(used_donors),
                    "donor_species": ";".join(config["species"][c] for c in used_donors),
                    "training_rounds": ";".join(map(str, used_rounds)), "n_donor_colonies": len(used_donors),
                    "n_training_contexts": len(used_donors) * len(used_rounds),
                    "n_training_samples": sum(support[(c, r)]["selected_guano_samples"] for c in used_donors for r in used_rounds)})
                for donor in used_donors:
                    for round_id in used_rounds:
                        records["membership"].append({"setting": name, "fold": fold, "colony": target,
                            "test_round": test_round, "model": model, "donor_colony": donor,
                            "donor_species": config["species"][donor], "source_round": round_id,
                            "donor_weight": 1.0 / len(used_donors), "round_weight": 1.0 / len(used_rounds),
                            "combined_weight": 1.0 / (len(used_donors) * len(used_rounds)),
                            "source_sample_ids": support[(donor, round_id)]["sample_ids"]})
                if model == "U":
                    p = np.full(len(categories), 1.0 / len(categories))
                elif model == "LAST":
                    p = smooth(profiles[(target, past[-1])], spec["epsilon"])
                else:
                    mean_sqrt = np.mean([v[c] for c in used_donors], axis=0)
                    p = smooth(close(mean_sqrt ** 2), spec["epsilon"])
                prediction[model] = p
                h2, tv = loss(profiles[(target, test_round)], p)
                records["scores"].append({"setting": name, "fold": fold, "colony": target, "species": config["species"][target],
                    "test_round": test_round, "model": model, "H2": h2, "TV": tv})
            for i, category in enumerate(categories):
                row = {"setting": name, "fold": fold, "colony": target, "species": config["species"][target],
                       "test_round": test_round, "category": category, "d_observed": float(profiles[(target, test_round)][i])}
                row.update({"p_" + model: float(prediction[model][i]) for model in models})
                records["predictions"].append(row)
    return targets


def summarize(scores, config):
    keys = ["setting", "colony", "species", "model"]
    colony = scores.groupby(keys, as_index=False)[["H2", "TV"]].mean()
    colony = colony.merge(scores.groupby(keys, as_index=False).test_round.nunique().rename(columns={"test_round": "n_test_contexts"}), on=keys)
    species = colony.groupby(["setting", "species", "model"], as_index=False)[["H2", "TV"]].mean()
    species = species.merge(colony.groupby(["setting", "species", "model"], as_index=False).colony.nunique().rename(columns={"colony": "n_colonies"}))
    overall = colony.groupby(["setting", "model"], as_index=False)[["H2", "TV"]].mean()
    n = colony.groupby(["setting", "model"], as_index=False).agg(n_colonies=("colony", "nunique"), n_test_contexts=("n_test_contexts", "sum"))
    overall = overall.merge(n, on=["setting", "model"])
    comparisons, gates = [], []
    for setting, settingscores in scores.groupby("setting", sort=False):
        sums = overall[overall.setting.eq(setting)].set_index("model")
        cs = colony[colony.setting.eq(setting)].set_index(["colony", "model"])
        ss = species[species.setting.eq(setting)].set_index(["species", "model"])
        for model, comparator in permutations(config["models"], 2):
            row = {"setting": setting, "model": model, "comparator": comparator,
                   "is_primary_contrast": [model, comparator] in config["primary_contrasts"],
                   "n_colonies": int(sums.loc[model, "n_colonies"]), "n_test_contexts": int(sums.loc[model, "n_test_contexts"])}
            for metric in ["H2", "TV"]:
                a, b = float(sums.loc[model, metric]), float(sums.loc[comparator, metric])
                cg = cs.xs(comparator, level="model")[metric] - cs.xs(model, level="model")[metric]
                sg = ss.xs(comparator, level="model")[metric] - ss.xs(model, level="model")[metric]
                fg = settingscores.pivot(index=["colony", "test_round"], columns="model", values=metric)
                row.update({metric + "_model": a, metric + "_comparator": b, metric + "_gain": b - a,
                            metric + "_error_reduction_percent": 100 * (b - a) / b,
                            metric + "_colony_wins": int((cg > 0).sum()), metric + "_species_pair_wins": int((sg > 0).sum()),
                            metric + "_context_wins": int((fg[model] < fg[comparator]).sum()),
                            metric + "_minimum_colony_gain": float(cg.min()), metric + "_maximum_colony_gain": float(cg.max())})
            comparisons.append(row)
            if row["is_primary_contrast"]:
                gates.append({"setting": setting, "model": model, "comparator": comparator,
                              "broad_descriptive_gate_passed": bool(row["H2_gain"] > 0 and row["H2_colony_wins"] == 4 and row["H2_species_pair_wins"] == 2),
                              "overall_H2_gain": row["H2_gain"], "colony_wins": row["H2_colony_wins"],
                              "species_pair_wins": row["H2_species_pair_wins"], "retrospective_not_inferential": True})
    return colony, species, overall, pd.DataFrame(comparisons), gates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("config.json"))
    parser.add_argument("--protocol", type=Path, default=Path(__file__).with_name("PROTOCOL.md"))
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    assert config["use_resource_measurements"] is False and config["claim_independent_confirmation"] is False
    args.output.mkdir(parents=True, exist_ok=True)
    meta, matrix, tax, hashes, source_rows = load_sources(args.source, config)
    records = {k: [] for k in ["coverage", "categories", "support", "samples", "profiles", "skipped", "folds", "centroids", "donors", "membership", "scores", "predictions"]}
    settings = {"primary": dict(config["primary"])}
    settings.update({s["name"]: {**config["primary"], **s["changes"]} for s in config["sensitivities"]})
    setting_support = []
    for name, spec in settings.items():
        categories, profiles, support, n_taxa = build_profiles(name, spec, config, meta, matrix, tax, records)
        targets = evaluate_setting(name, spec, config, categories, profiles, support, records)
        eligible = [r for r in support.values() if r["eligible"]]
        row = {"setting": name, "n_source_taxa_retained": n_taxa, "n_categories": len(categories),
               "n_common_contexts": len(profiles), "n_common_selected_samples": sum(r["selected_guano_samples"] for r in eligible),
               "n_common_positive_EP": sum(r["positive_EP_samples"] for r in eligible), "n_scored_contexts": targets,
               "n_target_selected_samples": sum(support[(c, t)]["selected_guano_samples"] for c in config["colonies"] for t in config["test_rounds"] if (c, t) in profiles)}
        setting_support.append(row)
        if name == "primary":
            assert (len(profiles), row["n_common_selected_samples"], targets) == (20, 185, 8)
    scores = pd.DataFrame(records["scores"])
    membership = pd.DataFrame(records["membership"])
    assert membership.source_round.lt(membership.test_round).all()
    assert np.max(np.abs(membership.groupby(["setting", "fold", "model"]).combined_weight.sum() - 1.0)) < 1e-12
    assert scores.groupby(["setting", "fold"]).model.nunique().eq(len(config["models"])).all()
    colony, species, overall, comparisons, gates = summarize(scores, config)
    output_names = {"coverage": "coverage.tsv", "categories": "category_dictionary.tsv", "support": "context_support.tsv",
                    "samples": "sample_membership.tsv", "profiles": "context_profiles.tsv", "skipped": "skipped_folds.tsv",
                    "folds": "folds.tsv", "centroids": "fold_donor_centroids.tsv.gz", "donors": "model_donors.tsv",
                    "membership": "fold_membership.tsv", "predictions": "predictions.tsv"}
    for key, filename in output_names.items():
        if key == "skipped" and not records[key]:
            save_table(args.output / filename, pd.DataFrame(columns=["setting", "fold", "colony", "test_round", "reason", "missing_required_history"]))
        else:
            save_table(args.output / filename, records[key])
    for filename, table in [("scores.tsv", scores), ("colony_scores.tsv", colony), ("species_scores.tsv", species),
                            ("summary_scores.tsv", overall), ("comparisons.tsv", comparisons),
                            ("setting_support.tsv", setting_support), ("source_taxonomy.tsv", tax)]:
        save_table(args.output / filename, table)
    env = {"executed_utc": datetime.now(timezone.utc).isoformat(), "python": sys.version, "platform": platform.platform(),
           "numpy": np.__version__, "pandas": pd.__version__, "argv": sys.argv,
           "executed_code_sha256": sha256(__file__), "protocol_sha256": sha256(args.protocol),
           "config_sha256": sha256(args.config), "protocol_commit": PROTOCOL_COMMIT}
    receipt = {"input_sha256": hashes, "input_file_hashes_verified": True, "source_samples": source_rows,
               "source_taxa": len(tax), "guano_samples": len(meta), "EP_samples": int(meta.Guano_Type.eq("EP").sum()),
               "guano_colony_rounds": int(meta.groupby(["Colony", "Sampling_round"]).ngroups),
               "no_resources_used_or_imputed": True, "raw_sequences_reprocessed": False,
               "whole_original_archive_checksum_reverified": False}
    primary_comparisons = comparisons[(comparisons.setting == "primary") & comparisons.is_primary_contrast].to_dict("records")
    result = {"stage": "DSEL4", "status": "COMPLETED_RETROSPECTIVE_COMPARISON", "analysis_date_jst": config["analysis_date_jst"],
              "protocol_commit": PROTOCOL_COMMIT, "executed_code_sha256": env["executed_code_sha256"],
              "input_sha256": hashes, "primary_support": setting_support[0],
              "primary_summary": overall[overall.setting == "primary"].set_index("model")[["H2", "TV"]].to_dict("index"),
              "primary_contrasts": primary_comparisons, "descriptive_gates": gates,
              "n_settings": len(settings), "n_scored_context_settings": len(records["folds"]),
              "n_context_model_scores": len(scores), "n_prediction_category_rows": len(records["predictions"]),
              "n_training_memberships": len(membership), "n_skipped_folds": len(records["skipped"]),
              "interpretation_limits": ["Retrospective new comparison after DSEL3 score exposure; not independent confirmation.",
                 "Four colonies, two species-pairs and two late rounds; shared seasonal history and donor reuse.",
                 "Guano pellets are not identified bats; detections are not biomass or necessarily direct ingestion.",
                 "Local history, species-associated transfer, geographic habitat and measurement differences remain observational.",
                 "WI has no resource measurements and none were fabricated; prior paired analyses are unchanged.",
                 "No direct join to BatVerticalDB v12 and no vertical mechanism test."]}
    for filename, value in [("settings.json", settings), ("config_executed.json", config), ("environment.json", env),
                            ("source_receipt.json", receipt), ("result.json", result)]:
        dump_json(args.output / filename, value)
    print(overall[overall.setting == "primary"].to_string(index=False))
    print(json.dumps({"primary_contrasts": primary_comparisons, "primary_support": setting_support[0],
                      "executed_code_sha256": env["executed_code_sha256"]}, indent=2))


if __name__ == "__main__":
    main()
