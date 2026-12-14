#!/usr/bin/env python3
"""Execute the pre-score frozen DSEL3 protocol on deposited binary detections.

The label universe is fixed from the full source taxonomy. All fits use earlier
eligible rounds only. Contemporaneous traps are observed predictors, not data
available before the held interval. No optimization or outcome-driven filtering.
"""
from __future__ import annotations

import argparse
import copy
from datetime import datetime, timezone
import hashlib
import json
import platform
from pathlib import Path
import sys

import numpy as np
import pandas as pd


PROTOCOL_COMMIT = "6485af0fb5e4190126170d02c3a152dee4b4dade"
BAT_SPECIES = {"BE": "Plecotus austriacus", "FL": "Plecotus austriacus", "NP": "Plecotus auritus"}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, data) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def write_tsv(path: Path, rows, columns=None) -> pd.DataFrame:
    frame = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows, columns=columns)
    frame.to_csv(path, sep="\t", index=False, float_format="%.17g")
    return frame


def close(v: np.ndarray) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    assert np.isfinite(v).all() and (v >= 0).all()
    total = float(v.sum())
    assert total > 0, "Cannot close a zero vector; missing effort is not zero catch."
    return v / total


def smooth(v: np.ndarray, epsilon: float) -> np.ndarray:
    assert abs(float(v.sum()) - 1.0) < 1e-10
    return (1.0 - epsilon) * v + epsilon / len(v)


def softmax(v: np.ndarray) -> np.ndarray:
    return close(np.exp(v - float(v.max())))


def ids(meta: pd.DataFrame, indices) -> str:
    return ";".join(meta.iloc[list(indices)]["Sample_ID"].tolist())


def raw_taxonomy_keys(tax: pd.DataFrame, level: str) -> list[str]:
    columns = ["Class", "Order"] + (["Family"] if level == "family" else [])
    records = tax[columns].copy()
    if level == "family":
        records["Family"] = records["Family"].replace("", "UNASSIGNED")
    return records.agg("|".join, axis=1).tolist()


def category_data(x: np.ndarray, tax: pd.DataFrame, setting: dict) -> dict:
    keep = (~tax["Family"].isin(setting["exclude_families"])) & (~tax["Species_Name"].isin(setting["exclude_taxa"]))
    subset = tax.loc[keep].copy()
    taxon_keys = raw_taxonomy_keys(subset, setting["taxonomic_level"])
    categories = sorted(set(taxon_keys))
    lookup = {key: k for k, key in enumerate(categories)}
    counts = np.zeros((len(x), len(categories)), dtype=float)
    for source_col, key in zip(np.flatnonzero(keep.to_numpy()), taxon_keys):
        counts[:, lookup[key]] += x[:, source_col]
    assert np.array_equal(counts.sum(axis=1), x[:, keep.to_numpy()].sum(axis=1))
    return {"keep": keep.to_numpy(), "categories": categories, "counts": counts,
            "retained_total": counts.sum(axis=1), "retained_taxa": len(subset),
            "taxon_keys": taxon_keys}


def build_contexts(meta: pd.DataFrame, data: dict, setting: dict, config: dict, setting_name: str) -> dict:
    counts, total = data["counts"], data["retained_total"]
    vectors = counts.copy()
    positive = total > 0
    if setting["sample_aggregation"] == "close_then_average":
        vectors[positive] /= total[positive, None]
    else:
        assert setting["sample_aggregation"] == "mean_counts_then_close"
    bins = list(config["night_bins"])
    if setting["night_bins"] == "five":
        bins.remove("04-06")
    else:
        assert setting["night_bins"] == "six"
    contexts, support, effort, site_profiles, profiles, members = {}, [], [], [], [], []
    guano_used, resource_used = set(), set()
    positive_site_members, paired_resource_candidates = set(), set()

    for colony in config["colonies"]:
        for sampling_round in config["rounds"]:
            is_context = (meta["Colony"] == colony) & (meta["Sampling_round"] == sampling_round)
            guano = meta.index[is_context & (meta["Type"] == "Guano")].tolist()
            ep_positive = [i for i in guano if meta.at[i, "Guano_Type"] == "EP" and positive[i]]
            chosen_guano = [i for i in guano if meta.at[i, "Guano_Type"] in setting["guano_types"] and positive[i]]
            traps = meta.index[is_context & (meta["Type"] == "Malaise")].tolist()
            sites = sorted(set(meta.iloc[traps]["Site"]))
            site_vectors, site_indices = {}, {}
            for site in sites:
                si = [i for i in traps if meta.at[i, "Site"] == site and meta.at[i, "Time"] in bins]
                paired_resource_candidates.update(si)
                present_bins = set(meta.iloc[si]["Time"])
                missing_bins = [b for b in bins if b not in present_bins]
                zero_samples = [i for i in si if not positive[i]]
                complete = not missing_bins and not zero_samples
                reason = "" if complete else ";".join((["missing_bins=" + ",".join(missing_bins)] if missing_bins else []) + (["nonpositive_retained_bottle"] if zero_samples else []))
                effort.append({"setting": setting_name, "colony": colony, "round": sampling_round,
                               "site": site, "required_bins": ";".join(bins), "selected_bottles": len(si),
                               "missing_bins": ";".join(missing_bins), "zero_bottles": len(zero_samples),
                               "complete": complete, "reason": reason, "sample_ids": ids(meta, si)})
                if not complete:
                    continue
                per_bin = [vectors[[i for i in si if meta.at[i, "Time"] == b]].mean(axis=0) for b in bins]
                v = np.mean(per_bin, axis=0)
                assert v.sum() > 0
                site_vectors[site], site_indices[site] = v, si
                positive_site_members.update(si)
                vc = close(v)
                for k, category in enumerate(data["categories"]):
                    site_profiles.append({"setting": setting_name, "colony": colony, "round": sampling_round,
                                          "site": site, "category": category,
                                          "mean_sample_value": float(v[k]), "closed_site_profile": float(vc[k])})
            reasons = []
            if len(ep_positive) < config["minimum_positive_EP"]:
                reasons.append("fewer_than_5_positive_EP")
            if not chosen_guano:
                reasons.append("no_positive_selected_guano")
            if not site_vectors:
                reasons.append("no_complete_positive_trap_site")
            eligible = not reasons
            all_site_indices = sorted(i for site in site_indices for i in site_indices[site])
            support.append({"setting": setting_name, "colony": colony, "round": sampling_round,
                            "bat_species": BAT_SPECIES[colony], "n_EP_positive": len(ep_positive),
                            "n_guano_selected_positive": len(chosen_guano), "n_guano_raw": len(guano),
                            "n_guano_SP_selected": sum(meta.at[i, "Guano_Type"] == "SP" for i in chosen_guano),
                            "n_complete_sites": len(site_vectors), "complete_sites": ";".join(sorted(site_vectors)),
                            "n_selected_trap_bottles": len(all_site_indices), "eligible": eligible,
                            "reason": ";".join(reasons), "guano_sample_ids": ids(meta, chosen_guano),
                            "resource_sample_ids": ids(meta, all_site_indices),
                            "retained_guano_detections": int(total[chosen_guano].sum()),
                            "retained_resource_detections": int(total[all_site_indices].sum())})
            if not eligible:
                continue
            diet_mean = vectors[chosen_guano].mean(axis=0)
            resource_mean = np.mean(list(site_vectors.values()), axis=0)
            d, a = close(diet_mean), close(resource_mean)
            context = {"d": d, "a": a, "diet_mean": diet_mean, "resource_mean": resource_mean,
                       "sites": site_vectors, "site_indices": site_indices, "guano_indices": chosen_guano,
                       "resource_indices": all_site_indices}
            contexts[(colony, sampling_round)] = context
            guano_used.update(chosen_guano)
            resource_used.update(all_site_indices)
            for k, category in enumerate(data["categories"]):
                profiles.append({"setting": setting_name, "colony": colony, "round": sampling_round,
                                 "category": category, "d": float(d[k]), "a": float(a[k]),
                                 "diet_sample_mean": float(diet_mean[k]),
                                 "equal_site_bin_resource_mean": float(resource_mean[k])})
    for i, row in meta.iterrows():
        if row["Colony"] not in config["colonies"]:
            reason = "unpaired_colony"
        elif row["Sampling_round"] not in config["rounds"]:
            reason = "outside_processed_round_scope"
        elif row["Type"] == "Guano" and row["Guano_Type"] not in setting["guano_types"]:
            reason = "guano_type_excluded"
        elif not positive[i]:
            reason = "zero_retained_taxa"
        elif row["Type"] == "Malaise" and row["Time"] not in bins:
            reason = "clock_bin_not_selected"
        elif row["Type"] == "Malaise" and i not in positive_site_members:
            reason = "incomplete_or_nonpositive_trap_site_round"
        elif i not in guano_used and i not in resource_used:
            reason = "context_failed_pairing_support"
        else:
            reason = "included"
        members.append({"setting": setting_name, **row.to_dict(), "retained_taxon_detections": int(total[i]),
                        "used_diet": i in guano_used, "used_resource": i in resource_used, "reason": reason})
    return {"contexts": contexts, "support": support, "effort": effort, "site_profiles": site_profiles,
            "profiles": profiles, "members": members, "bins": bins}


def fold_resource(context: dict, common_sites: list[str] | None) -> tuple[np.ndarray, list[int], list[str]]:
    sites = sorted(context["sites"]) if common_sites is None else common_sites
    assert sites and set(sites).issubset(context["sites"])
    a = close(np.mean([context["sites"][site] for site in sites], axis=0))
    sample_indices = sorted(i for site in sites for i in context["site_indices"][site])
    return a, sample_indices, sites


def score_setting(setting_name: str, setting: dict, config: dict, data: dict, context_data: dict, meta: pd.DataFrame) -> dict:
    contexts, categories = context_data["contexts"], data["categories"]
    folds, skipped, memberships, fit_parameters, predictions, scores, training_profiles = [], [], [], [], [], [], []
    epsilon, k_count = setting["epsilon"], len(categories)
    for colony in config["colonies"]:
        for target in config["test_rounds"]:
            fold = f"{colony}_r{target}"
            base = {"setting": setting_name, "fold": fold, "colony": colony, "test_round": target}
            if (colony, target) not in contexts:
                skipped.append({**base, "reason": "target_context_not_eligible", "candidate_training_rounds": ""})
                continue
            train_rounds = sorted(r for c, r in contexts if c == colony and r < target and
                                  (setting["split"] == "rolling" or r in [2, 3, 4]))
            if len(train_rounds) < config["minimum_past_rounds"]:
                skipped.append({**base, "reason": "fewer_than_3_prior_paired_rounds",
                                "candidate_training_rounds": ";".join(map(str, train_rounds))})
                continue
            common_sites = None
            if setting["site_policy"] == "fold_intersection":
                intersections = [set(contexts[(colony, r)]["sites"]) for r in train_rounds + [target]]
                common_sites = sorted(set.intersection(*intersections))
                if not common_sites:
                    skipped.append({**base, "reason": "empty_site_intersection_across_unchanged_train_and_test_rounds",
                                    "candidate_training_rounds": ";".join(map(str, train_rounds))})
                    continue
            else:
                assert setting["site_policy"] == "available_complete"
            other_rounds = {}
            for other in config["colonies"]:
                if other == colony:
                    continue
                rs = sorted(r for c, r in contexts if c == other and r < target and
                            (setting["split"] == "rolling" or r in [2, 3, 4]))
                if len(rs) >= config["minimum_past_rounds"]:
                    other_rounds[other] = rs
            if len(other_rounds) != 2:
                skipped.append({**base, "reason": "P_requires_two_other_colonies_with_at_least_3_prior_rounds",
                                "candidate_training_rounds": ";".join(map(str, train_rounds))})
                continue
            assert max(train_rounds) < target and all(max(rs) < target for rs in other_rounds.values())
            test_context = contexts[(colony, target)]
            a_test, test_resource_indices, test_sites = fold_resource(test_context, common_sites)
            train_d = np.array([contexts[(colony, r)]["d"] for r in train_rounds])
            train_a = []
            for r in train_rounds:
                context = contexts[(colony, r)]
                av, resource_indices, sites = fold_resource(context, common_sites)
                train_a.append(av)
                memberships.append({**base, "role": "same_colony_paired_training", "source_colony": colony,
                                    "source_round": r, "weight": 1 / len(train_rounds),
                                    "sites": ";".join(sites), "guano_sample_ids": ids(meta, context["guano_indices"]),
                                    "resource_sample_ids": ids(meta, resource_indices)})
                for k, category in enumerate(categories):
                    training_profiles.append({**base, "train_round": r, "category": category,
                                              "d_train": float(context["d"][k]), "a_train": float(av[k])})
            train_a = np.array(train_a)
            other_sqrt_means = []
            for other, rs in sorted(other_rounds.items()):
                other_sqrt_means.append(np.sqrt([contexts[(other, r)]["d"] for r in rs]).mean(axis=0))
                for r in rs:
                    context = contexts[(other, r)]
                    memberships.append({**base, "role": "P_other_colony_diet_training", "source_colony": other,
                                        "source_round": r, "weight": 1 / (len(other_rounds) * len(rs)),
                                        "sites": "", "guano_sample_ids": ids(meta, context["guano_indices"]),
                                        "resource_sample_ids": ""})
            a_pred = smooth(a_test, epsilon)
            d_mean, a_mean = train_d.mean(axis=0), train_a.mean(axis=0)
            d_pred = smooth(d_mean, epsilon)
            g = np.mean(np.log((1 - epsilon) * train_d + epsilon / k_count)
                        - np.log((1 - epsilon) * train_a + epsilon / k_count), axis=0)
            pred = {
                "U": np.full(k_count, 1 / k_count),
                "A": a_pred,
                "D": d_pred,
                "H": smooth(close(np.sqrt(train_d).mean(axis=0) ** 2), epsilon),
                "L": smooth(train_d[-1], epsilon),
                "M": 0.5 * a_pred + 0.5 * d_pred,
                "S": softmax(np.log(a_pred) + g),
                "S0": softmax(np.log(smooth(a_mean, epsilon)) + g),
                "P": smooth(close(np.mean(other_sqrt_means, axis=0) ** 2), epsilon),
            }
            truth = test_context["d"]
            assert set(pred) == set(config["models"])
            assert abs(truth.sum() - 1) < 1e-12 and (truth >= 0).all()
            for model, pv in pred.items():
                assert np.isfinite(pv).all() and (pv > 0).all() and abs(pv.sum() - 1) < 1e-12
                h2 = 1 - float(np.sqrt(truth * pv).sum())
                assert -1e-12 <= h2 <= 1 + 1e-12
                h2 = max(0.0, min(1.0, h2))
                tv = 0.5 * float(np.abs(truth - pv).sum())
                scores.append({**base, "model": model, "H2": h2, "TV": tv, "n_categories": k_count,
                               "n_training_rounds": len(train_rounds), "n_test_guano": len(test_context["guano_indices"]),
                               "n_test_sites": len(test_sites), "n_test_resource_bottles": len(test_resource_indices)})
            for k, category in enumerate(categories):
                fit_parameters.append({**base, "category": category, "log_weight_g": float(g[k]),
                                       "training_diet_mean": float(d_mean[k]), "training_resource_mean": float(a_mean[k])})
                predictions.append({**base, "category": category, "d_observed": float(truth[k]),
                                    "a_current_unsmoothed": float(a_test[k]), **{f"p_{m}": float(pred[m][k]) for m in config["models"]}})
            folds.append({**base, "n_training_rounds": len(train_rounds), "training_rounds": ";".join(map(str, train_rounds)),
                          "common_sites": "" if common_sites is None else ";".join(common_sites),
                          "test_sites": ";".join(test_sites), "other_colony_rounds_json": json.dumps(other_rounds, sort_keys=True),
                          "test_guano_sample_ids": ids(meta, test_context["guano_indices"]),
                          "test_resource_sample_ids": ids(meta, test_resource_indices),
                          "n_categories": k_count, "epsilon": epsilon})
    return {"folds": folds, "skipped": skipped, "memberships": memberships, "fit_parameters": fit_parameters,
            "predictions": predictions, "scores": scores, "training_profiles": training_profiles}


def make_summaries(score_rows, config):
    scores = pd.DataFrame(score_rows)
    colony = scores.groupby(["setting", "colony", "model"], sort=True).agg(
        H2=("H2", "mean"), TV=("TV", "mean"), n_test_contexts=("test_round", "nunique")
    ).reset_index()
    summaries, leave_one, comparisons = [], [], []
    for setting in scores.setting.unique():
        sc = scores[scores.setting == setting]
        cc = colony[colony.setting == setting]
        colonies = sorted(cc.colony.unique())
        n_contexts = sc[["colony", "test_round"]].drop_duplicates().shape[0]
        aggregate = {}
        for model in config["models"]:
            model_colonies = cc[cc.model == model].set_index("colony")
            assert set(model_colonies.index) == set(colonies)
            aggregate[model] = {"H2": float(model_colonies.H2.mean()), "TV": float(model_colonies.TV.mean())}
            summaries.append({"setting": setting, "model": model, **aggregate[model], "n_colonies": len(colonies),
                              "n_test_contexts": n_contexts, "n_categories": int(sc.n_categories.iloc[0])})
            for omitted in colonies:
                remaining = model_colonies.drop(index=omitted)
                leave_one.append({"setting": setting, "model": model, "omitted_colony": omitted,
                                  "H2": float(remaining.H2.mean()), "TV": float(remaining.TV.mean()),
                                  "n_remaining_colonies": len(remaining), "n_remaining_contexts": int(remaining.n_test_contexts.sum())})
        for model in config["models"]:
            for comparator in config["models"]:
                if model == comparator:
                    continue
                co = cc[cc.model == comparator].set_index("colony")
                mo = cc[cc.model == model].set_index("colony")
                assert co.index.equals(mo.index)
                so = sc[sc.model == comparator].set_index(["colony", "test_round"])
                sm = sc[sc.model == model].set_index(["colony", "test_round"])
                assert so.index.equals(sm.index)
                row = {"setting": setting, "model": model, "comparator": comparator,
                       "n_colonies": len(colonies), "n_test_contexts": n_contexts}
                for loss in ["H2", "TV"]:
                    gains = co[loss] - mo[loss]
                    gain = aggregate[comparator][loss] - aggregate[model][loss]
                    denominator = aggregate[comparator][loss]
                    locos = [float(gains.drop(index=omitted).mean()) for omitted in colonies]
                    row.update({f"{loss}_model": aggregate[model][loss], f"{loss}_comparator": denominator,
                                f"{loss}_gain": gain, f"{loss}_error_reduction_percent": 100 * gain / denominator if denominator else None,
                                f"{loss}_colony_wins": int((gains > 0).sum()), f"{loss}_context_wins": int(((so[loss] - sm[loss]) > 0).sum()),
                                f"{loss}_min_leave_one_colony_gain": min(locos), f"{loss}_max_leave_one_colony_gain": max(locos)})
                comparisons.append(row)
    return scores, colony, pd.DataFrame(summaries), pd.DataFrame(leave_one), pd.DataFrame(comparisons)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="paired_guano/admission directory")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("config.json"))
    parser.add_argument("--protocol", type=Path, default=Path(__file__).with_name("PROTOCOL.md"))
    args = parser.parse_args()
    if (args.output / "result.json").exists():
        raise RuntimeError("An existing completed run will not be overwritten; use another output directory.")
    args.output.mkdir(parents=True, exist_ok=True)
    config = json.loads(args.config.read_text())
    assert config["no_score_computed_at_freeze"] is True
    paths = {
        "guano_MT_comm_matrix.csv": args.source / "extracted" / "guano_MT_comm_matrix.csv",
        "community_matrix_metadata.csv": args.source / "extracted" / "community_matrix_metadata.csv",
        "taxonomy_crosswalk.tsv": args.source / "taxonomy_crosswalk.tsv",
    }
    hashes = {name: sha256(path) for name, path in paths.items()}
    assert hashes == config["input_sha256"], (hashes, config["input_sha256"])
    frame = pd.read_csv(paths["guano_MT_comm_matrix.csv"], index_col=0)
    meta = pd.read_csv(paths["community_matrix_metadata.csv"], keep_default_na=False)
    taxonomy = pd.read_csv(paths["taxonomy_crosswalk.tsv"], sep="\t", keep_default_na=False)
    assert meta.Sample_ID.is_unique and frame.index.is_unique and taxonomy.Species_Name.is_unique
    assert frame.index.tolist() == meta.Sample_ID.tolist()
    assert set(frame.columns) == set(taxonomy.Species_Name)
    taxonomy = taxonomy.set_index("Species_Name", drop=False).loc[frame.columns].reset_index(drop=True)
    x = frame.to_numpy(dtype=float)
    assert set(np.unique(x)).issubset({0, 1})
    assert x.shape == (603, 3623)
    assert (taxonomy.Phylum == "Arthropoda").all()
    assert set(meta.Sampling_round) == set(config["rounds"])
    raw_totals = x.sum(axis=1)
    source_tax = taxonomy.copy()
    source_tax["family_key"] = raw_taxonomy_keys(taxonomy, "family")
    source_tax["order_key"] = raw_taxonomy_keys(taxonomy, "order")
    source_tax["flagged_nonprey_sensitivity"] = taxonomy.Family.eq("Ischnopsyllidae") | taxonomy.Species_Name.eq("Demodex folliculorum")
    write_tsv(args.output / "source_taxonomy.tsv", source_tax)
    all_rows = {key: [] for key in ["support", "effort", "site_profiles", "profiles", "members", "folds", "skipped", "memberships", "fit_parameters", "predictions", "scores", "training_profiles"]}
    data_cache, settings, coverage, category_dictionary = {}, [], [], []
    setting_support = []
    setting_specs = [("primary", {})] + [(entry["name"], entry["changes"]) for entry in config["sensitivities"]]
    for setting_name, changes in setting_specs:
        setting = copy.deepcopy(config["primary"])
        setting.update(changes)
        assert setting["split"] in ["rolling", "fixed_2_4"]
        cache_key = json.dumps({key: setting[key] for key in ["taxonomic_level", "exclude_families", "exclude_taxa"]}, sort_keys=True)
        if cache_key not in data_cache:
            data_cache[cache_key] = category_data(x, taxonomy, setting)
        data = data_cache[cache_key]
        if setting_name == "primary":
            assert len(data["categories"]) == 335
        if setting_name == "order":
            assert len(data["categories"]) == 34
        counts_by_category = pd.Series(data["taxon_keys"]).value_counts()
        for category in data["categories"]:
            category_dictionary.append({"setting": setting_name, "category": category,
                                        "n_source_taxa": int(counts_by_category[category])})
        for i, row in meta.iterrows():
            coverage.append({"setting": setting_name, "Sample_ID": row.Sample_ID, "Type": row.Type,
                             "Colony": row.Colony, "Sampling_round": int(row.Sampling_round), "Guano_Type": row.Guano_Type,
                             "Site": row.Site, "Time": row.Time, "raw_detections": int(raw_totals[i]),
                             "retained_detections": int(data["retained_total"][i]),
                             "excluded_detections": int(raw_totals[i] - data["retained_total"][i]),
                             "retained_fraction": float(data["retained_total"][i] / raw_totals[i]) if raw_totals[i] else None})
        context_data = build_contexts(meta, data, setting, config, setting_name)
        fitting = score_setting(setting_name, setting, config, data, context_data, meta)
        for key in context_data:
            if key in all_rows:
                all_rows[key].extend(context_data[key])
        for key in fitting:
            all_rows[key].extend(fitting[key])
        eligible_support = [s for s in context_data["support"] if s["eligible"]]
        support = {"setting": setting_name, "n_source_taxa_retained": data["retained_taxa"],
                   "n_categories": len(data["categories"]), "n_paired_contexts": len(context_data["contexts"]),
                   "n_paired_guano_samples": sum(s["n_guano_selected_positive"] for s in eligible_support),
                   "n_paired_EP_samples": sum(s["n_EP_positive"] for s in eligible_support),
                   "n_paired_resource_bottles": sum(s["n_selected_trap_bottles"] for s in eligible_support),
                   "n_scored_contexts": len(fitting["folds"]), "n_skipped_targets": len(fitting["skipped"]),
                   "scored_contexts": ";".join(f["fold"] for f in fitting["folds"])}
        setting_support.append(support)
        settings.append({"name": setting_name, **setting, **support})
        print(json.dumps({"completed": setting_name, **support}), flush=True)
    scores, colony_scores, summaries, leave_one, comparisons = make_summaries(all_rows["scores"], config)
    filenames = {
        "support": "context_support.tsv", "effort": "site_effort.tsv", "site_profiles": "resource_site_profiles.tsv.gz",
        "profiles": "context_profiles.tsv", "members": "sample_membership.tsv", "folds": "folds.tsv",
        "skipped": "skipped_folds.tsv", "memberships": "fold_membership.tsv", "fit_parameters": "fitted_log_weights.tsv",
        "predictions": "predictions.tsv", "training_profiles": "fold_training_profiles.tsv.gz",
    }
    for key, filename in filenames.items():
        write_tsv(args.output / filename, all_rows[key])
    write_tsv(args.output / "scores.tsv", scores)
    write_tsv(args.output / "colony_scores.tsv", colony_scores)
    write_tsv(args.output / "summary_scores.tsv", summaries)
    write_tsv(args.output / "leave_one_colony_out.tsv", leave_one)
    write_tsv(args.output / "comparisons.tsv", comparisons)
    write_tsv(args.output / "coverage.tsv", coverage)
    write_tsv(args.output / "category_dictionary.tsv", category_dictionary)
    write_tsv(args.output / "setting_support.tsv", setting_support)
    write_json(args.output / "settings.json", settings)
    write_json(args.output / "config_executed.json", config)
    env = {"executed_utc": datetime.now(timezone.utc).isoformat(), "python": sys.version, "platform": platform.platform(),
           "numpy": np.__version__, "pandas": pd.__version__, "argv": sys.argv,
           "executed_code_sha256": sha256(Path(__file__)), "protocol_sha256": sha256(args.protocol),
           "config_sha256": sha256(args.config), "protocol_commit": PROTOCOL_COMMIT}
    write_json(args.output / "environment.json", env)
    gate_results = []
    for name, _ in setting_specs:
        rows = comparisons[(comparisons.setting == name) & (comparisons.model == "S") & comparisons.comparator.isin(config["incremental_resource_comparators"])]
        conditions = {r.comparator: bool(r.H2_gain > 0 and r.H2_colony_wins == 3) for r in rows.itertuples()}
        gate_results.append({"setting": name, "S_beats_all_prespecified_history_comparators_in_aggregate_and_all_three_colonies": all(conditions.values()) and len(conditions) == 5,
                             "conditions": conditions})
    primary_summary = summaries[summaries.setting == "primary"].set_index("model")[["H2", "TV"]].to_dict("index")
    primary_support = next(s for s in setting_support if s["setting"] == "primary")
    primary_comparisons = comparisons[(comparisons.setting == "primary") & (((comparisons.model == "S") & comparisons.comparator.isin(["A", "D", "H", "L", "M", "S0", "P"])) | ((comparisons.model.isin(["D", "H", "L"])) & (comparisons.comparator == "A")) | ((comparisons.model == "H") & (comparisons.comparator == "P")))].to_dict("records")
    result = {"stage": "DSEL3", "analysis_date_jst": config["analysis_date_jst"], "source_doi": config["source_doi"],
              "article_doi": config["article_doi"], "protocol_commit": PROTOCOL_COMMIT, "input_sha256": hashes,
              "executed_code_sha256": env["executed_code_sha256"], "source_shape": {"samples": len(meta), "taxa": len(taxonomy)},
              "primary_support": primary_support, "primary_summary": primary_summary, "primary_comparisons": primary_comparisons,
              "incremental_resource_gates": gate_results, "n_settings": len(settings), "n_scored_context_settings": len(all_rows["folds"]),
              "n_prediction_category_rows": len(all_rows["predictions"]), "n_context_model_scores": len(scores),
              "interpretation_limits": ["Three colonies and one short seasonal sequence; rounds are not independent populations.",
                                        "P. austriacus and P. auritus are segregated among colonies; species and colony confounded.",
                                        "Held diet prediction is conditional on contemporaneous traps, not a start-of-interval forecast.",
                                        "Binary taxon detections are not abundance or biomass; observed guano taxa do not prove direct ingestion.",
                                        "Existing processed matrix and fixed source taxonomy, not raw-sequence or open-vocabulary validation.",
                                        "No p-values, population confidence intervals, causal preference or universal transfer claims."]}
    write_json(args.output / "result.json", result)
    print("PRIMARY RESULTS")
    print(summaries[summaries.setting == "primary"].to_string(index=False))
    print(json.dumps({"primary_incremental_resource_gate": gate_results[0], "executed_code_sha256": env["executed_code_sha256"]}, indent=2))


if __name__ == "__main__":
    main()
