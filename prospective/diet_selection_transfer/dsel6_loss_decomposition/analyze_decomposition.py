#!/usr/bin/env python3
"""DSEL6: additive accounting of saved DSEL5 losses; no model fitting."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

FREEZE = "51c520abc19e7ca01365a724dcaeda8c46caa473"
PROTOCOL_SHA = "57d70dc48473902ddf219fc8e7ab7d0fad48dcd9ba0278d279c76e7325edc493"
CONFIG_SHA = "902e5122e9f205421a7c69d3d4486d77be1fcd2d35c5c3e14d2de555f0d223e2"
MODELS = ["MATCHED", "POOL", "SWAPPED", "U"]
COMPARATORS = ["POOL", "SWAPPED"]
CONTEXT = ["species", "colony", "date"]
FLAGS = ["unseen_in_source_training", "absent_from_hartke_dictionary"]
SPECIES = ["Plecotus auritus", "Plecotus austriacus"]
AGGKEY = ["setting", "aggregation", "species", "colony"]
TOL = 1e-12


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2,
                                    allow_nan=False) + "\n")


def write_tsv(path, frame):
    compression = {"method": "gzip", "mtime": 0} if str(path).endswith(".gz") else None
    frame.to_csv(path, sep="\t", index=False, float_format="%.17g", compression=compression)


def bool_values(series):
    converted = series.astype(str).str.lower().map({"true": True, "false": False})
    if converted.isna().any():
        raise ValueError(f"Invalid boolean values in {series.name}")
    return converted.astype(bool)


def sign(values):
    values = np.asarray(values)
    return np.where(values > TOL, 1, np.where(values < -TOL, -1, 0))


class Checks:
    def __init__(self):
        self.rows = []

    def truth(self, name, condition, n=1):
        self.rows.append({"check": name, "n_values": int(n), "max_abs_error": 0.0,
                          "passed": bool(condition)})
        if not condition:
            raise AssertionError(name)

    def close(self, name, actual, expected=0.0):
        a, b = np.asarray(actual, dtype=float), np.asarray(expected, dtype=float)
        delta = np.abs(a - b)
        maximum = float(delta.max()) if delta.size else 0.0
        passed = bool(np.isfinite(a).all() and np.isfinite(b).all() and maximum <= TOL)
        self.rows.append({"check": name, "n_values": int(delta.size),
                          "max_abs_error": maximum, "passed": passed})
        if not passed:
            raise AssertionError(f"{name}: max absolute error {maximum:.17g} > {TOL}")

    def unique(self, name, frame, keys):
        self.truth(name, not frame.duplicated(keys).any(), len(frame))


def input_receipt(folder, pins):
    records = {}
    for name, expected in pins.items():
        path = folder / name
        actual = {"sha256": digest(path), "bytes": path.stat().st_size}
        if actual != expected:
            raise AssertionError(f"Frozen input identity mismatch: {name}")
        records[name] = actual
    return records


def run(args, checks):
    here, output, inputs = Path(__file__).resolve().parent, args.output.resolve(), args.inputs.resolve()
    output.mkdir(parents=True, exist_ok=True)
    checks.truth("frozen_protocol_hash", digest(here / "PROTOCOL.md") == PROTOCOL_SHA)
    checks.truth("frozen_config_hash", digest(here / "config.json") == CONFIG_SHA)
    cfg = json.loads((here / "config.json").read_text())
    checks.truth("frozen_tolerance", cfg["absolute_tolerance"] == TOL)
    identities = input_receipt(inputs, cfg["inputs"])
    code_sha = digest(__file__)
    write_json(output / "execution_record.json", {
        "stage": "DSEL6", "protocol_commit": FREEZE, "protocol_sha256": PROTOCOL_SHA,
        "config_sha256": CONFIG_SHA, "executed_code_sha256": code_sha,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "command": sys.argv, "input_directory": str(inputs), "output_directory": str(output),
        "code_recorded_before_numeric_diagnostics": True, "new_fitting": False})
    write_json(output / "environment.json", {"python": sys.version, "executable": sys.executable,
        "platform": platform.platform(), "numpy": np.__version__, "pandas": pd.__version__})
    write_json(output / "source_receipt.json", identities)
    shutil.copyfile(here / "PROTOCOL.md", output / "PROTOCOL_executed.md")
    shutil.copyfile(here / "config.json", output / "config_executed.json")

    frames = {name: pd.read_csv(inputs / name, sep="\t", keep_default_na=False,
                               float_precision="round_trip")
              for name in cfg["inputs"] if name.endswith((".tsv", ".tsv.gz"))}
    dsel5_config = json.loads((inputs / "config_executed.json").read_text())
    dsel5_result = json.loads((inputs / "result.json").read_text())
    source, target = frames["source_profiles.tsv.gz"], frames["target_profiles.tsv.gz"]
    support, source_support = frames["target_context_support.tsv"], frames["source_context_support.tsv"]
    predictions = frames["predictions.tsv"].rename(columns={"target_species": "species"})
    dictionary, saved_scores = frames["category_dictionary.tsv"], frames["scores.tsv"]
    for flag in FLAGS:
        dictionary[flag] = bool_values(dictionary[flag])
    source_support["eligible"] = bool_values(source_support["eligible"])
    unique_specs = [("target", target, ["setting"] + CONTEXT + ["category"]),
        ("source", source, ["setting", "species", "colony", "round", "category"]),
        ("support", support, ["setting"] + CONTEXT),
        ("predictions", predictions, ["setting", "species", "model", "category"]),
        ("dictionary", dictionary, ["setting", "category"]),
        ("scores", saved_scores, ["setting"] + CONTEXT + ["model"])]
    for name, frame, keys in unique_specs:
        checks.unique(name + "_unique_keys", frame, keys)
        checks.truth(name + "_settings", set(frame.setting) == set(cfg["settings"]))
    for name, frame, keys in [("colony_scores.tsv", frames["colony_scores.tsv"],
                              ["setting", "species", "colony", "model"]),
                             ("species_scores.tsv", frames["species_scores.tsv"],
                              ["setting", "species", "model"]),
                             ("summary_scores.tsv", frames["summary_scores.tsv"], ["setting", "model"]),
                             ("comparisons.tsv", frames["comparisons.tsv"], ["setting", "comparator"])]:
        checks.unique(name + "_unique_keys", frame, keys)
    checks.unique("source_support_unique", source_support, ["setting", "species", "colony", "round"])
    checks.truth("absent_dictionary_flag", (dictionary.absent_from_hartke_dictionary ==
                                            (dictionary.n_hartke_dictionary_labels == 0)).all())
    checks.truth("absent_dictionary_implies_unseen", (~dictionary.absent_from_hartke_dictionary |
                                                      dictionary.unseen_in_source_training).all())
    all_context, all_categories, all_budgets, all_contrasts, all_unseen = [], [], [], [], []
    context_reconstruction, contrast_reconstruction, aggregate_reconstruction, dimensions = [], [], [], []
    changes = {r["name"]: r["changes"] for r in dsel5_config["sensitivities"]}

    for setting in cfg["settings"]:
        ds = dictionary[dictionary.setting == setting].sort_values("category").reset_index(drop=True)
        cats = ds.category.tolist()
        k = len(cats)
        ts = support[support.setting == setting].sort_values(CONTEXT).reset_index(drop=True)
        tp, sp = target[target.setting == setting], source[source.setting == setting]
        pp, ss = predictions[predictions.setting == setting], saved_scores[saved_scores.setting == setting]
        n = len(ts)
        idx = pd.MultiIndex.from_frame(ts[CONTEXT])
        wide = tp.pivot(index=CONTEXT, columns="category", values="d")
        checks.truth(setting + ":target_complete_keys", set(wide.index) == set(idx) and
                     set(wide.columns) == set(cats) and len(tp) == n*k)
        observed = wide.reindex(index=idx, columns=cats).to_numpy(float)
        source_index = ["species", "colony", "round"]
        source_wide = sp.pivot(index=source_index, columns="category", values="d")
        admitted = source_support[(source_support.setting == setting) & source_support.eligible]
        checks.truth(setting + ":source_complete_keys", set(source_wide.index) ==
                     set(pd.MultiIndex.from_frame(admitted[source_index])) and
                     set(source_wide.columns) == set(cats) and len(sp) == len(admitted)*k)
        source_array = source_wide.reindex(columns=cats).to_numpy(float)
        for label, array in [("target", observed), ("source", source_array)]:
            checks.truth(setting + ":" + label + "_finite_nonnegative", np.isfinite(array).all() and
                         (array >= 0).all(), array.size)
            checks.close(setting + ":" + label + "_normalization", array.sum(axis=1), 1.0)
        unseen = ds.unseen_in_source_training.to_numpy(bool)
        absent = ds.absent_from_hartke_dictionary.to_numpy(bool)
        checks.truth(setting + ":unseen_from_source_profiles", np.array_equal(unseen, ~source_array.any(axis=0)))
        checks.truth(setting + ":unseen_from_dictionary_detections", np.array_equal(unseen,
                     ds.source_training_label_detections.to_numpy() == 0))
        checks.close(setting + ":unseen_target_mass", observed[:, unseen].sum(axis=1),
                     ts.mass_unseen_in_source_training.to_numpy())
        checks.close(setting + ":absent_dictionary_target_mass", observed[:, absent].sum(axis=1),
                     ts.mass_absent_from_source_dictionary.to_numpy())
        n_dates = ts.groupby(["species", "colony"]).date.transform("size").to_numpy()
        colonies_by_species = ts.groupby("species").colony.nunique().to_dict()
        species_colonies = ts.species.map(colonies_by_species).to_numpy()
        checks.truth(setting + ":two_species", set(ts.species) == set(SPECIES))
        checks.close(setting + ":primary_weights", ts.target_weight, 1/(2*species_colonies*n_dates))
        checks.close(setting + ":equal_colony_weights", ts.equal_colony_descriptive_weight,
                     1/(ts.colony.nunique()*n_dates))
        checks.close(setting + ":primary_weight_sum", ts.target_weight.sum(), 1)
        checks.close(setting + ":equal_colony_weight_sum", ts.equal_colony_descriptive_weight.sum(), 1)
        checks.truth(setting + ":prediction_complete_keys", len(pp) == 2*len(MODELS)*k and
                     set(pp.model) == set(MODELS) and set(pp.species) == set(SPECIES))
        p, loss, reference = {}, {}, {}
        for model in MODELS:
            pw = pp[pp.model == model].pivot(index="species", columns="category", values="predicted")
            checks.truth(setting + ":" + model + "_categories", set(pw.columns) == set(cats))
            p[model] = pw.reindex(index=ts.species, columns=cats).to_numpy(float)
            checks.truth(setting + ":" + model + "_prediction_nonnegative", np.isfinite(p[model]).all()
                         and (p[model] >= 0).all())
            checks.close(setting + ":" + model + "_prediction_normalization", p[model].sum(axis=1), 1)
            loss[model] = .5 * (np.sqrt(observed) - np.sqrt(p[model]))**2
            ref = ss[ss.model == model].set_index(CONTEXT)
            checks.truth(setting + ":" + model + "_score_keys", set(ref.index) == set(idx))
            ref = ref.reindex(idx)
            reference[model] = ref.H2.to_numpy()
            checks.close(setting + ":" + model + "_context_H2", loss[model].sum(axis=1), reference[model])
            checks.close(setting + ":" + model + "_score_target_weights", ref.target_weight, ts.target_weight)
            checks.close(setting + ":" + model + "_score_equal_colony_weights",
                         ref.equal_colony_descriptive_weight, ts.equal_colony_descriptive_weight)
            rec = ts[["setting", "context_id"] + CONTEXT].copy()
            rec["model"], rec["saved_H2"] = model, reference[model]
            rec["reconstructed_H2"] = loss[model].sum(axis=1)
            rec["residual"] = rec.reconstructed_H2 - rec.saved_H2
            context_reconstruction.append(rec)
        epsilon = changes.get(setting, {}).get("epsilon", dsel5_config["primary"]["epsilon"])
        for model in MODELS[:3]:
            checks.close(setting + ":" + model + "_unseen_smoothing_only", p[model][:, unseen], epsilon/k)
        checks.close(setting + ":uniform_prediction", p["U"], 1/k)
        # Predictions exchange across species; this is a saved-vector identity, not refitting.
        for species, other in zip(SPECIES, SPECIES[::-1]):
            checks.close(setting + ":swapped_prediction_" + species,
                         p["SWAPPED"][np.flatnonzero(ts.species == species)[0]],
                         p["MATCHED"][np.flatnonzero(ts.species == other)[0]])
        gain, overlap, offset = {}, {}, {}
        for comparator in COMPARATORS:
            gain[comparator] = loss[comparator] - loss["MATCHED"]
            overlap[comparator] = np.sqrt(observed) * (np.sqrt(p["MATCHED"]) - np.sqrt(p[comparator]))
            offset[comparator] = .5*(p[comparator] - p["MATCHED"])
            checks.close(setting + ":" + comparator + "_cell_identity", gain[comparator],
                         overlap[comparator] + offset[comparator])
            checks.close(setting + ":" + comparator + "_offset_sum", offset[comparator].sum(axis=1))
            checks.close(setting + ":" + comparator + "_unseen_zero_gain", gain[comparator][:, unseen])
            checks.close(setting + ":" + comparator + "_context_contrast", gain[comparator].sum(axis=1),
                         reference[comparator] - reference["MATCHED"])
            rec = ts[["setting", "context_id"] + CONTEXT].copy()
            rec["comparator"] = comparator
            rec["saved_gain"] = reference[comparator] - reference["MATCHED"]
            rec["reconstructed_gain"] = gain[comparator].sum(axis=1)
            rec["overlap_gain"] = overlap[comparator].sum(axis=1)
            rec["residual"] = rec.reconstructed_gain - rec.saved_gain
            contrast_reconstruction.append(rec)
        cells = ts.loc[ts.index.repeat(k), ["setting", "context_id"] + CONTEXT +
            ["target_weight", "equal_colony_descriptive_weight"]].reset_index(drop=True)
        cells["category"], cells["d"] = np.tile(cats, n), observed.ravel()
        values = {"d": observed}
        for model in MODELS:
            for prefix, array in [("p_", p[model]), ("loss_", loss[model])]:
                cells[prefix+model] = array.ravel()
                values[prefix+model] = array
        for comparator in COMPARATORS:
            for prefix, arrays in [("gain_", gain), ("overlap_gain_", overlap),
                                   ("probability_offset_", offset)]:
                cells[prefix+comparator] = arrays[comparator].ravel()
                values[prefix+comparator] = arrays[comparator]
        for flag in FLAGS:
            cells[flag] = np.tile(ds[flag], n)
        all_context.append(cells)
        groups = [("colony", species, colony, group.index.to_numpy(), "target_weight")
                  for (species, colony), group in ts.groupby(["species", "colony"], sort=True)]
        groups += [("species", species, "", group.index.to_numpy(), "target_weight")
                   for species, group in ts.groupby("species", sort=True)]
        groups += [("overall_species_balanced", "", "", np.arange(n), "target_weight"),
                   ("overall_equal_colony", "", "", np.arange(n), "equal_colony_descriptive_weight")]
        for aggregation, species, colony, rows, weight_column in groups:
            original_w = ts.loc[rows, weight_column].to_numpy()
            weights = original_w / original_w.sum()
            checks.close(setting + ":" + aggregation + ":" + species + ":" + colony + ":weight_sum",
                         weights.sum(), 1)
            means = {"mean_"+name: np.einsum("i,ij->j", weights, array[rows])
                     for name, array in values.items()}
            meta = dict(setting=setting, aggregation=aggregation, species=species, colony=colony,
                        n_contexts=len(rows), n_colonies=ts.loc[rows, "colony"].nunique(),
                        n_species=ts.loc[rows, "species"].nunique(),
                        original_weight_sum=float(original_w.sum()), weight_column=weight_column)
            cat_frame = pd.DataFrame({**meta, "category": cats, **means,
                                     **{flag: ds[flag].to_numpy() for flag in FLAGS}})
            all_categories.append(cat_frame)
            label = setting + ":" + aggregation + ":" + species + ":" + colony
            expected = {}
            for model in MODELS:
                if aggregation == "colony":
                    table = frames["colony_scores.tsv"]
                    select = (table.setting == setting) & (table.species == species) & (table.colony == colony)
                elif aggregation == "species":
                    table = frames["species_scores.tsv"]
                    select = (table.setting == setting) & (table.species == species)
                elif aggregation == "overall_species_balanced":
                    table = frames["summary_scores.tsv"]
                    select = table.setting == setting
                else:
                    table = frames["colony_scores.tsv"]
                    select = table.setting == setting
                expected[model] = float(table.loc[select & (table.model == model), "H2"].mean())
                total = float(means["mean_loss_"+model].sum())
                checks.close(label + ":" + model + "_H2", total, expected[model])
                aggregate_reconstruction.append({**meta, "model": model, "saved_H2": expected[model],
                    "reconstructed_H2": total, "residual": total-expected[model]})
            for comparator in COMPARATORS:
                g, o, off = [means[prefix+comparator] for prefix in
                             ["mean_gain_", "mean_overlap_gain_", "mean_probability_offset_"]]
                positive, negative = np.maximum(g, 0).sum(), np.maximum(-g, 0).sum()
                checks.close(label + ":" + comparator + "_aggregate_contrast", g.sum(),
                             expected[comparator]-expected["MATCHED"])
                checks.close(label + ":" + comparator + "_aggregate_identity", g, o+off)
                checks.close(label + ":" + comparator + "_aggregate_offset_sum", off.sum())
                checks.close(label + ":" + comparator + "_budget_identity", positive-negative, g.sum())
                if aggregation == "overall_species_balanced":
                    old = frames["comparisons.tsv"]
                    saved_gain = old.loc[(old.setting == setting) & (old.comparator == comparator), "H2_gain"].iloc[0]
                    checks.close(label + ":" + comparator + "_saved_comparison", g.sum(), saved_gain)
                    if comparator == "SWAPPED":
                        checks.close(label + ":swapped_category_offset_cancellation", off)
                        checks.close(label + ":swapped_allocation_identity", g, o)
                budget = {**meta, "comparator": comparator, "net_gain": float(g.sum()),
                    "positive_budget": float(positive), "negative_budget": float(negative),
                    "absolute_budget": float(positive+negative), "n_categories": k,
                    "n_positive": int((sign(g) == 1).sum()), "n_negative": int((sign(g) == -1).sum()),
                    "n_neutral": int((sign(g) == 0).sum()), "overlap_net_gain": float(o.sum()),
                    "overlap_positive_budget": float(np.maximum(o, 0).sum()),
                    "overlap_negative_budget": float(np.maximum(-o, 0).sum()),
                    "n_allocation_sign_differences": int((sign(g) != sign(o)).sum())}
                all_budgets.append(budget)
                cf = pd.DataFrame({**meta, "category": cats, "comparator": comparator,
                    "mean_gain": g, "mean_overlap_gain": o, "mean_probability_offset": off,
                    "positive_share": np.maximum(g, 0)/positive if positive > 0 else np.full(k, np.nan),
                    "negative_share": np.maximum(-g, 0)/negative if negative > 0 else np.full(k, np.nan),
                    "absolute_share": np.abs(g)/(positive+negative) if positive+negative > 0 else np.full(k, np.nan),
                    "gain_sign": sign(g), "overlap_sign": sign(o), "absolute_mean_gain": np.abs(g),
                    "absolute_overlap_gain": np.abs(o), **{flag: ds[flag].to_numpy() for flag in FLAGS}})
                for column, rank_name in [("absolute_mean_gain", "absolute_gain_rank"),
                                          ("absolute_overlap_gain", "absolute_overlap_rank")]:
                    ordered = cf.sort_values([column, "category"], ascending=[False, True]).index
                    cf[rank_name] = pd.Series(np.arange(1, k+1), index=ordered)
                all_contrasts.append(cf)
            subsets = {"detected_in_training": ~unseen, "in_dictionary_but_unseen_training": unseen & ~absent,
                       "absent_from_hartke_dictionary": absent, "all_training_unseen": unseen}
            for name, mask in subsets.items():
                all_unseen.append({**meta, "support_group": name, "n_categories": int(mask.sum()),
                    **{name: float(array[mask].sum()) for name, array in means.items()}})
        dimensions.append({"setting": setting, "n_categories": k, "n_target_contexts": n,
            "n_target_colonies": ts.colony.nunique(), "n_target_species": ts.species.nunique(),
            "n_source_contexts": len(admitted), "n_source_EP": int(admitted.n_positive_EP.sum()),
            "n_training_unseen_categories": int(unseen.sum()), "n_absent_dictionary_categories": int(absent.sum()),
            "n_loss_cells": n*k*len(MODELS), "n_gain_cells": n*k*len(COMPARATORS)})

    categories = pd.concat(all_categories, ignore_index=True)
    contrasts = pd.concat(all_contrasts, ignore_index=True)
    budgets, unseen_summary = pd.DataFrame(all_budgets), pd.DataFrame(all_unseen)
    primary = categories[(categories.setting == "primary") & (categories.aggregation == "species")].copy()
    source_primary = source[source.setting == "primary"]
    source_colony = source_primary.groupby(["species", "colony", "category"], as_index=False).d.mean()
    source_colony = source_colony.rename(columns={"d": "source_colony_arithmetic_mean_d"})
    source_species = source_colony.groupby(["species", "category"], as_index=False).source_colony_arithmetic_mean_d.mean()
    source_species = source_species.rename(columns={"source_colony_arithmetic_mean_d": "source_species_arithmetic_mean_d"})
    primary = primary.merge(source_species, on=["species", "category"], validate="one_to_one")
    primary = primary.rename(columns={"mean_d": "target_species_arithmetic_mean_d"})
    for model in MODELS:
        exact = predictions[(predictions.setting == "primary") & (predictions.model == model)]
        exact = exact[["species", "category", "predicted"]].rename(columns={"predicted": "saved_p_"+model})
        primary = primary.merge(exact, on=["species", "category"], validate="one_to_one")
        checks.close("primary_exact_saved_probability_" + model, primary["mean_p_"+model], primary["saved_p_"+model])
    primary_colony = categories[(categories.setting == "primary") & (categories.aggregation == "colony")]
    for comparator in COMPARATORS:
        consistency = primary_colony[["species", "category"]].copy()
        for label, code in [("positive", 1), ("negative", -1), ("neutral", 0)]:
            consistency["n_colonies_"+label+"_"+comparator] = (sign(primary_colony["mean_gain_"+comparator]) == code).astype(int)
        consistency = consistency.groupby(["species", "category"], as_index=False).sum()
        primary = primary.merge(consistency, on=["species", "category"], validate="one_to_one")
    checks.close("source_descriptive_mean_normalized", source_species.groupby("species").source_species_arithmetic_mean_d.sum(), 1)
    checks.close("target_descriptive_mean_normalized", primary.groupby("species").target_species_arithmetic_mean_d.sum(), 1)
    tops = contrasts[(contrasts.aggregation == "species") &
                     (contrasts.absolute_gain_rank <= cfg["top_table_n"])].sort_values(
                         ["setting", "species", "comparator", "absolute_gain_rank"])
    primary_top = tops[tops.setting == "primary"].copy()
    rank_data = primary.set_index(["category", "species"]).mean_gain_POOL.unstack("species")
    rank_data = rank_data.rename(columns={SPECIES[0]: "mean_gain_auritus", SPECIES[1]: "mean_gain_austriacus"}).reset_index()
    rank_data["mean_absolute_gain_across_species"] = (rank_data.mean_gain_auritus.abs() + rank_data.mean_gain_austriacus.abs())/2
    rank_data = rank_data.sort_values(["mean_absolute_gain_across_species", "category"], ascending=[False, True]).reset_index(drop=True)
    rank_data["rank"] = np.arange(1, len(rank_data)+1)
    rank_data["selected_for_display"] = rank_data["rank"] <= cfg["figure_top_n"]
    chosen = rank_data.loc[rank_data.selected_for_display, "category"].tolist()
    display = []
    for species in SPECIES:
        table = primary[primary.species == species].set_index("category")
        for order, category in enumerate(chosen + ["All other categories"], 1):
            rows = table.loc[[category]] if category in chosen else table.loc[~table.index.isin(chosen)]
            display.append({"setting": "primary", "species": species, "comparator": "POOL", "display_order": order,
                "category": category, "n_categories": len(rows), "mean_gain": float(rows.mean_gain_POOL.sum()),
                "mean_overlap_gain": float(rows.mean_overlap_gain_POOL.sum()),
                "mean_probability_offset": float(rows.mean_probability_offset_POOL.sum()),
                "positive_budget_before_display_grouping": float(rows.mean_gain_POOL.clip(lower=0).sum()),
                "negative_budget_before_display_grouping": float((-rows.mean_gain_POOL).clip(lower=0).sum())})
        checks.close("display_recovery_" + species, sum(r["mean_gain"] for r in display if r["species"] == species),
                     table.mean_gain_POOL.sum())
    display = pd.DataFrame(display)
    primary_equal = pd.DataFrame(dsel5_result["primary_equal_colony_descriptive"])
    for model in MODELS:
        recovered = categories[(categories.setting == "primary") &
            (categories.aggregation == "overall_equal_colony")]["mean_loss_"+model].sum()
        checks.close("primary_equal_colony_result_json_"+model, recovered,
                     primary_equal.loc[primary_equal.model == model, "H2"].iloc[0])

    outputs = {
        "context_contributions.tsv.gz": pd.concat(all_context, ignore_index=True),
        "category_summaries.tsv.gz": categories, "category_contrast_summaries.tsv.gz": contrasts,
        "gain_budgets.tsv": budgets, "unseen_category_summary.tsv": unseen_summary,
        "primary_family_table.tsv": primary, "primary_source_colony_arithmetic_means.tsv": source_colony,
        "primary_source_species_arithmetic_means.tsv": source_species,
        "top10_species_contributors.tsv": tops, "primary_top10_species_contributors.tsv": primary_top,
        "display_ranking.tsv": rank_data, "display_top8_other.tsv": display,
        "context_score_reconstruction.tsv": pd.concat(context_reconstruction, ignore_index=True),
        "context_contrast_reconstruction.tsv": pd.concat(contrast_reconstruction, ignore_index=True),
        "aggregate_score_reconstruction.tsv": pd.DataFrame(aggregate_reconstruction),
        "setting_dimensions.tsv": pd.DataFrame(dimensions),
        "target_memberships_weights.tsv": support,
        "source_context_memberships.tsv": source_support[source_support.eligible],
    }
    for filename, frame in outputs.items():
        write_tsv(output / filename, frame)
    checks.truth("inputs_unchanged_after_analysis", input_receipt(inputs, cfg["inputs"]) == identities)
    checks.truth("code_unchanged_during_execution", digest(__file__) == code_sha)
    receipt = {"status": "PASS", "scope": "Main implementation identities for all nine saved settings",
        "absolute_tolerance": TOL, "n_checks": len(checks.rows),
        "maximum_abs_error": max(r["max_abs_error"] for r in checks.rows),
        "checks": checks.rows, "output_rows": {name: len(frame) for name, frame in outputs.items()}}
    write_json(output / "validation_receipt.json", receipt)
    primary_budgets = budgets[(budgets.setting == "primary") & (budgets.aggregation != "colony")]
    result = {"stage": "DSEL6", "status": "COMPLETED_DESCRIPTIVE_POST_HOC_ACCOUNTING",
        "protocol_commit": FREEZE, "executed_code_sha256": code_sha, "n_settings": len(dimensions),
        "n_loss_cells": sum(r["n_loss_cells"] for r in dimensions),
        "n_gain_cells": sum(r["n_gain_cells"] for r in dimensions),
        "primary_budgets": primary_budgets.to_dict("records"),
        "primary_display_categories": chosen,
        "primary_top10_allocation_direction_differences": primary_top[
            primary_top.gain_sign != primary_top.overlap_sign].to_dict("records"),
        "primary_training_unseen_summary": unseen_summary[(unseen_summary.setting == "primary") &
            (unseen_summary.aggregation != "colony") &
            (unseen_summary.support_group == "all_training_unseen")].to_dict("records"),
        "validation": {k: receipt[k] for k in ["status", "n_checks", "maximum_abs_error"]},
        "interpretation_limits": ["Post hoc mathematical allocation, not a new predictive validation or causal mechanism.",
            "All loss/gain means computed after context-level decomposition; source/target raw means are descriptive.",
            "Positive/negative budgets computed after category averaging and before Other grouping.",
            "Overlap allocation can change category signs; species-balanced MATCHED/SWAPPED agreement is algebraic.",
            "Order and coarsened categories have different meanings; no cross-resolution rank stability claim.",
            "No DSEL5 fit, exclusions, outcomes, claim gates or original files changed."]}
    write_json(output / "result.json", result)
    write_json(output / "output_manifest.json", {path.name: {"sha256": digest(path), "bytes": path.stat().st_size}
               for path in sorted(output.iterdir()) if path.is_file() and path.name != "output_manifest.json"})
    print(json.dumps({"status": "PASS", "output": str(output), "code_sha256": code_sha,
        "n_settings": len(dimensions), "n_loss_cells": result["n_loss_cells"],
        "n_gain_cells": result["n_gain_cells"], "validation": result["validation"]}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    checks = Checks()
    try:
        run(args, checks)
    except Exception as error:
        args.output.mkdir(parents=True, exist_ok=True)
        write_json(args.output / "failure_receipt.json", {"status": "FAIL", "error": str(error),
            "traceback": traceback.format_exc(), "checks_completed": checks.rows,
            "executed_code_sha256": digest(__file__), "tolerance_not_relaxed": TOL})
        raise
