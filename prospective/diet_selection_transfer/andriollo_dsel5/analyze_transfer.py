#!/usr/bin/env python3
"""DSEL5: frozen Hartke-to-Andriollo transfer; no Swiss diet enters training."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import sys
import unicodedata
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

PROTOCOL_COMMIT = "4a6de53f85f5d2f16568b05a0e74e71de1185491"
PROTOCOL_SHA256 = "6dba29a9f71f643efb7a6865bbb00c70a876082274dbec22732b37ce4f34cf4e"
CONFIG_SHA256 = "60e8b4ec812b5e15a25562f496816667cdef1f90ab136c2e759e91463d3b659a"
SWISS_FILE = "Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def save(path, value):
    frame = value if isinstance(value, pd.DataFrame) else pd.DataFrame(value)
    frame.to_csv(path, sep="\t", index=False)


def norm(value):
    return unicodedata.normalize("NFC", str(value)).strip()


def normalize_frame(frame):
    result = frame.copy()
    for column in result.select_dtypes(include="object"):
        result[column] = result[column].map(norm)
    return result


def close(vector):
    value = np.asarray(vector, dtype=float)
    assert np.isfinite(value).all() and (value >= 0).all() and value.sum() > 0
    return value / value.sum()


def loss(observed, predicted):
    assert abs(observed.sum() - 1) < 1e-12 and abs(predicted.sum() - 1) < 1e-12
    assert (observed >= 0).all() and (predicted > 0).all()
    h2 = float(1 - np.sqrt(observed * predicted).sum())
    assert abs(h2 - .5 * np.square(np.sqrt(observed) - np.sqrt(predicted)).sum()) < 1e-12
    return max(0.0, h2), float(.5 * np.abs(observed - predicted).sum())


def load_inputs(args, config):
    paths = {"guano_MT_comm_matrix.csv": args.hartke / "extracted/guano_MT_comm_matrix.csv",
             "community_matrix_metadata.csv": args.hartke / "extracted/community_matrix_metadata.csv",
             "taxonomy_crosswalk.tsv": args.hartke / "taxonomy_crosswalk.tsv",
             SWISS_FILE: args.andriollo / SWISS_FILE}
    hashes = {name: sha(path) for name, path in paths.items()}
    assert hashes == config["input_sha256"], "Input hash mismatch"
    assert paths[SWISS_FILE].stat().st_size == config["target"]["input_bytes"]
    assert hashlib.md5(paths[SWISS_FILE].read_bytes()).hexdigest() == config["target"]["input_provider_md5"]
    matrix = pd.read_csv(paths["guano_MT_comm_matrix.csv"], index_col=0)
    matrix.index, matrix.columns = matrix.index.map(norm), matrix.columns.map(norm)
    meta = normalize_frame(pd.read_csv(paths["community_matrix_metadata.csv"], keep_default_na=False)).set_index("Sample_ID")
    tax_original = pd.read_csv(paths["taxonomy_crosswalk.tsv"], sep="\t", keep_default_na=False)
    tax = normalize_frame(tax_original).rename(columns={"Species_Name": "label"})
    assert matrix.index.is_unique and meta.index.is_unique and tax.label.is_unique
    assert list(matrix.index) == list(meta.index) and set(matrix.columns) == set(tax.label)
    assert set(np.unique(matrix.to_numpy())).issubset({0, 1})
    assert len(tax) == config["source"]["expected_input_taxon_labels"]
    tax = tax.set_index("label").loc[matrix.columns].reset_index()
    meta = meta.loc[meta.Type.eq(config["source"]["type"])].copy()
    meta["Sampling_round"] = meta.Sampling_round.astype(int)
    assert set(meta.Colony) == set(config["source"]["colonies"])
    matrix = matrix.loc[meta.index]
    raw_original = pd.read_csv(paths[SWISS_FILE], sep=";", keep_default_na=False)
    raw = normalize_frame(raw_original)
    raw["Size"] = pd.to_numeric(raw.Size)
    columns = ["Sample_name", "Dataset", "Colony", "Bat_species", "Date", "Season"]
    swiss_meta = raw[columns].drop_duplicates().set_index("Sample_name").sort_index()
    assert swiss_meta.index.is_unique and len(swiss_meta) == 284
    yes = raw.loc[raw.Diet.eq("Yes") & raw.Size.gt(0)].copy()
    dictionary = yes.loc[yes.Dataset.ne("Blank"), ["ID_MOTU", "Class", "Order", "Family"]].drop_duplicates()
    assert dictionary.ID_MOTU.is_unique, "Nonunique label-to-taxonomy mapping"
    dictionary = dictionary.rename(columns={"ID_MOTU": "label"}).sort_values("label").reset_index(drop=True)
    observations = yes.drop_duplicates(["Sample_name", "ID_MOTU"])
    for _, row in swiss_meta.loc[swiss_meta.Dataset.ne("Blank")].iterrows():
        assert config["target"]["season_by_date"][row.Date] == row.Season
    save(args.output / "hartke_original_taxonomy.tsv", tax_original)
    save(args.output / "andriollo_original_taxonomy.tsv", raw_original[["ID_MOTU", "Class", "Order", "Family", "Diet"]].drop_duplicates())
    save(args.output / "andriollo_sample_metadata.tsv", swiss_meta.reset_index())
    receipt = {"inputs": {name: {"path": str(path.resolve()), "sha256": hashes[name], "bytes": path.stat().st_size}
                           for name, path in paths.items()}, "swiss_provider_md5_verified": True,
               "hartke_whole_archive_checksum_verified": False, "target_dictionary_labels": len(dictionary),
               "raw_swiss_sequence_rows": len(raw), "raw_swiss_samples": len(swiss_meta),
               "dictionary_scope": config["taxonomy"]["dictionary"]}
    return meta, matrix, tax, swiss_meta, dictionary, observations, receipt


def category_keys(taxonomy, spec, config):
    unknown = {x.casefold() for x in config["taxonomy"]["unknown_rank_values_case_insensitive"]}
    def rank(value):
        return "UNASSIGNED" if value.casefold() in unknown else value
    result = []
    coarsening = {family: group for group, families in config["taxonomy"]["coarsening_groups"].items() for family in families}
    for row in taxonomy.itertuples():
        cls, order, family = rank(row.Class), rank(row.Order), rank(row.Family)
        if spec["taxonomic_level"] == "order":
            key = order if order != "UNASSIGNED" else "UNASSIGNED|" + cls
        else:
            key = family if family != "UNASSIGNED" else "UNASSIGNED|" + cls + "|" + order
            if spec["family_coarsened"]:
                key = coarsening.get(key, key)
        result.append(key)
    return pd.Series(result, index=taxonomy.index)


def prepare_setting(name, spec, config, tax, swiss_tax, matrix, observations, swiss_meta, records):
    excluded = set(spec["exclude_taxon_labels"])
    ht = tax.loc[~tax.label.isin(excluded)].copy()
    st = swiss_tax.loc[~swiss_tax.label.isin(excluded)].copy()
    ht["category"], st["category"] = category_keys(ht, spec, config), category_keys(st, spec, config)
    categories = sorted(set(ht.category) | set(st.category))
    assert categories
    for study, frame in [("Hartke", ht), ("Andriollo", st)]:
        mapped = frame[["label", "Class", "Order", "Family", "category"]].copy()
        mapped.insert(0, "study", study); mapped.insert(0, "setting", name)
        records["taxonomy_mapping"].append(mapped)
    hcounts = matrix.loc[:, ht.label].T.groupby(ht.set_index("label").category, sort=True).sum().T.reindex(columns=categories, fill_value=0)
    kept_obs = observations.loc[~observations.ID_MOTU.isin(excluded)].copy()
    kept_obs["category"] = category_keys(kept_obs, spec, config)
    scounts = pd.crosstab(kept_obs.Sample_name, kept_obs.category).reindex(index=swiss_meta.index, columns=categories, fill_value=0)
    return categories, ht, st, hcounts, scounts


def source_profiles(name, spec, config, meta, matrix, retained_tax, counts, categories, records):
    sc = config["source"]
    totals, original = counts.sum(axis=1), matrix.sum(axis=1)
    candidate = meta.Colony.isin(sc["colonies"]) & meta.Sampling_round.isin(sc["rounds"]) & meta.Guano_Type.eq(sc["guano_type"])
    selected = candidate & totals.gt(0)
    profiles, support = {}, {}
    for sample_id, row in meta.iterrows():
        reason = ("outside_source_round_window" if row.Sampling_round not in sc["rounds"] else
                  "source_sample_type_not_EP" if row.Guano_Type != "EP" else
                  "zero_retained_labels" if totals[sample_id] == 0 else "")
        records["source_membership"].append(dict(setting=name, sample_id=sample_id, colony=row.Colony,
            species=sc["species"][row.Colony], round=int(row.Sampling_round), guano_type=row.Guano_Type,
            included=bool(selected[sample_id]), exclusion_reason=reason,
            original_label_detections=int(original[sample_id]), retained_label_detections=int(totals[sample_id])))
    for (colony, round_id), group in meta.groupby(["Colony", "Sampling_round"], sort=True):
        ids = group.index[selected.loc[group.index]].tolist()
        eligible = round_id in sc["rounds"] and len(ids) >= sc["minimum_positive_EP_per_colony_round"]
        item = dict(setting=name, colony=colony, species=sc["species"][colony], round=int(round_id),
                    n_candidate_EP=int(candidate.loc[group.index].sum()), n_positive_EP=len(ids), eligible=eligible,
                    sample_ids=";".join(ids), reason="" if eligible else "outside_window_or_insufficient_positive_EP")
        records["source_support"].append(item)
        if not eligible:
            continue
        if spec["source_aggregation"].startswith("union_taxon_presence"):
            union = matrix.loc[ids, retained_tax.label].any(axis=0).astype(float)
            pre = union.groupby(retained_tax.set_index("label").category).sum().reindex(categories, fill_value=0).to_numpy()
        else:
            pre = counts.loc[ids].mean(axis=0).to_numpy()
        d = close(pre)
        profiles[(colony, int(round_id))], support[(colony, int(round_id))] = d, item
        records["source_profiles"].append(pd.DataFrame(dict(setting=name, colony=colony, species=sc["species"][colony],
            round=int(round_id), category=categories, d=d, preclosure_value=pre)))
    assert set(profiles) == {(c, r) for c in sc["colonies"] for r in sc["rounds"]}, "Frozen source context support failed"
    expected = sc["expected_blank_exclusion_positive_EP"] if name == "exclude_blank_labels" else sc["expected_training_EP"]
    assert int(selected.sum()) == expected
    if name == "exclude_blank_labels":
        assert set(meta.index[candidate & ~selected]) == set(sc["prescore_blank_exclusion_empty_EP"])
    return profiles, support, selected


def learn_predictions(name, spec, config, categories, profiles, support, records):
    sc = config["source"]
    vectors = {c: np.mean([np.sqrt(profiles[(c, r)]) for r in sc["rounds"]], axis=0) for c in sc["colonies"]}
    predictions = {}
    for colony, vector in vectors.items():
        records["centroids"].append(pd.DataFrame(dict(setting=name, colony=colony, species=sc["species"][colony],
            category=categories, mean_sqrt_diet=vector)))
    for species in sorted(set(sc["species"].values())):
        donors = {"MATCHED": [c for c in sc["colonies"] if sc["species"][c] == species],
                  "SWAPPED": [c for c in sc["colonies"] if sc["species"][c] != species], "POOL": sc["colonies"], "U": []}
        assert len(donors["MATCHED"]) == len(donors["SWAPPED"]) == 2
        for model in config["models"]:
            use = donors[model]
            if use:
                h = close(np.mean([vectors[c] for c in use], axis=0) ** 2)
                prediction = (1 - spec["epsilon"]) * h + spec["epsilon"] / len(categories)
            else:
                h = prediction = np.full(len(categories), 1 / len(categories))
            predictions[(species, model)] = prediction
            records["predictions"].append(pd.DataFrame(dict(setting=name, target_species=species, model=model,
                category=categories, unsmoothed=h, predicted=prediction)))
            records["model_donors"].append(dict(setting=name, target_species=species, model=model,
                donor_colonies=";".join(use), donor_species=";".join(sc["species"][c] for c in use),
                source_rounds=";".join(map(str, sc["rounds"])) if use else "", n_donor_colonies=len(use),
                n_source_contexts=len(use) * len(sc["rounds"]),
                n_training_EP=sum(support[(c, r)]["n_positive_EP"] for c in use for r in sc["rounds"])))
            for colony in use:
                for round_id in sc["rounds"]:
                    records["training_membership"].append(dict(setting=name, target_species=species, model=model,
                        source_colony=colony, source_species=sc["species"][colony], source_round=round_id,
                        colony_weight=1 / len(use), round_weight=1 / len(sc["rounds"]),
                        combined_context_weight=1 / (len(use) * len(sc["rounds"])),
                        source_sample_ids=support[(colony, round_id)]["sample_ids"]))
    return predictions


def build_targets(name, spec, config, meta, observations, counts, categories, training_categories, dictionary_categories, records):
    tc = config["target"]
    raw_counts = observations.groupby("Sample_name").ID_MOTU.nunique().reindex(meta.index, fill_value=0)
    totals = counts.sum(axis=1)
    candidate = meta.Dataset.eq(spec["target_dataset"]) & meta.Bat_species.isin(tc["species"]) & meta.Season.isin(spec["target_seasons"])
    selected = candidate & totals.gt(0)
    for sample_id, row in meta.iterrows():
        reason = ("explicit_blank_control" if row.Dataset == "Blank" else
                  "no_matching_training_species" if row.Bat_species not in tc["species"] else
                  "target_dataset_not_selected" if row.Dataset != spec["target_dataset"] else
                  "target_season_not_selected" if row.Season not in spec["target_seasons"] else
                  "zero_retained_labels" if totals[sample_id] == 0 else "")
        records["target_membership"].append(dict(setting=name, sample_id=sample_id, dataset=row.Dataset,
            colony=row.Colony, source_bat_species=row.Bat_species, species=tc["species"].get(row.Bat_species, ""),
            date=row.Date, season=row.Season, included=bool(selected[sample_id]), exclusion_reason=reason,
            original_DietYes_positiveSize_labels=int(raw_counts[sample_id]), retained_labels=int(totals[sample_id])))
    profiles, contexts = {}, []
    for (colony, date), group in meta.loc[selected].groupby(["Colony", "Date"], sort=True):
        assert group.Bat_species.nunique() == group.Season.nunique() == 1
        if spec["target_dataset"] == "PooledStool":
            assert len(group) == 1
        else:
            assert len(group) == tc["expected_smaller_extracts_per_context"]
        ids = group.index.tolist()
        pre = counts.loc[ids].mean(axis=0).to_numpy()
        d = close(pre)
        species = tc["species"][group.iloc[0].Bat_species]
        profiles[(colony, date)] = d
        unseen_train = np.array([k not in training_categories for k in categories])
        absent_dictionary = np.array([k not in dictionary_categories for k in categories])
        contexts.append(dict(setting=name, context_id=colony + "|" + date, colony=colony, species=species,
            date=date, season=group.iloc[0].Season, dataset=spec["target_dataset"], n_samples=len(ids),
            sample_ids=";".join(ids), retained_label_detections=int(totals.loc[ids].sum()),
            original_label_detections=int(raw_counts.loc[ids].sum()),
            mass_unseen_in_source_training=float(d[unseen_train].sum()),
            mass_absent_from_source_dictionary=float(d[absent_dictionary].sum())))
        records["target_profiles"].append(pd.DataFrame(dict(setting=name, colony=colony, species=species,
            date=date, category=categories, d=d, preclosure_value=pre)))
    support = pd.DataFrame(contexts)
    assert set(support.species) == set(tc["species"].values())
    n_dates = support.groupby("colony").date.nunique()
    n_colonies = support.groupby("species").colony.nunique()
    support["target_weight"] = support.apply(lambda r: 1 / (2 * n_colonies[r.species] * n_dates[r.colony]), axis=1)
    support["equal_colony_descriptive_weight"] = support.colony.map(lambda c: 1 / (len(n_dates) * n_dates[c]))
    assert abs(support.target_weight.sum() - 1) < 1e-12
    expected_n = 22 if name == "smaller_target_extracts" else (47 if name == "summer_autumn" else 75)
    assert len(support) == expected_n
    assert int(selected.sum()) == (132 if name == "smaller_target_extracts" else expected_n)
    records["target_support"].append(support)
    relevant_colonies = tc["expected_smaller_colonies"] if name == "smaller_target_extracts" else sum(tc["expected_colonies"].values(), [])
    for colony in relevant_colonies:
        for date in tc["date_codes"]:
            if tc["season_by_date"][date] not in spec["target_seasons"]:
                continue
            records["target_presence"].append(dict(setting=name, colony=colony, date=date,
                observed_and_eligible=(colony, date) in profiles,
                status="observed" if (colony, date) in profiles else "absent_processed_observation_or_empty_retained_response_not_a_zero"))
    return profiles, support, selected


def summarize(scores):
    keys = ["setting", "species", "colony", "model"]
    colony = scores.groupby(keys, as_index=False).agg(H2=("H2", "mean"), TV=("TV", "mean"), n_test_contexts=("date", "nunique"))
    species = colony.groupby(["setting", "species", "model"], as_index=False).agg(
        H2=("H2", "mean"), TV=("TV", "mean"), n_colonies=("colony", "nunique"), n_test_contexts=("n_test_contexts", "sum"))
    overall = species.groupby(["setting", "model"], as_index=False).agg(
        H2=("H2", "mean"), TV=("TV", "mean"), n_species=("species", "nunique"),
        n_colonies=("n_colonies", "sum"), n_test_contexts=("n_test_contexts", "sum"))
    descriptive = colony.groupby(["setting", "model"], as_index=False).agg(
        H2=("H2", "mean"), TV=("TV", "mean"), n_colonies=("colony", "nunique"), n_test_contexts=("n_test_contexts", "sum"))
    return colony, species, overall, descriptive


def compare(scores, colony, species, overall, config):
    rows = []
    for setting, g in scores.groupby("setting", sort=False):
        cm = colony.loc[colony.setting.eq(setting)].set_index(["colony", "model"])
        sm = species.loc[species.setting.eq(setting)].set_index(["species", "model"])
        om = overall.loc[overall.setting.eq(setting)].set_index("model")
        for model, comparator in config["primary_contrasts"]:
            row = dict(setting=setting, model=model, comparator=comparator, n_colonies=int(om.loc[model, "n_colonies"]),
                       n_species=int(om.loc[model, "n_species"]), n_test_contexts=int(om.loc[model, "n_test_contexts"]))
            for metric in ["H2", "TV"]:
                a, b = float(om.loc[model, metric]), float(om.loc[comparator, metric])
                cg = cm.xs(comparator, level="model")[metric] - cm.xs(model, level="model")[metric]
                sg = sm.xs(comparator, level="model")[metric] - sm.xs(model, level="model")[metric]
                targets = g.pivot(index=["colony", "date"], columns="model", values=metric)
                row.update({metric + "_model": a, metric + "_comparator": b, metric + "_gain": b - a,
                    metric + "_error_reduction_percent": 100 * (b - a) / b,
                    metric + "_colony_wins": int(cg.gt(0).sum()), metric + "_species_wins": int(sg.gt(0).sum()),
                    metric + "_context_wins": int(targets[model].lt(targets[comparator]).sum()),
                    metric + "_minimum_colony_gain": float(cg.min()), metric + "_maximum_colony_gain": float(cg.max())})
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hartke", type=Path, required=True)
    parser.add_argument("--andriollo", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("config.json"))
    parser.add_argument("--protocol", type=Path, default=Path(__file__).with_name("PROTOCOL.md"))
    args = parser.parse_args()
    assert sha(args.config) == CONFIG_SHA256 and sha(args.protocol) == PROTOCOL_SHA256, "Frozen specification mismatch"
    config = json.loads(args.config.read_text())
    assert not config["target_diet_used_for_training_or_tuning"] and not config["use_resource_measurements"]
    args.output.mkdir(parents=True, exist_ok=True)
    settings = {"primary": dict(config["primary"])}
    settings.update({item["name"]: {**config["primary"], **item["changes"]} for item in config["sensitivities"]})
    assert len(settings) == config["expected_n_settings"]
    records = {k: [] for k in ["taxonomy_mapping", "source_membership", "source_support", "source_profiles",
        "centroids", "predictions", "model_donors", "training_membership", "target_membership", "target_profiles",
        "target_support", "target_presence", "scores", "categories"]}
    hmeta, matrix, htax, smeta, stax, observations, receipt = load_inputs(args, config)
    setting_support = []
    for name, spec in settings.items():
        cats, ht, st, hc, sc = prepare_setting(name, spec, config, htax, stax, matrix, observations, smeta, records)
        hp, hs, hsel = source_profiles(name, spec, config, hmeta, matrix, ht, hc, cats, records)
        pred = learn_predictions(name, spec, config, cats, hp, hs, records)
        # Target response assembly happens after the frozen source-only predictions.
        train_positive = set(hc.columns[hc.loc[hsel].sum(axis=0).gt(0)])
        tp, ts, ssel = build_targets(name, spec, config, smeta, observations, sc, cats, train_positive, set(ht.category), records)
        for row in ts.to_dict("records"):
            for model in config["models"]:
                h2, tv = loss(tp[(row["colony"], row["date"])], pred[(row["species"], model)])
                records["scores"].append({**row, "model": model, "H2": h2, "TV": tv,
                    "prediction_key": name + "|" + row["species"] + "|" + model})
        htotals, stotals = hc.loc[hsel].sum(axis=0), sc.loc[ssel].sum(axis=0)
        for category in cats:
            hgroup, sgroup = ht.loc[ht.category.eq(category)], st.loc[st.category.eq(category)]
            records["categories"].append(dict(setting=name, category=category,
                n_hartke_dictionary_labels=len(hgroup), n_andriollo_dictionary_labels=len(sgroup),
                hartke_dictionary_labels=";".join(hgroup.label), andriollo_dictionary_labels=";".join(sgroup.label),
                hartke_original_hierarchies=";".join(sorted(set(hgroup.Class + "|" + hgroup.Order + "|" + hgroup.Family))),
                andriollo_original_hierarchies=";".join(sorted(set(sgroup.Class + "|" + sgroup.Order + "|" + sgroup.Family))),
                source_training_label_detections=int(htotals[category]), target_label_detections=int(stotals[category]),
                unseen_in_source_training=category not in train_positive,
                absent_from_hartke_dictionary=len(hgroup) == 0))
        setting_support.append(dict(setting=name, n_categories=len(cats), source_dictionary_labels=len(ht),
            target_dictionary_labels=len(st), n_source_EP=int(hsel.sum()), n_source_contexts=len(hp),
            n_target_samples=int(ssel.sum()), n_target_contexts=len(tp), n_target_colonies=ts.colony.nunique(),
            n_target_species=ts.species.nunique(), n_categories_seen_in_source_training=len(train_positive)))
    scores = pd.DataFrame(records["scores"])
    colony, species, overall, descriptive = summarize(scores)
    comparisons = compare(scores, colony, species, overall, config)
    for (setting, model), g in scores.groupby(["setting", "model"]):
        reference = overall.loc[overall.setting.eq(setting) & overall.model.eq(model)].iloc[0]
        for metric in ["H2", "TV"]:
            assert abs(float(np.dot(g[metric], g.target_weight)) - reference[metric]) < 1e-12
    # Prespecified paired measurement benchmark: reuse primary scores, do not fit or score again.
    smaller = scores.loc[scores.setting.eq("smaller_target_extracts")].copy()
    keys = smaller[["colony", "date"]].drop_duplicates()
    pooled = scores.loc[scores.setting.eq("primary")].merge(keys, on=["colony", "date"], validate="many_to_one")
    assert len(keys) == config["aligned_smaller_extract_benchmark"]["expected_contexts"] and len(pooled) == len(smaller) == 88
    pooled["full_cohort_target_weight"] = pooled.target_weight
    pooled["full_cohort_equal_colony_descriptive_weight"] = pooled.equal_colony_descriptive_weight
    pooled["target_weight"] = 1 / 22
    pooled["equal_colony_descriptive_weight"] = 1 / 22
    pooled["readout_scope"] = "same_22_contexts_as_smaller_extracts"
    save(args.output / "aligned_primary_pooled_scores.tsv", pooled)
    aligned = pooled.copy(); aligned["setting"] = "primary_pooled_aligned_readout"
    aligned["target_weight"] = 1 / 22
    aligned["equal_colony_descriptive_weight"] = 1 / 22
    arms = pd.concat([aligned, smaller], ignore_index=True)
    bc, bs, bo, bd = summarize(arms)
    for filename, frame in [("aligned_benchmark_colony_scores.tsv", bc), ("aligned_benchmark_species_scores.tsv", bs),
                            ("aligned_benchmark_summary_scores.tsv", bo),
                            ("aligned_benchmark_contrasts.tsv", compare(arms, bc, bs, bo, config))]:
        save(args.output / filename, frame)
    paired = pooled.merge(smaller, on=["colony", "species", "date", "model"], suffixes=("_pooled", "_smaller"), validate="one_to_one")
    save(args.output / "aligned_benchmark_context_scores.tsv", paired)
    frame_outputs = {"taxonomy_mapping": "taxonomy_mapping.tsv.gz", "source_profiles": "source_profiles.tsv.gz",
        "centroids": "source_colony_centroids.tsv", "predictions": "predictions.tsv", "target_profiles": "target_profiles.tsv.gz",
        "target_support": "target_context_support.tsv"}
    row_outputs = {"source_membership": "source_sample_membership.tsv", "source_support": "source_context_support.tsv",
        "model_donors": "model_donors.tsv", "training_membership": "training_membership.tsv",
        "target_membership": "target_sample_membership.tsv", "target_presence": "target_context_presence.tsv",
        "scores": "scores.tsv", "categories": "category_dictionary.tsv"}
    for key, filename in frame_outputs.items():
        save(args.output / filename, pd.concat(records[key], ignore_index=True))
    for key, filename in row_outputs.items():
        save(args.output / filename, records[key])
    for filename, frame in [("colony_scores.tsv", colony), ("species_scores.tsv", species),
        ("summary_scores.tsv", overall), ("summary_equal_colony_descriptive.tsv", descriptive),
        ("comparisons.tsv", comparisons), ("setting_support.tsv", setting_support)]:
        save(args.output / filename, frame)
    primary_comparisons = comparisons.loc[comparisons.setting.eq("primary")].to_dict("records")
    gates = [{"model": row["model"], "comparator": row["comparator"],
              "broad_descriptive_gate_passed": bool(row["H2_gain"] > 0 and row["H2_species_wins"] == 2 and row["H2_colony_wins"] == 7),
              "overall_H2_gain": row["H2_gain"], "species_wins": row["H2_species_wins"], "colony_wins": row["H2_colony_wins"],
              "not_an_inferential_test": True} for row in primary_comparisons]
    receipt.update(protocol_commit=PROTOCOL_COMMIT, protocol_sha256=sha(args.protocol), config_sha256=sha(args.config),
                   executed_code_sha256=sha(__file__), analysis_date_jst=config["analysis_date_jst"],
                   execution_finished_utc=datetime.now(timezone.utc).isoformat(),
                   source_target_calendar_direction="Germany 2022 to Geneva-region 2015; not chronological forecasting")
    result = dict(stage="DSEL5", status="COMPLETED_RETROSPECTIVE_EXTERNAL_STUDY_TRANSFER", protocol_commit=PROTOCOL_COMMIT,
        executed_code_sha256=sha(__file__), primary_support=setting_support[0], n_settings=len(settings),
        n_target_context_settings=int(sum(row["n_target_contexts"] for row in setting_support)), n_model_scores=len(scores),
        primary_summary=overall.loc[overall.setting.eq("primary")].to_dict("records"),
        primary_equal_colony_descriptive=descriptive.loc[descriptive.setting.eq("primary")].to_dict("records"),
        primary_contrasts=primary_comparisons, primary_descriptive_gates=gates,
        aligned_benchmark_summary=bo.to_dict("records"),
        interpretation_limits=["Retrospective protocol after DSEL4 and source metadata/article exposure; no target-diet fitting.",
            "Independent field study, but two shared bat species and one target region; repeated pools are not independent experiments.",
            "2022 source to 2015 target is study transfer, not chronological forecasting.",
            "Distinct source taxonomic labels are not guaranteed biological species, prey abundance or biomass.",
            "Different primers, pooling, fragment lengths, geography, season and source taxonomy remain.",
            "No resource control, causal species effect, individual memory or vertical-mechanism inference."])
    dump(args.output / "result.json", result); dump(args.output / "source_receipt.json", receipt)
    dump(args.output / "settings.json", settings)
    dump(args.output / "environment.json", {"python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "platform": platform.platform(), "argv": sys.argv, "protocol_commit": PROTOCOL_COMMIT, "code_sha256": sha(__file__)})
    shutil.copyfile(args.config, args.output / "config_executed.json")
    shutil.copyfile(args.protocol, args.output / "PROTOCOL_executed.md")
    print(json.dumps({"status": result["status"], "primary_support": result["primary_support"],
        "primary_summary": result["primary_summary"], "primary_contrasts": primary_comparisons,
        "gates": gates, "n_settings": len(settings), "n_model_scores": len(scores), "code_sha256": sha(__file__)}, indent=2))


if __name__ == "__main__":
    main()
