#!/usr/bin/env python3
"""DSEL2 fixed-source diet prediction; see PROTOCOL.md for the estimand.

Admission only (no prediction losses are calculated):
  python analyze_wray.py --source-dir SOURCES --output-dir OUTPUT --admission-only
Prediction requires the externally recorded pre-score protocol commit:
  python analyze_wray.py --source-dir SOURCES --output-dir OUTPUT --freeze-sha SHA

The script does not download data, execute provider code, infer missing site
aliases, or repair conflicting source dates. All scores concern recorded diet
composition conditional on nine measured insect orders, not consumed biomass.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import platform
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


SOURCES = {
    "ee_supp_mat.xlsx": "2df3b3b1e10d020a3e9b845f5ec4ed7b12bb95bc34e48f57540b238d2bc97157",
    "blacklight_with_meta_final_2024.csv": "c9ff5014a53cb9d2e69fade062b6f73e1061234bcbecbb97b8ae5dec1139598c",
}
ORDERS = [
    "Coleoptera", "Diptera", "Lepidoptera", "Hemiptera", "Hymenoptera",
    "Trichoptera", "Plecoptera", "Neuroptera", "Orthoptera",
]
SPECIES = {"EPFU": "Eptesicus fuscus", "MYLU": "Myotis lucifugus"}
COMPONENTS = {
    "Coleoptera": ["Carabidae", "Heteroceridae", "Hydrophilidae", "Staphylinidae", "Scarabaeidae", "Elateridae", "Coleomegilla_spp", "Harmonia_spp", "Phyllophaga_spp", "Silphidae", "Other_Coleoptera"],
    "Diptera": ["Culicidae_and_Chironomidae", "Muscidae", "Sarcophagidae", "Syrphidae", "Tachinidae", "Other_Diptera"],
    "Lepidoptera": ["Arctiidae", "Geometridae", "Lasiocampidae", "Noctuidae", "micromoth", "Sphingidae", "Other_Lepidoptera"],
    "Hemiptera": ["Corixidae", "Cicadellidae", "Miridae", "Other_Hemiptera"],
    "Hymenoptera": ["Braconidae", "Formicidae", "Ichneumonidae", "Other_Hymenoptera"],
    "Trichoptera": ["Trichoptera"],
    "Plecoptera": ["Plecoptera"],
    "Neuroptera": ["Chrysopidae", "Hemerobiidae"],
    "Orthoptera": ["Acrididae", "Gryllidae", "Other_Orthoptera"],
}
MODELS = ["U", "A", "D", "H", "C", "M", "S"]
COMPARATORS = ["A", "D", "H", "C", "M"]
EPSILONS = [.02, .01, .05]
SEASON_BINS = [(20, 23), (24, 27), (28, 31), (32, 36)]
METRICS = ["H2", "TV"]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def frame_records(frame: pd.DataFrame):
    # Convert numpy scalars, timestamps and any missing values to JSON values.
    return json.loads(frame.to_json(orient="records", date_format="iso"))


def write_tsv(path: Path, rows, columns=None) -> pd.DataFrame:
    frame = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows, columns=columns)
    frame.to_csv(path, sep="\t", index=False)
    return frame


def close(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    assert np.isfinite(values).all() and (values >= 0).all()
    total = values.sum(axis=-1, keepdims=True)
    assert (total > 0).all()
    result = values / total
    assert np.allclose(result.sum(axis=-1), 1, atol=1e-12, rtol=0)
    return result


def smooth(values: np.ndarray, epsilon: float) -> np.ndarray:
    return (1 - epsilon) * close(values) + epsilon / len(ORDERS)


def season_bin(week: int) -> str:
    for low, high in SEASON_BINS:
        if low <= week <= high:
            return f"{low:02d}-{high:02d}"
    raise AssertionError(f"Unadmitted week {week}")


def equal_site_weights(frame: pd.DataFrame) -> np.ndarray:
    assert len(frame) and frame.site.nunique()
    sizes = frame.groupby("site").size()
    weights = np.asarray([1 / (len(sizes) * sizes[s]) for s in frame.site], dtype=float)
    assert abs(weights.sum() - 1) < 1e-12
    # Each site must carry exactly one equal share irrespective of sample count.
    check = pd.Series(weights).groupby(frame.site.reset_index(drop=True)).sum()
    assert np.allclose(check.values, 1 / len(sizes), atol=1e-12, rtol=0)
    return weights


def source_admission(source_dir: Path, output_dir: Path):
    source_records = []
    for name, expected in SOURCES.items():
        path = source_dir / name
        observed = sha256(path)
        assert observed == expected, (name, observed, expected)
        source_records.append({"filename": name, "sha256": observed, "size_bytes": path.stat().st_size})

    metadata0 = pd.read_excel(source_dir / "ee_supp_mat.xlsx", sheet_name="table.s1.metadata")
    metadata = metadata0.drop_duplicates().copy()
    assert list(metadata.columns) == ["SampleID", "year", "Collection_Date", "julian_week", "Site_ID", "Species"]
    assert not metadata.SampleID.duplicated().any(), "Conflicting metadata for a SampleID"
    assert set(metadata.Species) <= set(SPECIES)
    assert metadata.notna().all().all()
    metadata["Collection_Date"] = pd.to_datetime(metadata.Collection_Date, errors="raise")
    metadata["year"] = metadata.year.astype(int)
    metadata["julian_week"] = metadata.julian_week.astype(int)
    taxonomy = pd.read_excel(source_dir / "ee_supp_mat.xlsx", sheet_name="table.s2.taxmat")
    sample_columns = [name for name in taxonomy if str(name).startswith("VTE_")]
    assert "incidence" in taxonomy and "incidence" not in sample_columns
    assert not taxonomy.OTU_ID.duplicated().any()
    all_counts = taxonomy[sample_columns].to_numpy(dtype=float)
    assert np.isfinite(all_counts).all() and (all_counts >= 0).all()
    assert np.equal(all_counts, np.floor(all_counts)).all()
    # Post-score, separately frozen source-taxon sensitivity; original code retained.
    excluded_taxon = taxonomy.family.eq("Cimicidae")
    assert int(excluded_taxon.sum()) == 1
    assert taxonomy.loc[excluded_taxon, "species"].iloc[0] == "Cimex adjunctus"
    assert taxonomy.loc[excluded_taxon, "OTU_ID"].iloc[0] == "OTU120"
    read_counts = np.stack([all_counts[taxonomy.order.eq(order) & ~excluded_taxon].sum(axis=0) for order in ORDERS], axis=1)
    incidence_counts = np.stack([(all_counts[taxonomy.order.eq(order) & ~excluded_taxon] > 0).sum(axis=0) for order in ORDERS], axis=1)
    sample_map = {name: i for i, name in enumerate(sample_columns)}

    trap = pd.read_csv(source_dir / "blacklight_with_meta_final_2024.csv")
    assert list(trap.columns[:8]) == ["BL_sample", "site", "date", "year", "week", "pair", "treatment", "bat_sp"]
    assert not trap.duplicated(["site", "year", "week"]).any(), "Nonunique trap context"
    assert not trap.BL_sample.duplicated().any(), "Duplicate trap ID"
    assert trap.notna().all().all()
    trap["trap_date"] = pd.to_datetime(trap.date, format="%m/%d/%y", errors="raise")
    assert (trap.trap_date.dt.year == trap.year).all(), "Trap year/date conflict"
    assert set(trap.treatment) <= {"treatment", "control"}
    primitive_columns = list(trap.columns[8:51])
    assert len(primitive_columns) == 43 and primitive_columns[-1] == "Isopoda"
    trap_values = trap[primitive_columns].to_numpy(dtype=float)
    assert np.isfinite(trap_values).all() and (trap_values >= 0).all()
    assert np.equal(trap_values, np.floor(trap_values)).all()
    assert np.array_equal(trap_values.sum(axis=1), trap.total.to_numpy()), "43 primitive bins do not sum to total"
    component_checks = {}
    trap_order_counts = []
    for order in ORDERS:
        values = trap[COMPONENTS[order]].sum(axis=1).to_numpy(dtype=float)
        if order in ORDERS[:5]:
            supplied = trap[f"total_{order.lower()}"].to_numpy(dtype=float)
            assert np.array_equal(values, supplied), f"Supplied {order} total differs from primitive bins"
            component_checks[order] = int(len(trap))
            values = supplied
        trap_order_counts.append(values)
    trap_order_counts = np.stack(trap_order_counts, axis=1)
    assert (trap_order_counts.sum(axis=1) <= trap.total.to_numpy()).all()
    for i, order in enumerate(ORDERS):
        trap[f"trap_count_{order}"] = trap_order_counts[:, i]
    trap["trap_matched_count"] = trap_order_counts.sum(axis=1)
    trap["trap_matched_fraction"] = np.divide(trap.trap_matched_count, trap.total,
                                              out=np.full(len(trap), np.nan), where=trap.total > 0)
    write_tsv(output_dir / "trap_coverage.tsv", trap[["BL_sample", "site", "year", "week", "date", "treatment", "bat_sp", "total", "trap_matched_count", "trap_matched_fraction"] + [f"trap_count_{o}" for o in ORDERS]])

    joined = metadata.merge(trap, how="left", left_on=["Site_ID", "year", "julian_week"],
                            right_on=["site", "year", "week"], validate="many_to_one", indicator=True)
    joined["date_gap_days"] = (joined.trap_date - joined.Collection_Date).dt.days
    sample_rows = []
    admitted_rows = []
    for _, row in joined.iterrows():
        sample = row.SampleID
        reasons = []
        if sample not in sample_map:
            reasons.append("no_otu_sample_column")
        if row.year != row.Collection_Date.year:
            reasons.append("metadata_year_date_conflict")
        if not 20 <= row.julian_week <= 36:
            reasons.append("outside_weeks20_36")
        if row["_merge"] != "both":
            reasons.append("no_literal_trap_context")
        elif abs(row.date_gap_days) > 7:
            reasons.append("date_gap_exceeds7days")

        record = {"SampleID": sample, "species": row.Species, "site": row.Site_ID,
                  "year": int(row.year), "week": int(row.julian_week),
                  "diet_date": row.Collection_Date, "trap_date": row.trap_date,
                  "BL_sample": row.BL_sample, "treatment": row.treatment,
                  "trap_site_species_label": row.bat_sp, "date_gap_days": row.date_gap_days}
        if sample in sample_map:
            j = sample_map[sample]
            read_total = float(all_counts[:, j].sum())
            otu_total = int((all_counts[:, j] > 0).sum())
            read_matched = float(read_counts[j].sum())
            otu_matched = int(incidence_counts[j].sum())
            record.update(source_read_total=read_total, matched_read_total=read_matched,
                          read_matched_fraction=read_matched / read_total if read_total else None,
                          source_otu_detections=otu_total, matched_otu_detections=otu_matched,
                          otu_matched_fraction=otu_matched / otu_total if otu_total else None)
            if read_matched <= 0 or otu_matched <= 0:
                reasons.append("nonpositive_matched_diet")
        if row["_merge"] == "both" and row.trap_matched_count <= 0:
            reasons.append("nonpositive_matched_trap")
        record["base_exclusion_reasons"] = ";".join(reasons)
        record["admitted_all_exact"] = not reasons
        record["admitted_treatment_only"] = not reasons and row.treatment == "treatment"
        sample_rows.append(record)
        if reasons:
            continue
        j = sample_map[sample]
        for i, order in enumerate(ORDERS):
            record[f"d_read_{order}"] = float(close(read_counts[j])[i])
            record[f"d_otu_{order}"] = float(close(incidence_counts[j])[i])
            record[f"a_{order}"] = float(row[f"trap_count_{order}"] / row.trap_matched_count)
            record[f"trap_count_{order}"] = float(row[f"trap_count_{order}"])
        record["trap_matched_count"] = float(row.trap_matched_count)
        admitted_rows.append(record)

    # Write sample coverage before context aggregation, preserving every rejection.
    write_tsv(output_dir / "sample_coverage.tsv", sample_rows)
    admitted = pd.DataFrame(admitted_rows)
    assert len(admitted), "No source-admitted diet sample"
    assert not admitted.SampleID.duplicated().any()
    contexts = []
    for (species, site, year, week), group in admitted.groupby(["species", "site", "year", "week"], sort=True):
        assert group.BL_sample.nunique() == 1, "One context must use one trap once"
        assert group.treatment.nunique() == 1
        record = {"context_id": f"{species}|{site}|{year}|{week:02d}", "species": species,
                  "site": site, "year": int(year), "week": int(week), "season_bin": season_bin(int(week)),
                  "treatment": group.treatment.iloc[0], "BL_sample": group.BL_sample.iloc[0],
                  "sample_ids": ";".join(sorted(group.SampleID)), "n_diet_samples": int(len(group)),
                  "min_date_gap_days": int(group.date_gap_days.min()), "max_date_gap_days": int(group.date_gap_days.max()),
                  "matched_read_total": float(group.matched_read_total.sum()),
                  "matched_otu_detections": int(group.matched_otu_detections.sum()),
                  "trap_matched_count": float(group.trap_matched_count.iloc[0])}
        for order in ORDERS:
            # Equal samples, not sums of reads across unequal-depth samples.
            record[f"d_read_{order}"] = float(group[f"d_read_{order}"].mean())
            record[f"d_otu_{order}"] = float(group[f"d_otu_{order}"].mean())
            # Resource counts/proportions are copied once, never summed over guano samples.
            assert group[f"a_{order}"].nunique() == 1
            record[f"a_{order}"] = float(group[f"a_{order}"].iloc[0])
            record[f"trap_count_{order}"] = float(group[f"trap_count_{order}"].iloc[0])
        contexts.append(record)
    context = pd.DataFrame(contexts)
    assert not context.context_id.duplicated().any()
    for prefix in ["d_read_", "d_otu_", "a_"]:
        assert np.allclose(context[[prefix + o for o in ORDERS]].sum(axis=1), 1, atol=1e-12, rtol=0)
    write_tsv(output_dir / "context_composition.tsv", context)

    support = []
    for cohort in ["treatment_only", "all_exact"]:
        current = context if cohort == "all_exact" else context[context.treatment.eq("treatment")]
        for (species, site), group in current.groupby(["species", "site"], sort=True):
            support.append({"cohort": cohort, "species": species, "site": site,
                            "n_contexts": len(group), "n_samples": int(group.n_diet_samples.sum()),
                            "n_years": group.year.nunique(), "years": ";".join(map(str, sorted(group.year.unique()))),
                            "eligible_loso_site": len(group) >= 5,
                            "n_forward_train_contexts": int(group.year.isin([2015, 2016]).sum()),
                            "n_forward_test_contexts": int(group.year.isin([2017, 2018]).sum()),
                            "treatment": group.treatment.iloc[0]})
    support_frame = write_tsv(output_dir / "site_support.tsv", support)
    coverage = pd.DataFrame(sample_rows)
    receipt = {
        "status": "ADMISSION_ONLY_NO_PREDICTION_SCORES",
        "sources": source_records, "orders": ORDERS, "trap_components": COMPONENTS,
        "source_taxon_exclusion": frame_records(taxonomy.loc[excluded_taxon, ["OTU_ID", "order", "family", "species"]]),
        "metadata_original_rows": len(metadata0), "metadata_exact_duplicates_removed": len(metadata0) - len(metadata),
        "metadata_unique_samples": len(metadata), "otu_rows_in_deposit": len(taxonomy),
        "explicit_vte_columns": len(sample_columns), "metadata_otu_intersection": int(metadata.SampleID.isin(sample_columns).sum()),
        "unmapped_otu_sample_ids": sorted(set(sample_columns) - set(metadata.SampleID)),
        "metadata_without_otu_ids": sorted(set(metadata.SampleID) - set(sample_columns)),
        "metadata_year_date_conflict_ids": metadata.loc[metadata.year != metadata.Collection_Date.dt.year, "SampleID"].tolist(),
        "trap_rows": len(trap), "trap_sites": trap.site.nunique(),
        "primitive_bin_sum_checks": len(trap), "five_order_component_checks": component_checks,
        "sample_exclusion_counts_nonexclusive": {reason: int(coverage.base_exclusion_reasons.str.split(";").apply(lambda v: reason in v).sum()) for reason in ["no_otu_sample_column", "metadata_year_date_conflict", "outside_weeks20_36", "no_literal_trap_context", "date_gap_exceeds7days", "nonpositive_matched_diet", "nonpositive_matched_trap"]},
        "all_exact_admitted_samples": len(admitted), "all_exact_contexts": len(context),
        "all_exact_unique_traps": context.BL_sample.nunique(),
        "treatment_admitted_samples": int(coverage.admitted_treatment_only.sum()),
        "treatment_contexts": int(context.treatment.eq("treatment").sum()),
        "site_support": frame_records(support_frame),
        "interpretation": "Pooled roost guano and local three-night trap samples in the same ordinal week. Matched-order conditional composition; no causal preference, biomass, individual specialization or vertical inference.",
        "same_study_series": True,
    }
    write_json(output_dir / "source_receipt.json", receipt)
    return context, receipt


def construct_splits(frame: pd.DataFrame, cohort: str, species: str):
    folds = []
    excluded = []
    counts = frame.groupby("site").size()
    eligible = counts[counts >= 5].index.tolist()
    for site, n in counts.items():
        if n < 5:
            excluded.append({"cohort": cohort, "species": species, "split": "leave_site_out", "site": site, "reason": "site_has_fewer_than5_contexts", "contexts": int(n)})
    for site in eligible:
        training = frame[frame.site.isin([s for s in eligible if s != site])].copy()
        testing = frame[frame.site.eq(site)].copy()
        if training.site.nunique() < 3:
            excluded.append({"cohort": cohort, "species": species, "split": "leave_site_out", "site": site, "reason": "fewer_than3_other_training_sites", "contexts": len(testing)})
            continue
        assert set(training.site).isdisjoint(testing.site)
        folds.append(("leave_site_out", site, training, testing))

    earlier = frame[frame.year.isin([2015, 2016])].copy()
    later = frame[frame.year.isin([2017, 2018])].copy()
    earlier_counts = earlier.groupby("site").size()
    training_sites = earlier_counts[earlier_counts >= 3].index.tolist()
    training = earlier[earlier.site.isin(training_sites)].copy()
    for site, group in later.groupby("site", sort=True):
        if len(group) < 3 or len(training_sites) < 3:
            excluded.append({"cohort": cohort, "species": species, "split": "forward_2015_2016_to_2017_2018", "site": site, "reason": "test_site_fewer_than3_contexts" if len(group) < 3 else "fewer_than3_training_sites_with3_contexts", "contexts": len(group)})
            continue
        assert training.year.max() < group.year.min()
        folds.append(("forward_2015_2016_to_2017_2018", site, training.copy(), group.copy()))
    return folds, excluded


def predictions_and_scores(context: pd.DataFrame, output_dir: Path, freeze_sha: str, admission_receipt: dict):
    predictions = []
    supports = []
    excluded = []
    model_parameters = []
    numeric_checks = 0
    max_numeric_error = 0.0
    for cohort in ["treatment_only", "all_exact"]:
        cohort_frame = context if cohort == "all_exact" else context[context.treatment.eq("treatment")]
        for species, frame in cohort_frame.groupby("species", sort=True):
            folds, skipped = construct_splits(frame, cohort, species)
            excluded.extend(skipped)
            for split, held_site, training, testing in folds:
                assert set(training.context_id).isdisjoint(testing.context_id)
                weights = equal_site_weights(training)
                a_train = training[["a_" + o for o in ORDERS]].to_numpy(dtype=float)
                a_test = testing[["a_" + o for o in ORDERS]].to_numpy(dtype=float)
                for measurement, prefix in [("reads", "d_read_"), ("otu_incidence", "d_otu_")]:
                    d_train = training[[prefix + o for o in ORDERS]].to_numpy(dtype=float)
                    d_test = testing[[prefix + o for o in ORDERS]].to_numpy(dtype=float)
                    assert np.allclose(d_train.sum(axis=1), 1, atol=1e-12, rtol=0)
                    for epsilon in EPSILONS:
                        key = {"cohort": cohort, "species": species, "measurement": measurement,
                               "split": split, "held_site": held_site, "epsilon": epsilon}
                        d_baseline = smooth(weights @ d_train, epsilon)
                        # The unsmoothed Hellinger-risk minimizer for the fixed
                        # weighted training targets is the closed square of
                        # the weighted mean square-root composition.
                        h_baseline = smooth(close(np.square(weights @ np.sqrt(d_train))), epsilon)
                        log_ratio = weights @ (np.log(smooth(d_train, epsilon)) - np.log(smooth(a_train, epsilon)))
                        # Multiplicative scaling cancels on closure and avoids overflow.
                        correction = np.exp(log_ratio - log_ratio.max())
                        seasonal = {}
                        seasonal_sites = {}
                        for bin_name in [f"{lo:02d}-{hi:02d}" for lo, hi in SEASON_BINS]:
                            in_bin = training[training.season_bin.eq(bin_name)]
                            seasonal_sites[bin_name] = int(in_bin.site.nunique())
                            if in_bin.site.nunique() >= 2:
                                seasonal[bin_name] = smooth(equal_site_weights(in_bin) @ in_bin[[prefix + o for o in ORDERS]].to_numpy(dtype=float), epsilon)
                            else:
                                seasonal[bin_name] = d_baseline.copy()
                        fallback = sum(seasonal_sites[b] < 2 for b in testing.season_bin)
                        supports.append({**key, "n_training_sites": training.site.nunique(), "n_training_contexts": len(training),
                                         "n_test_contexts": len(testing), "n_training_diet_samples": int(training.n_diet_samples.sum()),
                                         "n_test_diet_samples": int(testing.n_diet_samples.sum()),
                                         "training_sites": ";".join(sorted(training.site.unique())),
                                         "training_context_ids": ";".join(sorted(training.context_id)),
                                         "test_context_ids": ";".join(sorted(testing.context_id)),
                                         "seasonal_fallback_test_contexts": int(fallback),
                                         "seasonal_bin_training_sites": json.dumps(seasonal_sites, sort_keys=True)})
                        for i, order in enumerate(ORDERS):
                            model_parameters.append({**key, "order": order, "D": float(d_baseline[i]), "H": float(h_baseline[i]),
                                                     "mean_log_diet_trap_ratio": float(log_ratio[i]),
                                                     **{f"C_{b}": float(v[i]) for b, v in seasonal.items()}})
                        for j, row in enumerate(testing.itertuples(index=False)):
                            observed = d_test[j]
                            a = smooth(a_test[j], epsilon)
                            forecasts = {"U": np.full(len(ORDERS), 1 / len(ORDERS)), "A": a,
                                         "D": d_baseline, "H": h_baseline, "C": seasonal[row.season_bin],
                                         "M": (a + d_baseline) / 2, "S": close(a * correction)}
                            for model in MODELS:
                                forecast = forecasts[model]
                                sum_error = abs(float(forecast.sum()) - 1)
                                assert sum_error < 1e-12 and np.isfinite(forecast).all() and (forecast > 0).all()
                                h2_affinity = 1 - float(np.sqrt(observed * forecast).sum())
                                h2_euclidean = float(np.square(np.sqrt(observed) - np.sqrt(forecast)).sum() / 2)
                                loss_error = abs(h2_affinity - h2_euclidean)
                                assert loss_error < 1e-12
                                h2 = max(0.0, h2_affinity)
                                tv = float(np.abs(observed - forecast).sum() / 2)
                                assert -1e-12 <= h2 <= 1 + 1e-12 and 0 <= tv <= 1 + 1e-12
                                numeric_checks += 2
                                max_numeric_error = max(max_numeric_error, sum_error, loss_error)
                                predictions.append({**key, "context_id": row.context_id, "year": row.year, "week": row.week,
                                                    "season_bin": row.season_bin, "BL_sample": row.BL_sample,
                                                    "n_diet_samples": row.n_diet_samples,
                                                    "C_fallback_to_D": seasonal_sites[row.season_bin] < 2,
                                                    "model": model, "H2": h2, "TV": tv,
                                                    **{"observed_" + order: float(observed[i]) for i, order in enumerate(ORDERS)},
                                                    **{"predicted_" + order: float(forecast[i]) for i, order in enumerate(ORDERS)}})

    assert predictions, "No scorable folds"
    scored = write_tsv(output_dir / "held_predictions.tsv", predictions)
    write_tsv(output_dir / "fold_support.tsv", supports)
    write_tsv(output_dir / "skipped_folds.tsv", excluded, columns=["cohort", "species", "split", "site", "reason", "contexts"])
    write_tsv(output_dir / "fitted_parameters.tsv", model_parameters)
    keys = ["cohort", "species", "measurement", "split", "epsilon"]
    assert not scored.duplicated(keys + ["held_site", "context_id", "model"]).any()
    assert scored.groupby(keys + ["held_site", "context_id"]).model.nunique().eq(len(MODELS)).all()
    site_scores = scored.groupby(keys + ["held_site", "model"], as_index=False).agg(
        H2=("H2", "mean"), TV=("TV", "mean"), n_test_contexts=("context_id", "nunique"))
    write_tsv(output_dir / "held_site_scores.tsv", site_scores)
    summary = site_scores.groupby(keys + ["model"], as_index=False).agg(
        H2=("H2", "mean"), TV=("TV", "mean"), n_held_sites=("held_site", "nunique"), n_test_contexts=("n_test_contexts", "sum"))
    write_tsv(output_dir / "summary_scores.tsv", summary)
    comparisons = []
    deletions = []
    site_gains = []
    for values, group in site_scores.groupby(keys, sort=True):
        key = dict(zip(keys, values))
        for metric in METRICS:
            pivot = group.pivot(index="held_site", columns="model", values=metric)
            assert pivot.notna().all().all()
            for baseline in COMPARATORS:
                gain = pivot[baseline] - pivot["S"]
                deleted_gains = []
                for site in pivot.index:
                    site_gains.append({**key, "metric": metric, "baseline": baseline, "held_site": site,
                                       "baseline_loss": float(pivot.loc[site, baseline]), "S_loss": float(pivot.loc[site, "S"]),
                                       "gain_baseline_minus_S": float(gain.loc[site])})
                    if len(pivot) >= 2:
                        deleted = gain.drop(site)
                        deleted_gains.append(float(deleted.mean()))
                        deletions.append({**key, "metric": metric, "baseline": baseline, "deleted_scored_site": site,
                                          "n_remaining_sites": len(deleted), "gain_baseline_minus_S": float(deleted.mean()),
                                          "refitted": False})
                baseline_mean = float(pivot[baseline].mean())
                s_mean = float(pivot["S"].mean())
                wins = int((gain > 1e-12).sum())
                comparisons.append({**key, "metric": metric, "baseline": baseline,
                                    "baseline_mean_loss": baseline_mean, "S_mean_loss": s_mean,
                                    "gain_baseline_minus_S": baseline_mean - s_mean,
                                    "relative_loss_reduction_percent": 100 * (baseline_mean - s_mean) / baseline_mean if baseline_mean else None,
                                    "n_held_sites": len(pivot), "S_site_wins": wins, "S_site_ties": int((gain.abs() <= 1e-12).sum()),
                                    "delete_one_min_gain": min(deleted_gains) if deleted_gains else None,
                                    "delete_one_max_gain": max(deleted_gains) if deleted_gains else None,
                                    "all_score_deletions_positive": bool(deleted_gains and min(deleted_gains) > 1e-12),
                                    "descriptive_support_vs_this_baseline": bool(len(pivot) >= 5 and wins > len(pivot) / 2 and deleted_gains and min(deleted_gains) > 1e-12)})
    comparisons = write_tsv(output_dir / "model_comparisons.tsv", comparisons)
    write_tsv(output_dir / "site_gains.tsv", site_gains)
    write_tsv(output_dir / "score_delete_one.tsv", deletions)
    gate = comparisons.groupby(keys + ["metric"], as_index=False).agg(
        all_five_baselines_supported=("descriptive_support_vs_this_baseline", "all"),
        n_held_sites=("n_held_sites", "first"))
    write_tsv(output_dir / "descriptive_support.tsv", gate)

    # Read back saved predictions and independently recompute the vector losses.
    replay = pd.read_csv(output_dir / "held_predictions.tsv", sep="\t")
    obs = replay[["observed_" + order for order in ORDERS]].to_numpy(dtype=float)
    pred = replay[["predicted_" + order for order in ORDERS]].to_numpy(dtype=float)
    h2_replay = np.square(np.sqrt(obs) - np.sqrt(pred)).sum(axis=1) / 2
    tv_replay = np.abs(obs - pred).sum(axis=1) / 2
    replay_error = max(float(np.max(np.abs(h2_replay - replay.H2))), float(np.max(np.abs(tv_replay - replay.TV))))
    assert replay_error < 1e-12
    primary = summary[summary.cohort.eq("treatment_only") & summary.measurement.eq("reads") & summary.epsilon.eq(.02)]
    primary_comparisons = comparisons[comparisons.cohort.eq("treatment_only") & comparisons.measurement.eq("reads") & comparisons.epsilon.eq(.02)]
    result = {
        "status": "FIXED_PROTOCOL_PREDICTIONS_COMPLETED",
        "freeze_sha": freeze_sha, "code_sha256": sha256(Path(__file__)),
        "extension_protocol_sha256": sha256(Path(__file__).with_name("CIMICIDAE_SENSITIVITY_PROTOCOL.md")),
        "post_original_score_sensitivity": True,
        "protocol_sha256": sha256(Path(__file__).with_name("PROTOCOL.md")) if Path(__file__).with_name("PROTOCOL.md").exists() else None,
        "sources": admission_receipt["sources"], "orders": ORDERS,
        "n_prediction_rows": len(scored), "n_fold_settings": len(supports),
        "numeric_formula_checks": numeric_checks, "numeric_max_error": max_numeric_error,
        "saved_prediction_replay_max_error": replay_error,
        "checks_are_biological_replications": False,
        "primary_scores": frame_records(primary), "primary_comparisons": frame_records(primary_comparisons),
        "interpretation": admission_receipt["interpretation"],
    }
    write_json(output_dir / "result.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--admission-only", action="store_true")
    parser.add_argument("--freeze-sha", default=None)
    args = parser.parse_args()
    if not args.admission_only:
        parser.error("Prediction requires --freeze-sha with the pre-score protocol commit") if not args.freeze_sha else None
        assert re.fullmatch(r"[0-9a-f]{40}", args.freeze_sha), "Expected a full frozen protocol commit SHA"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    environment = {"python": sys.version, "platform": platform.platform(),
                   "packages": {name: importlib.metadata.version(name) for name in ["numpy", "pandas", "openpyxl"]},
                   "argv": sys.argv, "admission_only": args.admission_only,
                   "code_sha256": sha256(Path(__file__))}
    write_json(args.output_dir / "python_environment.json", environment)
    context, receipt = source_admission(args.source_dir, args.output_dir)
    if args.admission_only:
        print(json.dumps({"status": receipt["status"], "all_exact_contexts": receipt["all_exact_contexts"],
                          "treatment_contexts": receipt["treatment_contexts"], "output_dir": str(args.output_dir)}, indent=2))
        return
    result = predictions_and_scores(context, args.output_dir, args.freeze_sha, receipt)
    print(json.dumps({"status": result["status"], "prediction_rows": result["n_prediction_rows"],
                      "fold_settings": result["n_fold_settings"], "output_dir": str(args.output_dir)}, indent=2))


if __name__ == "__main__":
    main()
