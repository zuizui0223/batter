"""B60C: fixed B58H forecast aggregation, without fitting or new random draws.

CLI: python stage_b60c_fixed_forecast_trait_transfer.py ATLAS_ZIP OUTPUT_DIR
See STAGE_B60C_FIXED_FORECAST_TRAIT_TRANSFER_PROTOCOL.md for frozen estimands.
"""
from __future__ import annotations

import hashlib
import io
import json
import os
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd


ARCHIVE_SHA = "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1"
ARCHIVE_BYTES = 41876971
MEMBERS = {
    "fruit_held_area_forecasts.csv.gz": "502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437",
    "nectar_secondary_held_area_forecasts.csv.gz": "b7df0d68116970a40f189ac7559094d624ad68e080b2449951551c9a66acf8a1",
    "source_taxon_catalogue.csv": "4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c",
    "result.json": "2bbca223bae655da275078ab4d1c9dfdca0831d2afdd585b14e887144c0eb802",
}
EXPECTED_WING = {
    "artibeus jamaicensis", "artibeus lituratus", "carollia brevicauda",
    "carollia perspicillata", "chiroderma villosum", "glossophaga soricina",
    "sturnira lilium", "sturnira ludovici",
}
MODELS = ("CF", "CFR")
TRAITS = ("AR", "WL_N_m2")
MIN_GROUPS = 8
TOL = 1e-12


def require(condition, message):
    if not bool(condition):
        raise AssertionError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def native(value):
    if isinstance(value, dict):
        return {str(k): native(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [native(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def write_json(path, value):
    path.write_text(json.dumps(native(value), indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_csv(path, table):
    compression = {"method": "gzip", "mtime": 0} if path.suffix == ".gz" else None
    table.to_csv(path, index=False, float_format="%.17g", compression=compression)


def read_inputs(path):
    raw = path.read_bytes()
    require(len(raw) == ARCHIVE_BYTES, "B58V archive byte count")
    require(sha(raw) == ARCHIVE_SHA, "B58V archive SHA-256")
    payload = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        require(archive.testzip() is None, "B58V ZIP CRC")
        for basename, expected in MEMBERS.items():
            candidates = [x for x in archive.namelist() if Path(x).name == basename]
            require(len(candidates) == 1, f"unique archive member: {basename}")
            data = archive.read(candidates[0])
            require(sha(data) == expected, f"member SHA-256: {basename}")
            payload[basename] = data
    fruit = pd.read_csv(io.BytesIO(payload["fruit_held_area_forecasts.csv.gz"]), compression="gzip")
    nectar = pd.read_csv(io.BytesIO(payload["nectar_secondary_held_area_forecasts.csv.gz"]), compression="gzip")
    catalogue = pd.read_csv(io.BytesIO(payload["source_taxon_catalogue.csv"]))
    old = json.loads(payload["result.json"])
    require(old["source_receipts"]["b58h.zip"]["archive_sha256"] ==
            "ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937", "B58H source receipt")
    catalogue["key"] = catalogue.species.str.lower().str.replace("_", " ", regex=False).str.strip()
    require(catalogue.key.is_unique and catalogue.key.notna().all(), "unique catalogue key")
    require(len(catalogue) == 1141, "source taxon count")
    for label, table, shape in (("fruit", fruit, (802, 14, 58, 11)),
                                ("nectar_secondary", nectar, (677, 16, 44, 10))):
        require(not table.duplicated(["bat", "area"]).any(), f"unique {label} species-area")
        require(table.groupby("area").level2.nunique().eq(1).all(), f"unique {label} area group")
        require((len(table), table.bat.nunique(), table.area.nunique(), table.level2.nunique()) == shape,
                f"{label} source dimensions")
        require(np.isfinite(table[["mapped_fraction", *MODELS]]).all().all(), f"finite {label} weights")
        require(table.mapped_fraction.between(0, 1).all(), f"{label} observed fraction bounds")
        require(set(table.bat) <= set(catalogue.key), f"exact {label} catalogue joins")
    receipts = {
        "archive_artifact_id": 15977111477, "archive_bytes": len(raw), "archive_sha256": sha(raw),
        "members": MEMBERS, "zip_crc": "PASS", "b58h_artifact_id": 15972125669,
        "b58h_archive_sha256": old["source_receipts"]["b58h.zip"]["archive_sha256"],
        "analysis_sha256": sha(Path(__file__).read_bytes()),
        "workflow_commit": os.environ.get("GITHUB_SHA"),
        "protocol_commit": os.environ.get("B60C_PROTOCOL_COMMIT"),
    }
    protocol = Path(__file__).with_name("STAGE_B60C_FIXED_FORECAST_TRAIT_TRANSFER_PROTOCOL.md")
    if protocol.is_file():
        receipts["protocol_sha256"] = sha(protocol.read_bytes())
    return fruit, nectar, catalogue, old, receipts


def source_raw_replay(table, old, label):
    work = table[["bat", "area", "level2"]].copy()
    result = {"status": "PASS", "hierarchy": "equal level2; equal eligible species within level2; equal areas within species-level2"}
    for model in MODELS:
        work[model] = (table[model] - table.mapped_fraction) ** 2
        require(np.allclose(work[model], table[model + "_loss"], atol=TOL, rtol=0), f"{label} saved {model} losses")
        by_species_fold = work.groupby(["level2", "bat"])[model].mean()
        by_fold = by_species_fold.groupby(level="level2").mean()
        observed = float(by_fold.mean())
        expected = float(old["resource"][label][model + "_MSE"])
        require(abs(observed - expected) < TOL, f"{label} original {model} MSE")
        result[model + "_MSE"] = observed
        result[model + "_expected"] = expected
        result[model + "_abs_error"] = abs(observed - expected)
    result["species_fold_pairs"] = len(by_species_fold)
    result["groups"] = len(by_fold)
    return result


def roster_support(table, catalogue):
    area_sets = table.groupby("area").bat.agg(set)
    common = sorted(set.intersection(*area_sets.tolist()))
    traits = catalogue.set_index("key").loc[common]
    valid = np.isfinite(traits[list(TRAITS)]).all(axis=1) & (traits[list(TRAITS)] > 0).all(axis=1)
    wing = sorted(traits.index[valid])
    support = {
        "available_rows": len(table), "available_species": table.bat.nunique(),
        "areas": len(area_sets), "groups": table.level2.nunique(),
        "complete_all_area_roster": common, "composition_species": len(common),
        "excluded_incomplete_species": sorted(set(table.bat) - set(common)),
        "wing_roster": wing, "wing_species": len(wing),
        "wing_genera": traits.loc[wing, "genus"].nunique(),
        "complete_EO_CD_species_in_full_cohort": int((np.isfinite(catalogue.set_index("key").loc[sorted(set(table.bat)), ["EO", "CD"]]).all(axis=1)
                                                        & (catalogue.set_index("key").loc[sorted(set(table.bat)), ["EO", "CD"]] > 0).all(axis=1)).sum()),
    }
    for name, roster in (("composition", common), ("wing", wing)):
        sub = table[table.bat.isin(roster)]
        support[name + "_observed_nonempty_areas"] = int(sub.groupby("area").mapped_fraction.sum().gt(0).sum())
        groups = []
        multi_areas = 0
        distinct_trait_areas = 0
        for (group, area), rows in sub.groupby(["level2", "area"]):
            positive = rows.loc[rows.mapped_fraction > 0, "bat"].tolist()
            multi_areas += int(len(positive) >= 2)
            if name == "wing" and len(positive) >= 2:
                v = traits.loc[positive, list(TRAITS)].to_numpy(float)
                if np.any(np.ptp(v, axis=0) > 0):
                    distinct_trait_areas += 1
                    groups.append(int(group))
        support[name + "_observed_multispecies_areas"] = multi_areas
        positive_rows = sub[sub.mapped_fraction > 0]
        support[name + "_observed_nonempty_groups"] = sorted(map(int, positive_rows.level2.unique()))
        if name == "wing":
            support["wing_informative_areas"] = distinct_trait_areas
            support["wing_informative_groups"] = sorted(set(groups))
    return common, wing, support


def q_from_weights(weights, z, distance):
    total = float(weights.sum())
    if total <= 0:
        return np.nan, np.nan
    p = weights / total
    q = float(p @ distance @ p)
    mean = p @ z
    variance_q = float(2 * np.mean(p @ ((z - mean) ** 2)))
    require(q >= -TOL, "nonnegative Q")
    require(abs(q - variance_q) < TOL, "Rao pair/variance identity")
    return q, abs(q - variance_q)


def endpoint_summary(area, endpoint, eligible, cf_column, cfr_column):
    records = []
    for group, rows in area.groupby("level2", sort=True):
        use = rows[eligible.loc[rows.index]]
        failed = use[[cf_column, cfr_column]].isna().any(axis=1)
        status = "NO_OBSERVED_WEIGHT" if len(use) == 0 else ("PREDICTION_DEGENERACY" if failed.any() else "DESCRIPTIVE")
        cf = float(use[cf_column].mean()) if len(use) and not failed.any() else np.nan
        cfr = float(use[cfr_column].mean()) if len(use) and not failed.any() else np.nan
        records.append({"endpoint": endpoint, "level2": int(group), "all_areas": len(rows),
                        "eligible_areas": len(use), "degenerate_areas": int(failed.sum()),
                        "status": status, "CF_error": cf, "CFR_error": cfr, "gain": cf - cfr})
    group_table = pd.DataFrame(records)
    use = group_table[group_table.eligible_areas > 0]
    failures = int(use.degenerate_areas.sum())
    summary = {"status": "PREDICTION_DEGENERACY" if failures else "DESCRIPTIVE",
               "areas": int(eligible.sum()), "groups": len(use), "degenerate_areas": failures,
               "CF_error": None, "CFR_error": None, "gain": None,
               "relative_error_reduction": None, "positive_groups": None,
               "leave_one_group_gain_range": None, "p_value": None, "confidence_interval": None}
    if len(use) == 0:
        summary["status"] = "NO_OBSERVED_WEIGHT"
    elif not failures:
        cf, cfr = float(use.CF_error.mean()), float(use.CFR_error.mean())
        gains = use.gain.to_numpy(float)
        deleted = [(gains.sum() - x) / (len(gains) - 1) for x in gains] if len(gains) > 1 else []
        summary.update(CF_error=cf, CFR_error=cfr, gain=float(gains.mean()),
                       relative_error_reduction=(cf - cfr) / cf if cf > 0 else None,
                       positive_groups=int((gains > 0).sum()),
                       leave_one_group_gain_range=[min(deleted), max(deleted)] if deleted else None)
    return summary, group_table


def run(source, out):
    out.mkdir(parents=True, exist_ok=True)
    fruit, nectar, catalogue, old, receipts = read_inputs(source)
    common, wing, fruit_support = roster_support(fruit, catalogue)
    _, _, nectar_support = roster_support(nectar, catalogue)
    require(len(common) == 12 and set(wing) == EXPECTED_WING, "frozen fruit 12/8 rosters")
    require(fruit_support["wing_genera"] == 5, "fruit five genera")
    require(fruit_support["excluded_incomplete_species"] == ["carollia castanea", "vampyriscus nymphaea"], "excluded fruit taxa")
    require(fruit_support["wing_informative_areas"] == 27, "27 informative fruit areas")
    require(fruit_support["wing_informative_groups"] == [79, 80, 82, 83, 84, 85], "six informative fruit groups")
    require(nectar_support["composition_species"] == 7 and nectar_support["wing_species"] == 5, "nectar support rosters")
    require(nectar_support["wing_observed_nonempty_areas"] == 20 and nectar_support["wing_observed_multispecies_areas"] == 19,
            "nectar nonempty/multispecies areas")
    support = {"fruit": fruit_support, "nectar_secondary_support_only": nectar_support,
               "minimum_informative_geographic_groups": MIN_GROUPS,
               "primary_status_before_scores": "SUPPORT_STOP"}
    require(len(fruit_support["wing_informative_groups"]) < MIN_GROUPS, "pre-score support stop retained")
    write_json(out / "support_census.json", support)
    write_json(out / "source_receipts.json", receipts)

    # The following receipt replays already-published raw scores, not a new nectar endpoint.
    replay = {"fruit": source_raw_replay(fruit, old, "fruit"),
              "nectar_secondary": source_raw_replay(nectar, old, "nectar_secondary")}
    write_json(out / "original_raw_mse_replay.json", replay)

    valid_source = np.isfinite(catalogue[list(TRAITS)]).all(axis=1) & (catalogue[list(TRAITS)] > 0).all(axis=1)
    trait_rows = catalogue.loc[valid_source, ["key", "species", "family", "genus", *TRAITS]].copy()
    require(len(trait_rows) == 264, "264 source wing taxa")
    log_traits = np.log(trait_rows[list(TRAITS)].to_numpy(float))
    mu, sd = log_traits.mean(axis=0), log_traits.std(axis=0, ddof=0)
    require((sd > 0).all(), "positive source SD")
    for k, trait in enumerate(TRAITS):
        trait_rows["log_" + trait] = log_traits[:, k]
        trait_rows["z_" + trait] = (log_traits[:, k] - mu[k]) / sd[k]
    trait_rows["in_fruit_full_cohort"] = trait_rows.key.isin(fruit.bat)
    trait_rows["in_composition_roster"] = trait_rows.key.isin(common)
    trait_rows["in_wing_roster"] = trait_rows.key.isin(wing)
    write_csv(out / "wing_trait_rows.csv", trait_rows)
    scale = pd.DataFrame({"trait": TRAITS, "transform": "natural_log", "n": 264,
                          "mean": mu, "population_sd": sd, "ddof": 0})
    write_csv(out / "wing_standardization.csv", scale)
    z = trait_rows.set_index("key").loc[wing, ["z_" + t for t in TRAITS]].to_numpy(float)
    distance = ((z[:, None, :] - z[None, :, :]) ** 2).mean(axis=2)
    require(np.allclose(np.diag(distance), 0, atol=0, rtol=0), "zero distance diagonal")
    distances = pd.DataFrame(distance, columns=wing)
    distances.insert(0, "bat", wing)
    write_csv(out / "wing_distance_matrix.csv", distances)
    roster = catalogue.set_index("key").loc[sorted(fruit.bat.unique())].reset_index()
    roster["composition_roster"] = roster.key.isin(common)
    roster["wing_roster"] = roster.key.isin(wing)
    write_csv(out / "fruit_roster.csv", roster)

    processed = fruit[["bat", "area", "level2", "mapped_fraction", *MODELS]].copy()
    processed["composition_roster"] = processed.bat.isin(common)
    processed["wing_roster"] = processed.bat.isin(wing)
    for model in MODELS:
        processed[model + "_projected"] = processed[model].clip(0, 1)
        processed[model + "_raw_squared_error"] = (processed[model] - processed.mapped_fraction) ** 2
        processed[model + "_projected_squared_error"] = (processed[model + "_projected"] - processed.mapped_fraction) ** 2
    projection = []
    for roster_name, select in (("available_full_cohort_variable_roster", np.ones(len(processed), dtype=bool)),
                                ("composition_fixed12", processed.composition_roster),
                                ("wing_fixed8", processed.wing_roster)):
        for model in MODELS:
            raw = processed.loc[select, model].to_numpy(float)
            below, above = raw < 0, raw > 1
            projection.append({"roster": roster_name, "model": model, "n_values": len(raw),
                               "below_zero_count": int(below.sum()), "above_one_count": int(above.sum()),
                               "below_zero_fraction": float(below.mean()), "above_one_fraction": float(above.mean()),
                               "added_at_lower_bound": float(-raw[below].sum()),
                               "removed_at_upper_bound": float((raw[above] - 1).sum()),
                               "raw_min": float(raw.min()), "raw_max": float(raw.max())})
    projection = pd.DataFrame(projection)
    write_csv(out / "projection_audit.csv", projection)
    for roster_name, select in (("composition", processed.composition_roster), ("wing", processed.wing_roster)):
        for label, weight_col in (("observed", "mapped_fraction"), ("CF", "CF_projected"), ("CFR", "CFR_projected")):
            denominator = processed.loc[select].groupby("area")[weight_col].transform("sum")
            processed.loc[select, roster_name + "_p_" + label] = (
                processed.loc[select, weight_col] / denominator.where(denominator > 0))
    write_csv(out / "processed_forecasts.csv.gz", processed)

    area_records, coverage_records, variance_errors = [], [], []
    for (group, area_name), all_rows in processed.groupby(["level2", "area"], sort=True):
        rows = all_rows.set_index("bat")
        comp = rows.loc[common]
        wrows = rows.loc[wing]
        record = {"level2": int(group), "area": area_name, "composition_species": len(comp),
                  "wing_species": len(wrows), "available_full_species": len(rows),
                  "full14_complete": len(rows) == 14,
                  "composition_positive_observed_species": int(comp.mapped_fraction.gt(0).sum()),
                  "wing_positive_observed_species": int(wrows.mapped_fraction.gt(0).sum())}
        weights = {}
        for label, column in (("observed", "mapped_fraction"), ("CF", "CF_projected"), ("CFR", "CFR_projected")):
            cw, ww = comp[column].to_numpy(float), wrows[column].to_numpy(float)
            cm, wm = float(cw.sum()), float(ww.sum())
            weights[label] = (cw, ww)
            record["composition_mass_" + label] = cm
            record["wing_mass_" + label] = wm
            q, difference = q_from_weights(ww, z, distance)
            record["wing_Q_" + label] = q
            if np.isfinite(difference):
                variance_errors.append(difference)
            coverage_records.append({"level2": int(group), "area": area_name, "weights": label,
                                     "wing_mass": wm, "composition12_mass": cm,
                                     "wing_fraction_of_composition12_mass": wm / cm if cm > 0 else np.nan,
                                     "full14_complete": len(rows) == 14,
                                     "full14_mass": float(rows[column].sum()) if len(rows) == 14 else np.nan,
                                     "wing_fraction_of_full14_mass": wm / float(rows[column].sum())
                                     if len(rows) == 14 and rows[column].sum() > 0 else np.nan})
        for model in MODELS:
            record["composition_mass_raw_" + model] = float(comp[model].sum())
            record["wing_mass_raw_" + model] = float(wrows[model].sum())
            record["mass_error_" + model] = (record["composition_mass_" + model] - record["composition_mass_observed"]) ** 2
            co, _ = weights["observed"]
            cp, _ = weights[model]
            record["composition_degenerate_" + model] = bool(co.sum() > 0 and cp.sum() <= 0)
            record["wing_degenerate_" + model] = bool(record["wing_mass_observed"] > 0 and record["wing_mass_" + model] <= 0)
            record["hellinger_error_" + model] = (float(0.5 * np.sum((np.sqrt(cp / cp.sum()) - np.sqrt(co / co.sum())) ** 2))
                                                    if co.sum() > 0 and cp.sum() > 0 else np.nan)
            record["wing_Q_error_" + model] = (record["wing_Q_" + model] - record["wing_Q_observed"]) ** 2
            for kind in ("raw", "projected"):
                record["species_mse_" + kind + "_" + model] = float(comp[model + "_" + kind + "_squared_error"].mean())
        record["composition_observed_empty"] = record["composition_mass_observed"] == 0
        record["wing_observed_empty"] = record["wing_mass_observed"] == 0
        area_records.append(record)
    area = pd.DataFrame(area_records)
    require(len(area) == 58, "all 58 areas retained")
    for model in MODELS:
        finite = area["hellinger_error_" + model].dropna()
        require(finite.between(-TOL, 1 + TOL).all(), f"{model} Hellinger bounds")
    write_csv(out / "area_endpoints.csv", area)
    coverage = pd.DataFrame(coverage_records)
    require(coverage.wing_fraction_of_composition12_mass.dropna().between(-TOL, 1 + TOL).all(), "coverage subset bound")
    write_csv(out / "mass_coverage.csv", coverage)

    summaries, group_tables = {}, []
    for endpoint, eligible, cf_col, cfr_col in (
        ("mapped_mass_fixed12", pd.Series(True, index=area.index), "mass_error_CF", "mass_error_CFR"),
        ("hellinger_composition_fixed12", area.composition_mass_observed > 0, "hellinger_error_CF", "hellinger_error_CFR"),
        ("regional_wing_Q_fixed8", area.wing_mass_observed > 0, "wing_Q_error_CF", "wing_Q_error_CFR"),
    ):
        summaries[endpoint], group_table = endpoint_summary(area, endpoint, eligible, cf_col, cfr_col)
        group_tables.append(group_table)
    write_csv(out / "group_errors.csv", pd.concat(group_tables, ignore_index=True))

    decomp_rows, decomposition = [], {}
    max_decomposition_error = 0.0
    for kind in ("raw", "projected"):
        for group, rows in area.groupby("level2", sort=True):
            for stratum, take in (("all", pd.Series(True, index=rows.index)),
                                  ("observed_roster_empty", rows.composition_observed_empty),
                                  ("observed_roster_nonempty", ~rows.composition_observed_empty)):
                sub = rows[take]
                cf_sum = float(sub["species_mse_" + kind + "_CF"].sum())
                cfr_sum = float(sub["species_mse_" + kind + "_CFR"].sum())
                decomp_rows.append({"kind": kind, "level2": int(group), "stratum": stratum,
                                    "stratum_areas": len(sub), "group_all_areas": len(rows),
                                    "CF_contribution": cf_sum / len(rows), "CFR_contribution": cfr_sum / len(rows),
                                    "gain_contribution": (cf_sum - cfr_sum) / len(rows),
                                    "CF_conditional_group_mse": cf_sum / len(sub) if len(sub) else np.nan,
                                    "CFR_conditional_group_mse": cfr_sum / len(sub) if len(sub) else np.nan})
    decomp = pd.DataFrame(decomp_rows)
    write_csv(out / "zero_nonzero_mse_decomposition.csv", decomp)
    for kind, rows in decomp.groupby("kind", sort=True):
        means = rows.groupby("stratum")[["CF_contribution", "CFR_contribution", "gain_contribution"]].mean()
        err = np.max(np.abs(means.loc["all"] - means.loc["observed_roster_empty"] - means.loc["observed_roster_nonempty"]))
        max_decomposition_error = max(max_decomposition_error, float(err))
        require(err < TOL, f"{kind} exact empty/nonempty decomposition")
        decomposition[kind] = {"hierarchy": "equal 11 groups; each stratum retains all-area denominator within group",
                               "strata": means.to_dict(orient="index"), "additivity_abs_error": float(err)}

    checks = {"status": "PASS", "source_hashes": "PASS", "original_raw_mse": "PASS",
              "fixed_12_species_by_58_area_rows": int(processed.composition_roster.sum()),
              "fixed_8_wing_species_by_58_area_rows": int(processed.wing_roster.sum()),
              "max_pair_variance_Q_abs_error": max(variance_errors),
              "max_decomposition_abs_error": max_decomposition_error,
              "no_models_fit": True, "no_random_draws": True}
    write_json(out / "numerical_checks.json", checks)
    result = {
        "stage": "B60C", "primary_transfer_status": "SUPPORT_STOP",
        "primary_support_reason": "6 informative held geographic groups < frozen minimum 8",
        "primary_transfer_adopted": False, "all_new_scores_descriptive": True,
        "focal_comparison": "CF versus CFR from saved B58H held-level2 forecasts",
        "projection": "clip raw forecasts to [0,1], no calibration or fitting",
        "focal_endpoint": "regional_wing_Q_fixed8",
        "source_receipts": receipts, "support": support, "original_raw_mse_replay": replay,
        "trait_scale": scale.to_dict(orient="records"), "trait_distance": "mean squared standardized natural-log axis distance",
        "endpoint_summaries": summaries, "projection_audit": projection.to_dict(orient="records"),
        "fixed_roster_species_mse_decomposition": decomposition,
        "species_coverage": {"wing_of_composition_roster": 8 / 12, "wing_of_full_fruit_cohort": 8 / 14},
        "checks": checks,
        "claim_limits": {
            "local_coexistence_or_mean_cell_FD": False, "abundance_weighted_FD": False,
            "measured_vertical_use": False, "independent_FHD_effect": False,
            "resource_identity_or_causal_mechanism": False, "independent_new_validation_data": False,
            "nectar_effect_scored": False, "fruit_nectar_comparison": False,
            "B60A_or_B60B_rescue": False,
        },
    }
    write_json(out / "result.json", result)
    output_hashes = {p.name: sha(p.read_bytes()) for p in sorted(out.iterdir()) if p.is_file() and p.name != "output_manifest.json"}
    write_json(out / "output_manifest.json", {"stage": "B60C", "files_sha256": output_hashes})
    print(json.dumps(native({"stage": "B60C", "primary_transfer_status": result["primary_transfer_status"],
                             "endpoints": summaries, "checks": checks}), indent=2, allow_nan=False))


if __name__ == "__main__":
    require(len(sys.argv) == 3, "usage: script ATLAS_ZIP OUTPUT_DIR")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
