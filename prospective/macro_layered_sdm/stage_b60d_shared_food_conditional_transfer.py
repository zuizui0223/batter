"""B60D: conditional shared-food forecast aggregation without model fitting.

CLI: python stage_b60d_shared_food_conditional_transfer.py ATLAS_ZIP B60C_ZIP OUTPUT_DIR
See STAGE_B60D_SHARED_FOOD_CONDITIONAL_TRANSFER_PROTOCOL.md for frozen estimands.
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
    "source_taxon_catalogue.csv": "4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c",
    "result.json": "2bbca223bae655da275078ab4d1c9dfdca0831d2afdd585b14e887144c0eb802",
}
EXPECTED_WING = {
    "artibeus jamaicensis", "artibeus lituratus", "carollia brevicauda",
    "carollia perspicillata", "chiroderma villosum", "glossophaga soricina",
    "sturnira lilium", "sturnira ludovici",
}
MODELS = ("CF", "CFR", "CF_background", "CF_both_R_background")
TRAITS = ("AR", "WL_N_m2")
MIN_GROUPS = 8
TOL = 1e-12
REPLAY_TOL = 1e-11
B60C_SHA = "6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223"
B60C_BYTES = 124417
B60C_RESULT_SHA = "cddd7513004cdee9b64c8a7905b61cb522346065645e75cdd84e80956fb7fd6f"
PROTOCOL_COMMIT = "e21685e95c50f134d6677264ab67fc2b9a72b03a"
PROTOCOL_SHA = "aa8d71694b536c8863ff7de18b278e7ae129b109d201fddbce8ed924a0de080a"
COMPARISONS = {
    "own_food_given_shared": ("focal", "CF_background", "CF_both_R_background"),
    "own_food_replaces_shared": ("diagnostic", "CF_background", "CFR"),
}
ENDPOINT_PREFIX = {
    "mapped_mass_fixed12": "mass_error_",
    "hellinger_composition_fixed12": "hellinger_error_",
    "regional_wing_Q_fixed8": "wing_Q_error_",
}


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


def checked_zip(path, expected_sha, expected_bytes):
    raw = path.read_bytes()
    require(len(raw) == expected_bytes, f"archive byte count: {path.name}")
    require(sha(raw) == expected_sha, f"archive SHA-256: {path.name}")
    payload = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        require(archive.testzip() is None, f"ZIP CRC: {path.name}")
        for name in archive.namelist():
            if name.endswith("/"):
                continue
            base = Path(name).name
            require(base not in payload, f"unique member basename: {base}")
            payload[base] = archive.read(name)
    return payload


def csv_bytes(data, compressed=False, round_trip=False):
    return pd.read_csv(io.BytesIO(data), compression="gzip" if compressed else None,
                       float_precision="round_trip" if round_trip else None)


def read_inputs(atlas_path, b60c_path, out):
    payload = checked_zip(atlas_path, ARCHIVE_SHA, ARCHIVE_BYTES)
    for name, expected in MEMBERS.items():
        require(name in payload and sha(payload[name]) == expected, f"atlas member SHA: {name}")
    previous = checked_zip(b60c_path, B60C_SHA, B60C_BYTES)
    require(sha(previous["result.json"]) == B60C_RESULT_SHA, "B60C result SHA")
    manifest = json.loads(previous["output_manifest.json"])["files_sha256"]
    require(len(manifest) == 17, "B60C 17 manifest entries")
    for name, expected in manifest.items():
        require(name in previous and sha(previous[name]) == expected, f"B60C output manifest: {name}")
    b60c = json.loads(previous["result.json"])
    require(b60c["stage"] == "B60C" and b60c["primary_transfer_status"] == "SUPPORT_STOP",
            "immutable B60C completed status")
    fruit = csv_bytes(payload["fruit_held_area_forecasts.csv.gz"], compressed=True)
    catalogue = csv_bytes(payload["source_taxon_catalogue.csv"])
    old = json.loads(payload["result.json"])
    require(old["source_receipts"]["b58h.zip"]["archive_sha256"] ==
            "ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937", "B58H receipt")
    catalogue["key"] = catalogue.species.str.lower().str.replace("_", " ", regex=False).str.strip()
    require(catalogue.key.is_unique and catalogue.key.notna().all() and len(catalogue) == 1141,
            "unique 1141 catalogue keys")
    require(not fruit.duplicated(["bat", "area"]).any(), "unique species-area predictions")
    require(fruit.groupby("area").level2.nunique().eq(1).all(), "one group per area")
    require((len(fruit), fruit.bat.nunique(), fruit.area.nunique(), fruit.level2.nunique()) == (802, 14, 58, 11),
            "fixed original forecast dimensions")
    require(np.isfinite(fruit[["mapped_fraction", *MODELS]]).all().all(), "all paired forecasts finite")
    require(fruit.mapped_fraction.between(0, 1).all(), "mapped fraction bounds")
    require(set(fruit.bat) <= set(catalogue.key), "exact catalogue joins")
    require(fruit.groupby(["level2", "area"]).shared_food_fraction.nunique().eq(1).all(),
            "archived shared food fraction common to species in each area/fold")
    # The shared union itself is never reconstructed or restricted to downstream rosters.
    prior_processed = csv_bytes(previous["processed_forecasts.csv.gz"], True, True)
    a = fruit.set_index(["bat", "area"]).sort_index()
    b = prior_processed.set_index(["bat", "area"]).sort_index()
    require(a.index.equals(b.index), "exact B60C prediction keys")
    for column in ("level2", "mapped_fraction", "CF", "CFR"):
        require(np.array_equal(a[column].to_numpy(), b[column].to_numpy()),
                f"exact B60C source input values: {column}")
    protocol_path = Path(__file__).with_name("STAGE_B60D_SHARED_FOOD_CONDITIONAL_TRANSFER_PROTOCOL.md")
    if not protocol_path.is_file():
        protocol_path = out / "PROTOCOL.md"
    require(protocol_path.is_file(), "frozen protocol file available")
    require(sha(protocol_path.read_bytes()) == PROTOCOL_SHA, "frozen B60D protocol SHA")
    receipts = {
        "atlas_artifact_id": 15977111477, "atlas_archive_bytes": ARCHIVE_BYTES,
        "atlas_archive_sha256": ARCHIVE_SHA, "atlas_members": MEMBERS,
        "b60c_artifact_id": 15986602221, "b60c_archive_bytes": B60C_BYTES,
        "b60c_archive_sha256": B60C_SHA, "b60c_result_sha256": B60C_RESULT_SHA,
        "b60c_manifest_entries_verified": len(manifest), "zip_crc": "PASS",
        "b58h_artifact_id": 15972125669,
        "b58h_archive_sha256": old["source_receipts"]["b58h.zip"]["archive_sha256"],
        "analysis_sha256": sha(Path(__file__).read_bytes()),
        "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
        "workflow_commit": os.environ.get("GITHUB_SHA"),
        "shared_union_definition_preserved": True,
    }
    return fruit, catalogue, old, previous, b60c, receipts


def source_raw_replay(fruit, old):
    expected_rounded = {"CF_background": .063491657, "CF_both_R_background": .055018627}
    values = {}
    for model in MODELS:
        work = fruit[["bat", "level2"]].copy()
        work["loss"] = (fruit[model] - fruit.mapped_fraction) ** 2
        folds = work.groupby(["level2", "bat"]).loss.mean().groupby(level="level2").mean()
        value = float(folds.mean())
        if model in ("CF", "CFR"):
            require(np.allclose(work.loss, fruit[model + "_loss"], atol=TOL, rtol=0), "saved raw losses: " + model)
            expected = float(old["resource"]["fruit"][model + "_MSE"])
            tolerance = TOL
            precision = "full stored precision"
        else:
            expected = expected_rounded[model]
            tolerance = 5.00001e-10
            precision = "published nine-decimal rounding"
        require(abs(value - expected) <= tolerance, "original B58H raw MSE: " + model)
        values[model] = {"MSE": value, "expected": expected, "abs_error": abs(value - expected),
                         "tolerance": tolerance, "reference_precision": precision}
    return {"status": "PASS", "models": values, "groups": 11, "species_fold_pairs": 152,
            "hierarchy": "equal level2; equal eligible species within level2; equal areas within species-level2"}


def eligible_areas(area, endpoint):
    if endpoint == "mapped_mass_fixed12":
        return pd.Series(True, index=area.index)
    column = "composition_mass_observed" if endpoint == "hellinger_composition_fixed12" else "wing_mass_observed"
    return area[column] > 0


def model_group_errors(area):
    records, summaries = [], {}
    for endpoint, prefix in ENDPOINT_PREFIX.items():
        eligible = eligible_areas(area, endpoint)
        summaries[endpoint] = {}
        for model in MODELS:
            group_rows = []
            for group, rows in area.groupby("level2", sort=True):
                use = rows[eligible.loc[rows.index]]
                failures = int(use[prefix + model].isna().sum())
                status = "NO_OBSERVED_WEIGHT" if not len(use) else ("PREDICTION_DEGENERACY" if failures else "DESCRIPTIVE")
                error = float(use[prefix + model].mean()) if len(use) and not failures else np.nan
                row = {"endpoint": endpoint, "level2": int(group), "model": model,
                       "all_areas": len(rows), "eligible_areas": len(use), "degenerate_areas": failures,
                       "status": status, "error": error}
                records.append(row)
                if len(use):
                    group_rows.append(row)
            fail = sum(x["degenerate_areas"] for x in group_rows)
            summaries[endpoint][model] = {
                "status": "NO_OBSERVED_WEIGHT" if not group_rows else ("PREDICTION_DEGENERACY" if fail else "DESCRIPTIVE"),
                "areas": int(eligible.sum()), "groups": len(group_rows), "degenerate_areas": fail,
                "error": float(np.mean([x["error"] for x in group_rows])) if group_rows and not fail else None,
            }
    return pd.DataFrame(records), summaries


def compare_endpoint(area, endpoint, baseline, candidate):
    eligible = eligible_areas(area, endpoint)
    prefix = ENDPOINT_PREFIX[endpoint]
    columns = [prefix + baseline, prefix + candidate]
    records = []
    for group, rows in area.groupby("level2", sort=True):
        use = rows[eligible.loc[rows.index]]
        failed = use[columns].isna().any(axis=1)
        status = "NO_OBSERVED_WEIGHT" if len(use) == 0 else ("PREDICTION_DEGENERACY" if failed.any() else "DESCRIPTIVE")
        b = float(use[columns[0]].mean()) if len(use) and not failed.any() else np.nan
        c = float(use[columns[1]].mean()) if len(use) and not failed.any() else np.nan
        records.append({"endpoint": endpoint, "level2": int(group), "all_areas": len(rows),
                        "eligible_areas": len(use), "degenerate_areas": int(failed.sum()),
                        "status": status, "baseline_error": b, "candidate_error": c, "gain": b - c})
    table = pd.DataFrame(records)
    use = table[table.eligible_areas > 0]
    failures = int(use.degenerate_areas.sum())
    summary = {"status": "PREDICTION_DEGENERACY" if failures else "DESCRIPTIVE",
               "areas": int(eligible.sum()), "groups": len(use), "degenerate_areas": failures,
               "baseline_error": None, "candidate_error": None, "gain": None,
               "relative_error_reduction": None, "positive_groups": None,
               "leave_one_group_gain_range": None, "p_value": None, "confidence_interval": None}
    if not len(use):
        summary["status"] = "NO_OBSERVED_WEIGHT"
    elif not failures:
        b, c = float(use.baseline_error.mean()), float(use.candidate_error.mean())
        gains = use.gain.to_numpy(float)
        deleted = [(gains.sum() - x) / (len(gains) - 1) for x in gains] if len(gains) > 1 else []
        summary.update(baseline_error=b, candidate_error=c, gain=float(gains.mean()),
                       relative_error_reduction=(b - c) / b if b > 0 else None,
                       positive_groups=int((gains > 0).sum()),
                       leave_one_group_gain_range=[min(deleted), max(deleted)] if deleted else None)
    return summary, table


class ReplayCheck:
    def __init__(self):
        self.count = 0
        self.numeric = 0
        self.maximum = 0.0
        self.context = None
        self.files = []

    def value(self, actual, expected, context):
        self.count += 1
        if expected is None:
            require(actual is None or (isinstance(actual, (float, np.floating)) and np.isnan(actual)), context)
        elif isinstance(expected, (bool, np.bool_)):
            require(actual == expected, context)
        elif isinstance(expected, (int, float, np.integer, np.floating)):
            self.numeric += 1
            a, b = float(actual), float(expected)
            if np.isnan(b):
                require(np.isnan(a), context)
            else:
                delta = abs(a - b)
                require(np.isfinite(a) and delta <= REPLAY_TOL, context)
                if delta > self.maximum:
                    self.maximum, self.context = delta, context
        else:
            require(actual == expected, context)

    def nested(self, actual, expected, context):
        if isinstance(expected, dict):
            require(set(actual) == set(expected), context + " keys")
            for key, value in expected.items():
                self.nested(actual[key], value, context + "." + key)
        elif isinstance(expected, list):
            require(len(actual) == len(expected), context + " length")
            for i, value in enumerate(expected):
                self.nested(actual[i], value, context + f"[{i}]")
        else:
            self.value(actual, expected, context)

    def frame(self, actual, expected, keys, filename):
        require(set(expected.columns) <= set(actual.columns), filename + " columns")
        a = actual.set_index(keys).sort_index()
        b = expected.set_index(keys).sort_index()
        require(a.index.equals(b.index), filename + " row keys")
        for column in b.columns:
            for i, (av, bv) in enumerate(zip(a[column], b[column])):
                self.value(av, bv, f"{filename}.{column}[{i}]")
        self.files.append(filename)

    def result(self):
        return {"status": "PASS", "checked_values": self.count, "checked_numeric_values": self.numeric,
                "max_abs_error": self.maximum, "max_abs_error_context": self.context,
                "absolute_tolerance": REPLAY_TOL, "verified_files": self.files}


def decompose(area):
    records = []
    for kind in ("raw", "projected"):
        for group, rows in area.groupby("level2", sort=True):
            for stratum, take in (("all", pd.Series(True, index=rows.index)),
                                  ("observed_roster_empty", rows.composition_observed_empty),
                                  ("observed_roster_nonempty", ~rows.composition_observed_empty)):
                sub = rows[take]
                for model in MODELS:
                    total = float(sub["species_mse_" + kind + "_" + model].sum())
                    records.append({"kind": kind, "level2": int(group), "stratum": stratum, "model": model,
                                    "stratum_areas": len(sub), "group_all_areas": len(rows),
                                    "contribution": total / len(rows),
                                    "conditional_group_mse": total / len(sub) if len(sub) else np.nan})
    models = pd.DataFrame(records)
    contrasted, summaries, maximum = [], {}, 0.0
    for name, (role, baseline, candidate) in COMPARISONS.items():
        summaries[name] = {}
        for kind in ("raw", "projected"):
            subset = models[models.kind == kind]
            part = []
            for (group, stratum), rows in subset.groupby(["level2", "stratum"], sort=True):
                m = rows.set_index("model")
                b, c = m.loc[baseline], m.loc[candidate]
                row = {"comparison": name, "role": role, "baseline": baseline, "candidate": candidate,
                       "kind": kind, "level2": int(group), "stratum": stratum,
                       "stratum_areas": int(b.stratum_areas), "group_all_areas": int(b.group_all_areas),
                       "baseline_contribution": float(b.contribution), "candidate_contribution": float(c.contribution),
                       "gain_contribution": float(b.contribution - c.contribution),
                       "baseline_conditional_group_mse": float(b.conditional_group_mse),
                       "candidate_conditional_group_mse": float(c.conditional_group_mse)}
                contrasted.append(row)
                part.append(row)
            columns = ["baseline_contribution", "candidate_contribution", "gain_contribution"]
            means = pd.DataFrame(part).groupby("stratum")[columns].mean()
            error = float(np.max(np.abs(means.loc["all"] - means.loc["observed_roster_empty"] - means.loc["observed_roster_nonempty"])))
            require(error < TOL, f"additive decomposition: {name}/{kind}")
            maximum = max(maximum, error)
            total_gain = float(means.loc["all", "gain_contribution"])
            strata = means.to_dict(orient="index")
            for value in strata.values():
                value["gain_share_of_total"] = value["gain_contribution"] / total_gain if total_gain != 0 else None
            summaries[name][kind] = {"hierarchy": "equal 11 groups; each stratum retains all-area denominator within group",
                                     "strata": strata, "additivity_abs_error": error}
    # Check additivity for every model separately as well as both contrasts.
    for (kind, model), rows in models.groupby(["kind", "model"]):
        means = rows.groupby("stratum").contribution.mean()
        error = float(abs(means["all"] - means["observed_roster_empty"] - means["observed_roster_nonempty"]))
        require(error < TOL, f"model decomposition additivity: {kind}/{model}")
        maximum = max(maximum, error)
    return models, pd.DataFrame(contrasted), summaries, maximum


def b60c_decomposition_table(model_decomposition):
    records = []
    for (kind, group, stratum), rows in model_decomposition.groupby(["kind", "level2", "stratum"], sort=True):
        m = rows.set_index("model")
        a, b = m.loc["CF"], m.loc["CFR"]
        records.append({"kind": kind, "level2": int(group), "stratum": stratum,
                        "stratum_areas": int(a.stratum_areas), "group_all_areas": int(a.group_all_areas),
                        "CF_contribution": float(a.contribution), "CFR_contribution": float(b.contribution),
                        "gain_contribution": float(a.contribution - b.contribution),
                        "CF_conditional_group_mse": float(a.conditional_group_mse),
                        "CFR_conditional_group_mse": float(b.conditional_group_mse)})
    return pd.DataFrame(records)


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


def run(atlas_path, b60c_path, out):
    out.mkdir(parents=True, exist_ok=True)
    fruit, catalogue, old, previous, b60c, receipts = read_inputs(atlas_path, b60c_path, out)
    common, wing, fruit_support = roster_support(fruit, catalogue)
    require(len(common) == 12 and set(wing) == EXPECTED_WING, "frozen fruit 12/8 rosters")
    require(fruit_support["wing_genera"] == 5, "five wing genera")
    require(fruit_support["wing_informative_areas"] == 27, "27 informative areas")
    require(fruit_support["wing_informative_groups"] == [79, 80, 82, 83, 84, 85], "six informative groups")
    require(fruit_support["composition_observed_nonempty_areas"] == 27, "27 nonempty composition areas")
    require(native(fruit_support) == b60c["support"]["fruit"], "exact unchanged B60C support")
    require(MIN_GROUPS == b60c["support"]["minimum_informative_geographic_groups"], "unchanged minimum groups")
    require(len(fruit_support["wing_informative_groups"]) < MIN_GROUPS, "pre-score geographic support stop")
    support = {"fruit": fruit_support, "minimum_informative_geographic_groups": MIN_GROUPS,
               "primary_status_before_scores": "SUPPORT_STOP", "b60c_support_unchanged": True}
    write_json(out / "support_census.json", support)
    write_json(out / "source_receipts.json", receipts)
    raw_replay = source_raw_replay(fruit, old)
    write_json(out / "original_raw_mse_replay.json", raw_replay)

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

    processed = fruit[["bat", "area", "level2", "mapped_fraction", "strict_food_fraction", "shared_food_fraction", *MODELS]].copy()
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
        for label, weight_col in [("observed", "mapped_fraction")] + [(m, m + "_projected") for m in MODELS]:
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
        for label, column in [("observed", "mapped_fraction")] + [(m, m + "_projected") for m in MODELS]:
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

    group_models, model_summaries = model_group_errors(area)
    write_csv(out / "group_model_errors.csv", group_models)
    comparisons, group_contrasts = {}, []
    for name, (role, baseline, candidate) in COMPARISONS.items():
        summaries = {}
        for endpoint in ENDPOINT_PREFIX:
            summaries[endpoint], table = compare_endpoint(area, endpoint, baseline, candidate)
            for column, value in (("comparison", name), ("role", role), ("baseline", baseline), ("candidate", candidate)):
                table[column] = value
            group_contrasts.append(table)
        comparisons[name] = {"role": role, "baseline": baseline, "candidate": candidate,
                             "endpoint_summaries": summaries}
    group_contrasts = pd.concat(group_contrasts, ignore_index=True)
    ordered = ["comparison", "role", "baseline", "candidate", "endpoint", "level2", "all_areas", "eligible_areas",
               "degenerate_areas", "status", "baseline_error", "candidate_error", "gain"]
    group_contrasts = group_contrasts[ordered]
    write_csv(out / "group_contrasts.csv", group_contrasts)

    model_decomp, contrast_decomp, decomp_summaries, decomp_error = decompose(area)
    write_csv(out / "zero_nonzero_model_mse.csv", model_decomp)
    write_csv(out / "zero_nonzero_contrasts.csv", contrast_decomp)
    for name in COMPARISONS:
        comparisons[name]["species_mse_decomposition"] = decomp_summaries[name]

    # Replay archived B60C outputs without importing its analysis implementation.
    replay_check = ReplayCheck()
    old_frames = {
        "area_endpoints.csv": (area, ["area"]),
        "processed_forecasts.csv.gz": (processed, ["bat", "area"]),
        "wing_trait_rows.csv": (trait_rows, ["key"]),
        "wing_standardization.csv": (scale, ["trait"]),
        "wing_distance_matrix.csv": (distances, ["bat"]),
        "fruit_roster.csv": (roster, ["key"]),
        "projection_audit.csv": (projection[projection.model.isin(["CF", "CFR"])], ["roster", "model"]),
        "mass_coverage.csv": (coverage[coverage.weights.isin(["observed", "CF", "CFR"])], ["area", "weights"]),
    }
    for filename, (actual, keys) in old_frames.items():
        expected = csv_bytes(previous[filename], compressed=filename.endswith(".gz"), round_trip=True)
        replay_check.frame(actual, expected, keys, filename)
    replay_summaries, replay_groups = {}, []
    for endpoint in ENDPOINT_PREFIX:
        summary, group_table = compare_endpoint(area, endpoint, "CF", "CFR")
        old_summary = {("CF_error" if key == "baseline_error" else "CFR_error" if key == "candidate_error" else key): value
                       for key, value in summary.items()}
        replay_summaries[endpoint] = old_summary
        replay_check.nested(native(old_summary), b60c["endpoint_summaries"][endpoint], "B60C." + endpoint)
        replay_groups.append(group_table.rename(columns={"baseline_error": "CF_error", "candidate_error": "CFR_error"}))
    replay_check.frame(pd.concat(replay_groups, ignore_index=True),
                       csv_bytes(previous["group_errors.csv"], round_trip=True),
                       ["endpoint", "level2"], "group_errors.csv")
    old_decomp = b60c_decomposition_table(model_decomp)
    replay_check.frame(old_decomp, csv_bytes(previous["zero_nonzero_mse_decomposition.csv"], round_trip=True),
                       ["kind", "level2", "stratum"], "zero_nonzero_mse_decomposition.csv")
    replay_check.nested(native(scale.to_dict(orient="records")), b60c["trait_scale"], "B60C.trait_scale")
    replay = replay_check.result()
    replay["endpoint_summaries"] = replay_summaries
    replay["reference_result_sha256"] = B60C_RESULT_SHA
    replay["exact_original_input_keys_and_values"] = True
    write_json(out / "b60c_replay.json", replay)

    checks = {
        "status": "PASS", "source_hashes": "PASS", "original_raw_mse": "PASS", "b60c_replay": "PASS",
        "fixed_12_species_by_58_area_rows": int(processed.composition_roster.sum()),
        "fixed_8_wing_species_by_58_area_rows": int(processed.wing_roster.sum()),
        "max_pair_variance_Q_abs_error": max(variance_errors),
        "max_decomposition_abs_error": decomp_error, "max_b60c_replay_abs_error": replay["max_abs_error"],
        "no_models_fit": True, "no_random_draws": True, "shared_union_not_rebuilt": True,
    }
    write_json(out / "numerical_checks.json", checks)
    result = {
        "stage": "B60D", "primary_transfer_status": "SUPPORT_STOP", "primary_transfer_adopted": False,
        "primary_support_reason": "6 informative held geographic groups < unchanged minimum 8",
        "all_new_scores_descriptive": True, "focal_comparison": "own_food_given_shared",
        "focal_endpoint": "regional_wing_Q_fixed8",
        "model_definitions": {
            "CF": "original retained environment and forest predictors including foliage entropy",
            "CF_background": "CF plus shared documented-food union fraction, original fold-specific qualifying cohort",
            "CFR": "CF plus species-specific strict documented-food fraction",
            "CF_both_R_background": "CF plus shared union and species-specific strict documented-food fractions",
        },
        "background_is_all_regional_flora": False,
        "shared_union_includes_focal_species": True, "shared_union_not_rebuilt_for_fixed_rosters": True,
        "projection": "clip raw forecasts to [0,1]; no fitted calibration",
        "source_receipts": receipts, "support": support,
        "original_raw_mse_replay": raw_replay, "b60c_replay": replay,
        "trait_scale": scale.to_dict(orient="records"),
        "trait_distance": "mean squared standardized natural-log axis distance",
        "endpoint_model_summaries": model_summaries, "comparisons": comparisons,
        "projection_audit": projection.to_dict(orient="records"),
        "species_coverage": {"wing_of_composition_roster": 8 / 12, "wing_of_original_fruit_cohort": 8 / 14},
        "checks": checks,
        "claim_limits": {
            "independent_resource_identity_or_causality": False, "local_coexistence_or_mean_cell_FD": False,
            "abundance_weighted_FD": False, "measured_vertical_use": False, "independent_FHD_effect": False,
            "independent_new_validation_data": False, "nectar_effect_scored": False,
            "fruit_nectar_comparison": False, "B60A_or_B60B_rescue": False,
            "equal_realized_model_complexity_claim": False,
        },
    }
    write_json(out / "result.json", result)
    hashes = {p.name: sha(p.read_bytes()) for p in sorted(out.iterdir()) if p.is_file() and p.name != "output_manifest.json"}
    write_json(out / "output_manifest.json", {"stage": "B60D", "files_sha256": hashes})
    print(json.dumps(native({"stage": "B60D", "primary_transfer_status": "SUPPORT_STOP",
                            "comparisons": {k: v["endpoint_summaries"] for k, v in comparisons.items()},
                            "checks": checks}), indent=2, allow_nan=False))


if __name__ == "__main__":
    require(len(sys.argv) == 4, "usage: script ATLAS_ZIP B60C_ZIP OUTPUT_DIR")
    run(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
