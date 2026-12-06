"""Independent standard-library replay of B60E genus error attribution.

The immutable source forecasts and taxonomy are the only arithmetic inputs.
This file never imports the main B60E module, fits a model, or adds an endpoint.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile


ATLAS_SHA = "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1"
ATLAS_BYTES = 41876971
ATLAS_MEMBERS = {
    "fruit_held_area_forecasts.csv.gz": "502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437",
    "source_taxon_catalogue.csv": "4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c",
}
D_SHA = "4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8"
D_BYTES = 208148
D_RESULT_SHA = "4e9c0a0e8bf8679e02f2490d761b228382f298e429a272a49f9c10d15d49c17b"
PROTOCOL_SHA = "6639baea4e86b667b4030470ac2775de812b2902e80e1d497042276eeb878cdb"
PROTOCOL_COMMIT = "a05439065d577bc5f6e148c13773f5a60a411187"
MODEL_SOURCE = {"B": "CF_background", "BR": "CF_both_R_background"}
GAIN_COLUMNS = (
    "total_gain", "genus_gain", "within_gain", "conditional_profile_gain",
    "overlap_weight_gain", "genus_support_transition_gain",
)
LOSS_COLUMNS = ("species_error", "genus_error", "within_error")
IDENTITY_TOL = 1e-12
COMPARE_TOL = 1e-11


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def mean(values):
    values = list(values)
    require(bool(values), "empty mean")
    return math.fsum(values) / len(values)


def norm_name(value):
    return value.lower().replace("_", " ").strip()


def csv_data(data, compressed=False):
    if compressed:
        data = gzip.decompress(data)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def checked_zip(path, expected_sha, expected_bytes):
    data = Path(path).read_bytes()
    require(digest(data) == expected_sha, "archive hash: " + str(path))
    require(len(data) == expected_bytes, "archive bytes: " + str(path))
    result = {}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        require(z.testzip() is None, "archive CRC: " + str(path))
        for item in z.infolist():
            if item.is_dir():
                continue
            name = Path(item.filename).name
            require(name not in result, "duplicate archive basename " + name)
            result[name] = z.read(item)
    return result


def load_inputs(atlas_path, d_path):
    atlas = checked_zip(atlas_path, ATLAS_SHA, ATLAS_BYTES)
    for name, expected in ATLAS_MEMBERS.items():
        require(name in atlas and digest(atlas[name]) == expected, "source member: " + name)
    prior = checked_zip(d_path, D_SHA, D_BYTES)
    require(digest(prior["result.json"]) == D_RESULT_SHA, "B60D result hash")
    d_result = json.loads(prior["result.json"])
    require(d_result["stage"] == "B60D", "B60D source stage")
    require(d_result["primary_transfer_status"] == "SUPPORT_STOP", "prior support stop")
    manifest = json.loads(prior["output_manifest.json"])["files_sha256"]
    require(len(manifest) == 20, "B60D twenty manifest members")
    for name, expected in manifest.items():
        require(name in prior and digest(prior[name]) == expected, "B60D manifest " + name)
    taxonomy = {}
    for row in csv_data(atlas["source_taxon_catalogue.csv"]):
        key = norm_name(row["species"])
        require(key not in taxonomy, "unique source taxonomy")
        taxonomy[key] = row
    require(len(taxonomy) == 1141, "1141 source taxa")
    rows = csv_data(atlas["fruit_held_area_forecasts.csv.gz"], True)
    require(len(rows) == 802, "802 source forecast rows")
    by_area = {}
    for row in rows:
        bat, area = row["bat"], row["area"]
        require(bat in taxonomy, "exact source taxon join")
        require(bat not in by_area.setdefault(area, {}), "unique area/species")
        value = {"bat": bat, "area": area, "level2": int(row["level2"]),
                 "mapped_fraction": float(row["mapped_fraction"])}
        require(0 <= value["mapped_fraction"] <= 1, "observed bounds")
        for model, source in MODEL_SOURCE.items():
            raw = float(row[source])
            require(math.isfinite(raw), "finite forecast")
            value[model + "_raw"] = raw
            value[model + "_projected"] = min(1.0, max(0.0, raw))
        by_area[area][bat] = value
    require(len(by_area) == 58, "58 source areas")
    roster = sorted(set.intersection(*(set(v) for v in by_area.values())))
    require(len(roster) == 12, "fixed12 roster")
    require(roster == d_result["support"]["fruit"]["complete_all_area_roster"], "B60D exact roster")
    genus_members = {}
    for bat in roster:
        genus_members.setdefault(taxonomy[bat]["genus"], []).append(bat)
    require(sorted(map(len, genus_members.values())) == [1, 1, 2, 2, 2, 4], "six genus sizes")
    return by_area, roster, genus_members, taxonomy, prior, d_result


def hellinger(p, q):
    require(len(p) == len(q), "Hellinger vector lengths")
    return 0.5 * math.fsum((math.sqrt(a) - math.sqrt(b)) ** 2 for a, b in zip(p, q))


def derive(atlas_path, d_path):
    by_area, roster, genus_members, taxonomy, prior, d_result = load_inputs(atlas_path, d_path)
    fixed_rows, area_support, area_losses, genus_losses, genus_gains, area_components = [], [], [], [], [], []
    max_chain, max_product, max_singleton, max_sum = 0.0, 0.0, 0.0, 0.0
    for area, source in sorted(by_area.items(), key=lambda t: (next(iter(t[1].values()))["level2"], t[0])):
        group = source[roster[0]]["level2"]
        require(all(source[s]["level2"] == group for s in roster), "consistent area group")
        observed = [source[s]["mapped_fraction"] for s in roster]
        totals = {"observed": math.fsum(observed)}
        values = {"observed": observed}
        for model in MODEL_SOURCE:
            values[model] = [source[s][model + "_projected"] for s in roster]
            totals[model] = math.fsum(values[model])
        retained = totals["observed"] > 0
        for model in MODEL_SOURCE:
            require(not retained or totals[model] > 0, "no normalized forecast degeneracy")
        probs = {label: [x / totals[label] for x in vector] if totals[label] > 0 else None
                 for label, vector in values.items()}
        support = {"area": area, "level2": group, "observed_mass": totals["observed"],
                   "B_mass": totals["B"], "BR_mass": totals["BR"], "retained": retained,
                   "status": "RETAINED" if retained else "NO_OBSERVED_WEIGHT"}
        area_support.append(support)
        for i, bat in enumerate(roster):
            row = {"bat": bat, "area": area, "level2": group, "genus": taxonomy[bat]["genus"],
                   "mapped_fraction": observed[i], "p_observed": None if probs["observed"] is None else probs["observed"][i]}
            for model in MODEL_SOURCE:
                row[model + "_raw"] = source[bat][model + "_raw"]
                row[model + "_projected"] = source[bat][model + "_projected"]
                row["p_" + model] = None if probs[model] is None else probs[model][i]
            fixed_rows.append(row)
        if not retained:
            for model in MODEL_SOURCE:
                area_losses.append({"area": area, "level2": group, "model": model,
                                    **{k: None for k in LOSS_COLUMNS}, "status": "NO_OBSERVED_WEIGHT"})
            continue
        p = dict(zip(roster, probs["observed"]))
        q = {m: dict(zip(roster, probs[m])) for m in MODEL_SOURCE}
        per_model = {m: [] for m in MODEL_SOURCE}
        area_gain_rows = []
        for genus, members in sorted(genus_members.items()):
            P = math.fsum(p[s] for s in members)
            each = {}
            for model in MODEL_SOURCE:
                Q = math.fsum(q[model][s] for s in members)
                a = math.sqrt(P * Q)
                S = hellinger([p[s] for s in members], [q[model][s] for s in members])
                G = 0.5 * (math.sqrt(P) - math.sqrt(Q)) ** 2
                W = a - math.fsum(math.sqrt(p[s] * q[model][s]) for s in members)
                defined = P > 0 and Q > 0
                h = hellinger([p[s] / P for s in members], [q[model][s] / Q for s in members]) if defined else None
                chain = S - G - W
                product = W if h is None else W - a * h
                max_chain = max(max_chain, abs(chain))
                max_product = max(max_product, abs(product))
                require(abs(chain) <= IDENTITY_TOL, "scalar per-genus chain identity")
                require(abs(product) <= IDENTITY_TOL, "scalar within product identity")
                require(W >= -IDENTITY_TOL, "nonnegative within contribution to tolerance")
                if len(members) == 1:
                    max_singleton = max(max_singleton, abs(W), 0 if h is None else abs(h))
                    require(abs(W) <= IDENTITY_TOL and (h is None or abs(h) <= IDENTITY_TOL), "singleton within zero")
                rec = {"level2": group, "area": area, "genus": genus, "roster_species": len(members),
                       "model": model, "observed_genus_mass": P, "predicted_genus_mass": Q,
                       "overlap_weight": a, "conditional_profile_error": h, "conditional_defined": defined,
                       "species_error_contribution": S, "genus_error": G, "within_error": W,
                       "chain_residual": chain, "product_residual": product}
                genus_losses.append(rec)
                per_model[model].append(rec)
                each[model] = rec
            B, BR = each["B"], each["BR"]
            common = P > 0 and B["predicted_genus_mass"] > 0 and BR["predicted_genus_mass"] > 0
            if P == 0:
                case = "observed_absent"
            elif common:
                case = "common_positive"
            elif B["predicted_genus_mass"] > 0:
                case = "B_only"
            elif BR["predicted_genus_mass"] > 0:
                case = "BR_only"
            else:
                case = "both_missing"
            if common:
                profile = 0.5 * (B["overlap_weight"] + BR["overlap_weight"]) * (B["conditional_profile_error"] - BR["conditional_profile_error"])
                overlap = 0.5 * (B["conditional_profile_error"] + BR["conditional_profile_error"]) * (B["overlap_weight"] - BR["overlap_weight"])
                transition = 0.0
            else:
                profile = overlap = 0.0
                transition = B["within_error"] - BR["within_error"] if case in ("B_only", "BR_only") else 0.0
            gains = {
                "total_gain": B["species_error_contribution"] - BR["species_error_contribution"],
                "genus_gain": B["genus_error"] - BR["genus_error"],
                "within_gain": B["within_error"] - BR["within_error"],
                "conditional_profile_gain": profile, "overlap_weight_gain": overlap,
                "genus_support_transition_gain": transition,
            }
            residual = gains["total_gain"] - gains["genus_gain"] - profile - overlap - transition
            max_sum = max(max_sum, abs(residual))
            require(abs(residual) <= IDENTITY_TOL, "scalar per-genus gain identity")
            row = {"level2": group, "area": area, "genus": genus, "roster_species": len(members),
                   "observed_genus_mass": P, "B_genus_mass": B["predicted_genus_mass"],
                   "BR_genus_mass": BR["predicted_genus_mass"], "support_case": case,
                   "common_positive": common, **gains, "gain_identity_residual": residual}
            genus_gains.append(row)
            area_gain_rows.append(row)
        for model in MODEL_SOURCE:
            records = per_model[model]
            total = hellinger(probs["observed"], probs[model])
            G = math.fsum(x["genus_error"] for x in records)
            W = math.fsum(x["within_error"] for x in records)
            require(abs(total - G - W) <= IDENTITY_TOL, "scalar area chain identity")
            area_losses.append({"area": area, "level2": group, "model": model,
                                "species_error": total, "genus_error": G, "within_error": W,
                                "status": "DESCRIPTIVE"})
        components = {c: math.fsum(x[c] for x in area_gain_rows) for c in GAIN_COLUMNS}
        coverage = math.fsum(x["observed_genus_mass"] for x in area_gain_rows if x["common_positive"] and x["roster_species"] > 1)
        area_components.append({"level2": group, "area": area, **components,
                                "common_multispecies_observed_mass": coverage})
    require(len(fixed_rows) == 696 and len(area_support) == 58, "fixed source support dimensions")
    require(len(area_components) == 27 and len(genus_gains) == 162 and len(genus_losses) == 324, "partition dimensions")
    require(sum(x["common_positive"] for x in genus_gains) == 128, "128 common positive genus units")
    require(sum(x["support_case"] == "observed_absent" for x in genus_gains) == 34, "34 observed absent genus units")
    require(not any(x["support_case"] in ("B_only", "BR_only", "both_missing") for x in genus_gains), "no genus support transitions")
    require(sum(x["common_positive"] and x["roster_species"] > 1 for x in genus_gains) == 105, "105 multispecies common genus units")
    groups = sorted(set(x["level2"] for x in area_components))
    require(groups == [79, 80, 82, 83, 84, 85], "six fixed informative groups")
    group_components = [{"level2": g, "areas": sum(x["level2"] == g for x in area_components),
                         **{c: mean(x[c] for x in area_components if x["level2"] == g) for c in GAIN_COLUMNS},
                         "common_multispecies_observed_mass": mean(x["common_multispecies_observed_mass"] for x in area_components if x["level2"] == g)} for g in groups]
    overall = {c: mean(x[c] for x in group_components) for c in GAIN_COLUMNS}
    require(abs(overall["total_gain"] - d_result["comparisons"]["own_food_given_shared"]["endpoint_summaries"]["hellinger_composition_fixed12"]["gain"]) <= COMPARE_TOL, "known B60D overall gain")
    return {"prior": prior, "d_result": d_result, "roster": roster, "genus_members": genus_members,
            "taxonomy": taxonomy, "fixed_rows": fixed_rows, "area_support": area_support,
            "area_losses": area_losses, "genus_losses": genus_losses, "genus_gains": genus_gains,
            "area_components": area_components, "group_components": group_components,
            "overall": overall, "groups": groups,
            "scalar_checks": {"chain": max_chain, "product": max_product,
                              "singleton": max_singleton, "gain": max_sum}}


class Audit:
    def __init__(self):
        self.count = 0
        self.numeric = 0
        self.maximum = 0.0
        self.scaled = 0.0
        self.context = None

    def value(self, actual, expected, context):
        self.count += 1
        if expected is None:
            require(actual is None or actual == "" or (isinstance(actual, float) and math.isnan(actual)), context + " must be undefined")
        elif isinstance(expected, bool):
            if isinstance(actual, str):
                require(actual.lower() in ("true", "false"), context + " bool encoding")
                actual = actual.lower() == "true"
            require(actual == expected, context)
        elif isinstance(expected, (int, float)):
            self.numeric += 1
            a = float(actual)
            require(math.isfinite(a), context + " finite")
            delta = abs(a - expected)
            scale = max(1.0, abs(a), abs(expected))
            require(delta <= COMPARE_TOL, context + " arithmetic mismatch")
            if delta > self.maximum:
                self.maximum, self.context = delta, context
            self.scaled = max(self.scaled, delta / scale)
        else:
            require(actual == expected, context)

    def nested(self, actual, expected, context):
        if isinstance(expected, dict):
            require(isinstance(actual, dict), context + " mapping")
            for key, value in expected.items():
                require(key in actual, context + " missing " + key)
                self.nested(actual[key], value, context + "." + key)
        elif isinstance(expected, list):
            require(isinstance(actual, list) and len(actual) == len(expected), context + " list")
            for i, value in enumerate(expected):
                self.nested(actual[i], value, context + "[" + str(i) + "]")
        else:
            self.value(actual, expected, context)


def read_output(path):
    return csv_data(Path(path).read_bytes(), str(path).endswith(".gz"))


def keyed(rows, keys):
    result = {}
    for row in rows:
        key = tuple(str(row[k]) for k in keys)
        require(key not in result, "unique exported row " + str(key))
        result[key] = row
    return result


def compare_table(audit, directory, filename, expected, keys, aliases=None, columns=None):
    aliases = aliases or {}
    actual = keyed(read_output(directory / filename), keys)
    lookup = keyed(expected, keys)
    require(set(actual) == set(lookup), filename + " exact row keys")
    for key, row in lookup.items():
        for field, value in row.items():
            target = aliases.get(field, field)
            if columns is not None and field not in columns:
                continue
            require(target in actual[key], filename + " missing " + target)
            audit.value(actual[key][target], value, filename + "." + str(key) + "." + target)


def signs_and_deletion(values):
    values = list(values)
    total = math.fsum(values)
    delete = [(total - v) / (len(values) - 1) for v in values] if len(values) > 1 else []
    return {"positive_groups": sum(v > IDENTITY_TOL for v in values),
            "negative_groups": sum(v < -IDENTITY_TOL for v in values),
            "zero_groups": sum(abs(v) <= IDENTITY_TOL for v in values),
            "leave_one_group_gain_range": [min(delete), max(delete)] if delete else None}


def derived_groups(truth):
    all_groups = sorted({r["level2"] for r in truth["area_support"]})
    groups = []
    for g in all_groups:
        all_areas = [r for r in truth["area_support"] if r["level2"] == g]
        for model in MODEL_SOURCE:
            rows = [r for r in truth["area_losses"] if r["level2"] == g and r["model"] == model and r["species_error"] is not None]
            groups.append({"level2": g, "model": model, "all_areas": len(all_areas),
                           "eligible_areas": len(rows), "status": "DESCRIPTIVE" if rows else "NO_OBSERVED_WEIGHT",
                           **{c: mean(r[c] for r in rows) if rows else None for c in LOSS_COLUMNS}})
    return groups


def derived_genus_groups(truth):
    result = []
    for group in truth["groups"]:
        n = sum(r["level2"] == group for r in truth["area_components"])
        for genus, members in sorted(truth["genus_members"].items()):
            rows = [r for r in truth["genus_gains"] if r["level2"] == group and r["genus"] == genus]
            require(len(rows) == n, "full group denominator for each genus")
            result.append({"level2": group, "genus": genus, "roster_species": len(members),
                           "areas": n, "common_positive_units": sum(r["common_positive"] for r in rows),
                           **{c: mean(r[c] for r in rows) for c in GAIN_COLUMNS}})
    return result


def component_summaries(truth):
    rows = truth["group_components"]
    total = truth["overall"]["total_gain"]
    return {c: {"mean_gain": mean(r[c] for r in rows),
                "signed_net_gain_share": mean(r[c] for r in rows) / total if total != 0 else None,
                **signs_and_deletion(r[c] for r in rows), "groups": 6,
                "p_value": None, "confidence_interval": None} for c in GAIN_COLUMNS}


def model_summaries(truth):
    grouped = derived_groups(truth)
    summaries = {m: {c: mean(r[c] for r in grouped if r["model"] == m and r[c] is not None)
                    for c in LOSS_COLUMNS} for m in MODEL_SOURCE}
    for row in summaries.values():
        row["chain_residual"] = row["species_error"] - row["genus_error"] - row["within_error"]
    return summaries


def replay_b60d(audit, truth):
    prior = truth["prior"]
    old_raw = keyed(csv_data(prior["processed_forecasts.csv.gz"], True), ("bat", "area"))
    for r in truth["fixed_rows"]:
        old = old_raw[(r["bat"], r["area"])]
        audit.value(old["level2"], r["level2"], "B60D raw level2")
        audit.value(old["mapped_fraction"], r["mapped_fraction"], "B60D mapped source")
        audit.value(old["composition_p_observed"], r["p_observed"], "B60D observed normalized")
        for m, old_m in MODEL_SOURCE.items():
            audit.value(old[old_m], r[m + "_raw"], "B60D raw " + m)
            audit.value(old[old_m + "_projected"], r[m + "_projected"], "B60D projected " + m)
            audit.value(old["composition_p_" + old_m], r["p_" + m], "B60D normalized " + m)
    old_area = keyed(csv_data(prior["area_endpoints.csv"]), ("area",))
    support = {r["area"]: r for r in truth["area_support"]}
    for r in truth["area_losses"]:
        old = old_area[(r["area"],)]
        source_model = MODEL_SOURCE[r["model"]]
        audit.value(old["hellinger_error_" + source_model], r["species_error"], "B60D area composition")
        audit.value(old["composition_mass_" + source_model], support[r["area"]][r["model"] + "_mass"], "B60D model mass")
        audit.value(old["composition_mass_observed"], support[r["area"]]["observed_mass"], "B60D observed mass")
    old_groups = keyed(csv_data(prior["group_model_errors.csv"]), ("endpoint", "model", "level2"))
    expected_groups = derived_groups(truth)
    for r in expected_groups:
        old = old_groups[("hellinger_composition_fixed12", MODEL_SOURCE[r["model"]], str(r["level2"]))]
        for field in ("all_areas", "eligible_areas", "status"):
            audit.value(old[field], r[field], "B60D grouped " + field)
        audit.value(old["error"], r["species_error"], "B60D grouped composition")
    old_comparison = truth["d_result"]["comparisons"]["own_food_given_shared"]["endpoint_summaries"]["hellinger_composition_fixed12"]
    losses = model_summaries(truth)
    gains = [r["total_gain"] for r in truth["group_components"]]
    signed = signs_and_deletion(gains)
    expected = {"status": "DESCRIPTIVE", "areas": 27, "groups": 6, "degenerate_areas": 0,
                "baseline_error": losses["B"]["species_error"], "candidate_error": losses["BR"]["species_error"],
                "gain": mean(gains), "relative_error_reduction": mean(gains) / losses["B"]["species_error"],
                "positive_groups": signed["positive_groups"], "leave_one_group_gain_range": signed["leave_one_group_gain_range"],
                "p_value": None, "confidence_interval": None}
    audit.nested(old_comparison, expected, "B60D comparison summary")
    old_contrasts = keyed(csv_data(prior["group_contrasts.csv"]), ("comparison", "endpoint", "level2"))
    by_group_model = {(r["level2"], r["model"]): r for r in expected_groups}
    for group in sorted({r["level2"] for r in truth["area_support"]}):
        old = old_contrasts[("own_food_given_shared", "hellinger_composition_fixed12", str(group))]
        B, BR = by_group_model[(group, "B")], by_group_model[(group, "BR")]
        for field in ("all_areas", "eligible_areas", "status"):
            audit.value(old[field], B[field], "B60D contrast group " + field)
        audit.value(old["baseline_error"], B["species_error"], "B60D contrast group B")
        audit.value(old["candidate_error"], BR["species_error"], "B60D contrast group BR")
        audit.value(old["gain"], None if B["species_error"] is None else B["species_error"] - BR["species_error"], "B60D contrast group gain")
    return expected


def gain_residuals(row):
    row = dict(row)
    row["chain_gain_residual"] = row["total_gain"] - row["genus_gain"] - row["within_gain"]
    row["product_gain_residual"] = row["within_gain"] - row["conditional_profile_gain"] - row["overlap_weight_gain"] - row["genus_support_transition_gain"]
    row["full_gain_residual"] = row["total_gain"] - row["genus_gain"] - row["conditional_profile_gain"] - row["overlap_weight_gain"] - row["genus_support_transition_gain"]
    return row


def export_expectations(truth):
    mapping = []
    for bat in truth["roster"]:
        row = truth["taxonomy"][bat]
        mapping.append({"bat": bat, "species": row["species"], "family": row["family"],
                        "genus": row["genus"], "genus_roster_species": len(truth["genus_members"][row["genus"]])})
    support = [{"level2": r["level2"], "area": r["area"], "roster_species": 12,
                "observed_total": r["observed_mass"], "B_projected_total": r["B_mass"], "BR_projected_total": r["BR_mass"],
                "status": "RETAINED" if r["retained"] else "OBSERVED_EMPTY",
                "exclusion_reason": "none" if r["retained"] else "undefined normalized composition: zero observed weight"}
               for r in truth["area_support"]]
    models = {(r["area"], r["genus"], r["model"]): r for r in truth["genus_losses"]}
    genus_gains = []
    for r in truth["genus_gains"]:
        row = {k: v for k, v in r.items() if k not in ("support_case", "common_positive", "gain_identity_residual")}
        row["status"] = "both_prediction_zero" if r["support_case"] == "both_missing" else r["support_case"]
        for m in MODEL_SOURCE:
            source = models[(r["area"], r["genus"], m)]
            row[m + "_overlap_weight"] = source["overlap_weight"]
            row[m + "_conditional_profile_error"] = source["conditional_profile_error"]
        genus_gains.append(gain_residuals(row))
    area_models = []
    for r in truth["area_losses"]:
        row = dict(r)
        row["chain_residual"] = None if r["species_error"] is None else r["species_error"] - r["genus_error"] - r["within_error"]
        area_models.append(row)
    area_components = []
    for r in truth["area_components"]:
        row = {k: v for k, v in r.items() if k != "common_multispecies_observed_mass"}
        row["common_positive_multispecies_observed_mass"] = r["common_multispecies_observed_mass"]
        area_components.append(gain_residuals(row))
    group_models = derived_groups(truth)
    for r in group_models:
        r["chain_residual"] = None if r["species_error"] is None else r["species_error"] - r["genus_error"] - r["within_error"]
    group_components = []
    for r in truth["group_components"]:
        row = {k: v for k, v in r.items() if k != "common_multispecies_observed_mass"}
        row["common_positive_multispecies_observed_mass"] = r["common_multispecies_observed_mass"]
        group_components.append(gain_residuals(row))
    genus_groups = [gain_residuals({k: v for k, v in r.items() if k not in ("roster_species", "common_positive_units")})
                    for r in derived_genus_groups(truth)]
    total = truth["overall"]["total_gain"]
    genus_summary = []
    genus_details = {}
    for genus, species in sorted(truth["genus_members"].items()):
        rows = [r for r in genus_groups if r["genus"] == genus]
        units = [r for r in truth["genus_gains"] if r["genus"] == genus]
        common = sum(r["common_positive"] for r in units)
        absent = sum(r["support_case"] == "observed_absent" for r in units)
        summary = {"genus": genus, "roster_species": len(species), "areas": 27, "groups": 6,
                   "common_positive_units": common, "observed_absent_units": absent}
        details = {}
        for c in GAIN_COLUMNS:
            value = mean(r[c] for r in rows)
            share = value / total if total != 0 else None
            summary[c] = value
            summary[c + "_signed_net_gain_share"] = share
            details[c] = {"mean_gain": value, "signed_net_gain_share": share,
                          **signs_and_deletion(r[c] for r in rows), "groups": 6,
                          "p_value": None, "confidence_interval": None}
        genus_summary.append(gain_residuals(summary))
        genus_details[genus] = {"roster_species": len(species), "common_positive_units": common,
                                "observed_absent_units": absent, "component_summaries": details}
    tables = {
        "species_genus_mapping.csv": (mapping, ["bat"]),
        "fixed12_forecasts.csv.gz": (truth["fixed_rows"], ["bat", "area"]),
        "area_support.csv": (support, ["area"]),
        "genus_model_losses.csv": (truth["genus_losses"], ["area", "genus", "model"]),
        "genus_area_gains.csv": (genus_gains, ["area", "genus"]),
        "area_model_losses.csv": (area_models, ["area", "model"]),
        "area_components.csv": (area_components, ["area"]),
        "group_model_losses.csv": (group_models, ["level2", "model"]),
        "group_components.csv": (group_components, ["level2"]),
        "genus_group_components.csv": (genus_groups, ["level2", "genus"]),
        "genus_summary.csv": (genus_summary, ["genus"]),
    }
    return tables, genus_details


def verify_actual_identities(directory, audit):
    maximum = 0.0
    undefined = 0
    for row in read_output(directory / "genus_model_losses.csv"):
        S, G, W = (float(row[k]) for k in ("species_error_contribution", "genus_error", "within_error"))
        residual = S - G - W
        require(abs(residual) <= IDENTITY_TOL, "exported genus model chain")
        maximum = max(maximum, abs(residual))
        defined = row["conditional_defined"].lower() == "true"
        P, Q = float(row["observed_genus_mass"]), float(row["predicted_genus_mass"])
        require(defined == (P > 0 and Q > 0), "exported conditional-definition mask")
        if defined:
            h = float(row["conditional_profile_error"])
            residual = W - math.sqrt(P * Q) * h
        else:
            undefined += 1
            require(row["conditional_profile_error"] == "", "undefined conditional h stays absent")
            residual = W
        require(abs(residual) <= IDENTITY_TOL, "exported within product")
        maximum = max(maximum, abs(residual))
        if int(row["roster_species"]) == 1:
            require(abs(W) <= IDENTITY_TOL, "exported singleton W")
            if defined:
                require(abs(float(row["conditional_profile_error"])) <= IDENTITY_TOL, "exported singleton h")
    require(undefined == 68, "68 undefined h values for 34 observed-absent genus units")
    for filename in ("area_model_losses.csv", "group_model_losses.csv"):
        for row in read_output(directory / filename):
            if row["status"] == "NO_OBSERVED_WEIGHT":
                require(all(row[k] == "" for k in LOSS_COLUMNS), "undefined normalized loss retained")
                continue
            residual = float(row["species_error"]) - float(row["genus_error"]) - float(row["within_error"])
            require(abs(residual) <= IDENTITY_TOL, "exported model chain " + filename)
            maximum = max(maximum, abs(residual))
    for filename in ("genus_area_gains.csv", "area_components.csv", "group_components.csv", "genus_group_components.csv", "genus_summary.csv"):
        for row in read_output(directory / filename):
            values = gain_residuals({c: float(row[c]) for c in GAIN_COLUMNS})
            for c in ("chain_gain_residual", "product_gain_residual", "full_gain_residual"):
                require(abs(values[c]) <= IDENTITY_TOL, "exported gain identity " + filename + "." + c)
                audit.value(row[c], values[c], "saved residual " + filename + "." + c)
                maximum = max(maximum, abs(values[c]))
    return maximum, undefined


def verify(atlas_path, d_path, directory, report_path):
    directory = Path(directory)
    truth = derive(atlas_path, d_path)
    audit = Audit()
    previous_summary = replay_b60d(audit, truth)
    tables, genus_details = export_expectations(truth)
    for filename, (rows, keys) in tables.items():
        compare_table(audit, directory, filename, rows, keys)
    identity_error, undefined = verify_actual_identities(directory, audit)
    result_bytes = (directory / "result.json").read_bytes()
    result = json.loads(result_bytes)
    support_expected = {
        "original_areas": 58, "original_groups": 11, "fixed_species": 12,
        "retained_areas": 27, "retained_groups": 6, "excluded_observed_empty_areas": 31,
        "genus_rosters": truth["genus_members"], "genera": 6, "multispecies_genera": 4,
        "genus_area_units": 162,
        "genus_support_counts": {"common_positive": 128, "observed_absent": 34},
        "multispecies_genus_support_counts": {"common_positive": 105, "observed_absent": 3},
        "minimum_informative_groups": 8, "broad_transfer_status": "SUPPORT_STOP",
        "no_new_area_or_taxon_exclusions": True,
        "mean_common_positive_multispecies_observed_mass": mean(r["common_multispecies_observed_mass"] for r in truth["group_components"]),
    }
    audit.nested(result, {"stage": "B60E", "attribution_status": "COMPUTED",
                         "all_attributions_descriptive": True, "broad_transfer_status": "SUPPORT_STOP",
                         "new_models_fit": False, "new_hypothesis_tests": False,
                         "total_composition_gain_previously_known": True,
                         "comparison": {"name": "own_food_given_shared", "baseline": MODEL_SOURCE["B"], "candidate": MODEL_SOURCE["BR"]},
                         "support": support_expected, "model_summaries": model_summaries(truth),
                         "component_summaries": component_summaries(truth), "genus_summaries": genus_details,
                         "claim_limits": {"independent_resource_identity_test": False, "phylogenetic_branch_length_control": False,
                                          "local_coexistence_or_temporal_turnover": False, "causal_mediation": False,
                                          "new_geographic_support": False, "vertical_or_FHD_test": False,
                                          "additional_model_comparisons": False}}, "result")
    overall = gain_residuals(truth["overall"])
    audit.nested(result["overall_gain_identity_residuals"], {c: overall[c] for c in ("chain_gain_residual", "product_gain_residual", "full_gain_residual")}, "overall identity")
    for model, row in result["model_summaries"].items():
        require(abs(row["species_error"] - row["genus_error"] - row["within_error"]) <= IDENTITY_TOL, "overall model chain")
    audit.nested(json.loads((directory / "support_census.json").read_text()), support_expected, "support census")
    receipts = result["source_receipts"]
    audit.nested(receipts, {"atlas_artifact_id": 15977111477, "atlas_archive_sha256": ATLAS_SHA,
                           "atlas_archive_bytes": ATLAS_BYTES, "atlas_members": ATLAS_MEMBERS,
                           "b60d_artifact_id": 15986724165, "b60d_archive_sha256": D_SHA,
                           "b60d_archive_bytes": D_BYTES, "b60d_result_sha256": D_RESULT_SHA,
                           "b60d_manifest_entries_verified": 20, "zip_crc": "PASS",
                           "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA}, "receipts")
    require(json.loads((directory / "source_receipts.json").read_text()) == receipts, "receipt duplicate")
    require(digest((directory / "PROTOCOL.md").read_bytes()) == PROTOCOL_SHA, "main protocol copy")
    source_file = directory / "stage_b60e_genus_composition_attribution.py"
    require(digest(source_file.read_bytes()) == receipts["analysis_sha256"], "main code receipt")
    checks = json.loads((directory / "numerical_checks.json").read_text())
    require(result["checks"] == checks, "checks duplicate")
    audit.nested(checks, {"status": "PASS", "source_hashes": "PASS", "b60d_replay": "PASS",
                          "conditional_h_undefined_rows": 68, "no_component_clipping": True,
                          "no_models_fit": True, "no_random_draws": True}, "numerical checks")
    for key, value in checks.items():
        if key.startswith("max_"):
            require(0 <= value <= IDENTITY_TOL, "main stored numerical check " + key)
    for level, values in checks["gain_identity_abs_errors"].items():
        for key, value in values.items():
            require(0 <= value <= IDENTITY_TOL, "main gain identity diagnostic " + level + "." + key)
    require(checks["minimum_raw_within_loss_component"] >= -IDENTITY_TOL, "retained raw within nonnegative tolerance")
    replay = json.loads((directory / "b60d_replay.json").read_text())
    require(result["b60d_replay"] == replay and replay["status"] == "PASS", "main D replay receipt")
    manifest = json.loads((directory / "output_manifest.json").read_text())
    require(manifest["stage"] == "B60E", "output manifest stage")
    expected_files = set(tables) | {"result.json", "source_receipts.json", "support_census.json", "numerical_checks.json", "b60d_replay.json", "PROTOCOL.md", source_file.name}
    require(set(manifest["files_sha256"]) == expected_files, "complete output manifest member set")
    for filename, expected_sha in manifest["files_sha256"].items():
        require(digest((directory / filename).read_bytes()) == expected_sha, "output manifest hash " + filename)
    report = {"stage": "B60E", "status": "PASS", "independent_implementation": "Python standard-library scalar sums; no main-module import",
              "main_result_sha256": digest(result_bytes), "independent_code_sha256": digest(Path(__file__).read_bytes()),
              "source_atlas_sha256": ATLAS_SHA, "source_b60d_sha256": D_SHA,
              "source_b60d_manifest_hashes_verified": 20, "output_manifest_hashes_verified": len(expected_files),
              "checked_values": audit.count, "checked_numeric_values": audit.numeric,
              "max_abs_error": audit.maximum, "max_abs_error_context": audit.context,
              "max_relative_scale_error": audit.scaled, "absolute_tolerance": COMPARE_TOL,
              "identity_tolerance": IDENTITY_TOL, "maximum_exported_identity_abs_error": identity_error,
              "scalar_identity_residuals": truth["scalar_checks"], "conditional_h_undefined_rows": undefined,
              "fixed_forecast_rows_verified": 696, "area_support_rows_verified": 58,
              "genus_model_rows_verified": 324, "genus_area_gain_rows_verified": 162,
              "area_model_rows_verified": 116, "area_component_rows_verified": 27,
              "group_model_rows_verified": 22, "group_component_rows_verified": 6,
              "genus_group_component_rows_verified": 36, "genus_summary_rows_verified": 6,
              "all_gain_components_and_signed_shares_verified": True,
              "coverage_and_zero_case_masks_verified": True, "singleton_behavior_verified": True,
              "original_b60d_composition_replayed": True, "broad_transfer_status": "SUPPORT_STOP",
              "no_models_fit": True, "no_new_tests": True, "no_random_draws": True}
    Path(report_path).write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas_zip")
    parser.add_argument("b60d_zip")
    parser.add_argument("b60e_result_dir")
    parser.add_argument("--report", required=True)
    arguments = parser.parse_args()
    verify(arguments.atlas_zip, arguments.b60d_zip, arguments.b60e_result_dir, arguments.report)


