"""B60E: exact attribution of the already-known B60D composition gain.

CLI: python stage_b60e_genus_composition_attribution.py ATLAS_ZIP B60D_ZIP OUTDIR
No model fitting, new comparisons, statistical tests, or main-stage imports.
"""

import hashlib
import io
import json
import os
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd


ATLAS_SHA = "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1"
ATLAS_BYTES = 41876971
ATLAS_MEMBERS = {
    "fruit_held_area_forecasts.csv.gz": "502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437",
    "source_taxon_catalogue.csv": "4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c",
}
B60D_SHA = "4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8"
B60D_BYTES = 208148
B60D_RESULT_SHA = "4e9c0a0e8bf8679e02f2490d761b228382f298e429a272a49f9c10d15d49c17b"
PROTOCOL_SHA = "6639baea4e86b667b4030470ac2775de812b2902e80e1d497042276eeb878cdb"
PROTOCOL_COMMIT = "a05439065d577bc5f6e148c13773f5a60a411187"
MODELS = {"B": "CF_background", "BR": "CF_both_R_background"}
ENDPOINT = "hellinger_composition_fixed12"
COMPARISON = "own_food_given_shared"
EXPECTED_GENERA = {
    "Artibeus": ["artibeus jamaicensis", "artibeus lituratus", "artibeus obscurus", "artibeus planirostris"],
    "Carollia": ["carollia brevicauda", "carollia perspicillata"],
    "Chiroderma": ["chiroderma villosum"],
    "Glossophaga": ["glossophaga longirostris", "glossophaga soricina"],
    "Leptonycteris": ["leptonycteris curasoae"],
    "Sturnira": ["sturnira lilium", "sturnira ludovici"],
}
GAINS = ["total_gain", "genus_gain", "within_gain", "conditional_profile_gain",
         "overlap_weight_gain", "genus_support_transition_gain"]
LOSSES = ["species_error", "genus_error", "within_error"]
RESIDUALS = ["chain_gain_residual", "product_gain_residual", "full_gain_residual"]
TOL = 1e-12
REPLAY_TOL = 1e-11


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def native(value):
    if isinstance(value, dict):
        return {str(k): native(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [native(v) for v in value]
    if isinstance(value, np.ndarray):
        return native(value.tolist())
    if isinstance(value, np.generic):
        return native(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(path, value):
    path.write_text(json.dumps(native(value), indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_csv(path, table):
    compression = {"method": "gzip", "mtime": 0} if path.name.endswith(".gz") else None
    table.to_csv(path, index=False, float_format="%.17g", compression=compression)


def checked_zip(path, expected_sha, expected_bytes, wanted=None):
    raw = path.read_bytes()
    require(len(raw) == expected_bytes and sha(raw) == expected_sha, "immutable archive bytes/SHA: " + path.name)
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        require(archive.testzip() is None, "ZIP CRC: " + path.name)
        names = [n for n in archive.namelist() if not n.endswith("/")]
        by_base = {}
        for name in names:
            base = Path(name).name
            require(base not in by_base, "unique ZIP member basename: " + base)
            by_base[base] = name
        wanted = set(by_base) if wanted is None else set(wanted)
        require(wanted <= set(by_base), "required archive members")
        return {n: archive.read(by_base[n]) for n in wanted}


def csv_bytes(data, compressed=False, round_trip=False):
    return pd.read_csv(io.BytesIO(data), compression="gzip" if compressed else None,
                       float_precision="round_trip" if round_trip else None)


class Replay:
    def __init__(self):
        self.checked = 0
        self.numeric = 0
        self.maximum = 0.0
        self.context = None

    def value(self, actual, expected, context):
        self.checked += 1
        if expected is None or (isinstance(expected, (float, np.floating)) and np.isnan(expected)):
            require(actual is None or (isinstance(actual, (float, np.floating)) and np.isnan(actual)), context)
        elif isinstance(expected, (bool, np.bool_)):
            require(actual == expected, context)
        elif isinstance(expected, (int, float, np.number)):
            self.numeric += 1
            diff = abs(float(actual) - float(expected))
            require(np.isfinite(actual) and diff <= REPLAY_TOL, context)
            if diff > self.maximum:
                self.maximum, self.context = diff, context
        else:
            require(actual == expected, context)

    def frame(self, actual, expected, keys, columns, context):
        a = actual.set_index(keys).sort_index()
        b = expected.set_index(keys).sort_index()
        require(a.index.equals(b.index), context + " keys")
        for column in columns:
            for key, av, bv in zip(a.index, a[column], b[column]):
                self.value(av, bv, f"{context}.{key}.{column}")

    def result(self):
        return {"status": "PASS", "checked_values": self.checked,
                "checked_numeric_values": self.numeric, "max_abs_error": self.maximum,
                "max_abs_error_context": self.context, "absolute_tolerance": REPLAY_TOL}


def read_inputs(atlas, prior, out):
    source = checked_zip(atlas, ATLAS_SHA, ATLAS_BYTES, ATLAS_MEMBERS)
    for name, expected in ATLAS_MEMBERS.items():
        require(sha(source[name]) == expected, "atlas member SHA: " + name)
    previous = checked_zip(prior, B60D_SHA, B60D_BYTES)
    require(sha(previous["result.json"]) == B60D_RESULT_SHA, "B60D result SHA")
    manifest = json.loads(previous["output_manifest.json"])["files_sha256"]
    require(len(manifest) == 20, "20 B60D manifest entries")
    for name, expected in manifest.items():
        require(name in previous and sha(previous[name]) == expected, "B60D manifest: " + name)
    old = json.loads(previous["result.json"])
    require(old["stage"] == "B60D" and old["primary_transfer_status"] == "SUPPORT_STOP", "B60D saved status")
    fruit = csv_bytes(source["fruit_held_area_forecasts.csv.gz"], True)
    cat = csv_bytes(source["source_taxon_catalogue.csv"])
    cat["bat"] = cat.species.str.lower().str.replace("_", " ", regex=False).str.strip()
    require(cat.bat.is_unique and len(cat) == 1141, "exact unique source catalogue")
    require(not fruit.duplicated(["bat", "area"]).any(), "unique original species-area rows")
    require((len(fruit), fruit.bat.nunique(), fruit.area.nunique(), fruit.level2.nunique()) == (802, 14, 58, 11),
            "original forecast dimensions")
    require(np.isfinite(fruit[["mapped_fraction", *MODELS.values()]]).all().all(), "finite paired source values")
    require(fruit.mapped_fraction.between(0, 1).all(), "mapped fraction bounds")
    require(fruit.groupby("area").level2.nunique().eq(1).all(), "unique area group")
    common = sorted(set.intersection(*fruit.groupby("area").bat.agg(set)))
    require(common == old["support"]["fruit"]["complete_all_area_roster"], "unchanged fixed12 roster")
    mapping = cat.set_index("bat").loc[common, ["species", "family", "genus"]].reset_index()
    observed_genera = {g: sorted(rows.bat) for g, rows in mapping.groupby("genus")}
    require(observed_genera == EXPECTED_GENERA, "frozen six-genus partition")
    mapping["genus_roster_species"] = mapping.groupby("genus").bat.transform("size")
    protocol = Path(__file__).with_name("STAGE_B60E_GENUS_COMPOSITION_ATTRIBUTION_PROTOCOL.md")
    if not protocol.is_file():
        protocol = out / "PROTOCOL.md"
    require(protocol.is_file() and sha(protocol.read_bytes()) == PROTOCOL_SHA, "frozen protocol SHA")
    receipts = {
        "atlas_artifact_id": 15977111477, "atlas_archive_sha256": ATLAS_SHA, "atlas_archive_bytes": ATLAS_BYTES,
        "atlas_members": ATLAS_MEMBERS, "b60d_artifact_id": 15986724165,
        "b60d_archive_sha256": B60D_SHA, "b60d_archive_bytes": B60D_BYTES,
        "b60d_result_sha256": B60D_RESULT_SHA, "b60d_manifest_entries_verified": 20, "zip_crc": "PASS",
        "analysis_sha256": sha(Path(__file__).read_bytes()), "protocol_sha256": PROTOCOL_SHA,
        "protocol_commit": PROTOCOL_COMMIT, "workflow_commit": os.environ.get("GITHUB_SHA"),
    }
    return fruit, common, mapping, previous, old, receipts


def gain_residuals(row):
    row["chain_gain_residual"] = row["total_gain"] - row["genus_gain"] - row["within_gain"]
    row["product_gain_residual"] = (row["within_gain"] - row["conditional_profile_gain"]
                                    - row["overlap_weight_gain"] - row["genus_support_transition_gain"])
    row["full_gain_residual"] = (row["total_gain"] - row["genus_gain"] - row["conditional_profile_gain"]
                                 - row["overlap_weight_gain"] - row["genus_support_transition_gain"])
    return row


def gain_summary(values, total_gain):
    a = np.asarray(values, dtype=float)
    require(len(a) == 6 and np.isfinite(a).all(), "six finite group attribution values")
    mean = float(a.mean())
    deleted = [(float(a.sum()) - x) / (len(a) - 1) for x in a]
    return {"mean_gain": mean, "signed_net_gain_share": mean / total_gain if total_gain != 0 else None,
            "positive_groups": int((a > TOL).sum()), "negative_groups": int((a < -TOL).sum()),
            "zero_groups": int((np.abs(a) <= TOL).sum()), "groups": len(a),
            "leave_one_group_gain_range": [min(deleted), max(deleted)],
            "p_value": None, "confidence_interval": None}


def finish_manifest(out):
    hashes = {p.name: sha(p.read_bytes()) for p in sorted(out.iterdir()) if p.is_file() and p.name != "output_manifest.json"}
    write_json(out / "output_manifest.json", {"stage": "B60E", "files_sha256": hashes})


def run(atlas, prior, out):
    out.mkdir(parents=True, exist_ok=True)
    fruit, roster, mapping, previous, old, receipts = read_inputs(atlas, prior, out)
    write_json(out / "source_receipts.json", receipts)
    write_csv(out / "species_genus_mapping.csv", mapping)
    f = fruit[fruit.bat.isin(roster)][["bat", "area", "level2", "mapped_fraction", *MODELS.values()]].copy()
    f = f.merge(mapping[["bat", "genus"]], on="bat", validate="many_to_one")
    f = f.rename(columns={v: k + "_raw" for k, v in MODELS.items()})
    for label in MODELS:
        f[label + "_projected"] = f[label + "_raw"].clip(0, 1)
    for label, column in (("observed", "mapped_fraction"), ("B", "B_projected"), ("BR", "BR_projected")):
        denominator = f.groupby("area")[column].transform("sum")
        f["p_" + label] = f[column] / denominator.where(denominator > 0)
    require(len(f) == 696 and f.groupby("area").bat.nunique().eq(12).all(), "696 complete fixed12 rows")
    write_csv(out / "fixed12_forecasts.csv.gz", f)

    support_rows = []
    for (group, area), rows in f.groupby(["level2", "area"], sort=True):
        observed = float(rows.mapped_fraction.sum())
        b, br = float(rows.B_projected.sum()), float(rows.BR_projected.sum())
        status = "OBSERVED_EMPTY" if observed == 0 else ("PREDICTION_DEGENERACY" if min(b, br) <= 0 else "RETAINED")
        support_rows.append({"level2": int(group), "area": area, "roster_species": len(rows),
                             "observed_total": observed, "B_projected_total": b, "BR_projected_total": br,
                             "status": status, "exclusion_reason": "undefined normalized composition: zero observed weight"
                             if observed == 0 else ("zero projected model total" if status == "PREDICTION_DEGENERACY" else "none")})
    area_support = pd.DataFrame(support_rows)
    write_csv(out / "area_support.csv", area_support)
    require(len(area_support) == 58 and int((area_support.status == "OBSERVED_EMPTY").sum()) == 31,
            "unchanged 58 areas and 31 observed-empty exclusions")
    if (area_support.status == "PREDICTION_DEGENERACY").any():
        write_json(out / "result.json", {"stage": "B60E", "attribution_status": "PREDICTION_DEGENERACY",
                   "all_attributions_descriptive": True, "broad_transfer_status": "SUPPORT_STOP",
                   "new_models_fit": False, "source_receipts": receipts, "area_support": area_support.to_dict("records")})
        finish_manifest(out)
        return
    positive = area_support[area_support.status == "RETAINED"]
    require(len(positive) == 27 and sorted(positive.level2.unique()) == [79, 80, 82, 83, 84, 85], "unchanged positive support")

    models, paired = [], []
    for (group, area), rows in f[f.area.isin(positive.area)].groupby(["level2", "area"], sort=True):
        rows = rows.set_index("bat").loc[roster]
        for genus, species in EXPECTED_GENERA.items():
            r = rows.loc[species]
            ps = r.p_observed.to_numpy(float)
            P = float(ps.sum())
            per_model = {}
            for label in MODELS:
                qs = r["p_" + label].to_numpy(float)
                Q = float(qs.sum())
                a = float(np.sqrt(P * Q))
                species_error = float(0.5 * np.sum((np.sqrt(ps) - np.sqrt(qs)) ** 2))
                G = float(0.5 * (np.sqrt(P) - np.sqrt(Q)) ** 2)
                W = float(a - np.sqrt(ps * qs).sum())
                defined = P > 0 and Q > 0
                h = float(0.5 * np.sum((np.sqrt(ps / P) - np.sqrt(qs / Q)) ** 2)) if defined else np.nan
                chain_residual = species_error - G - W
                product_residual = W - a * h if defined else W
                require(min(species_error, G, W) >= -TOL, "nonnegative loss contribution within tolerance")
                require(abs(chain_residual) < TOL and abs(product_residual) < TOL, "per-genus chain/product identity")
                if len(species) == 1:
                    require(abs(W) < TOL and (not defined or abs(h) < TOL), "singleton within error zero")
                record = {"level2": int(group), "area": area, "genus": genus, "roster_species": len(species),
                          "model": label, "observed_genus_mass": P, "predicted_genus_mass": Q,
                          "overlap_weight": a, "conditional_profile_error": h, "conditional_defined": bool(defined),
                          "species_error_contribution": species_error, "genus_error": G, "within_error": W,
                          "chain_residual": chain_residual, "product_residual": product_residual}
                models.append(record)
                per_model[label] = record
            b, br = per_model["B"], per_model["BR"]
            if P == 0:
                status = "observed_absent"
            elif b["predicted_genus_mass"] > 0 and br["predicted_genus_mass"] > 0:
                status = "common_positive"
            elif b["predicted_genus_mass"] > 0:
                status = "B_only"
            elif br["predicted_genus_mass"] > 0:
                status = "BR_only"
            else:
                status = "both_prediction_zero"
            profile = overlap = transition = 0.0
            if status == "common_positive":
                profile = 0.5 * (b["overlap_weight"] + br["overlap_weight"]) * (b["conditional_profile_error"] - br["conditional_profile_error"])
                overlap = 0.5 * (b["conditional_profile_error"] + br["conditional_profile_error"]) * (b["overlap_weight"] - br["overlap_weight"])
            elif status in ("B_only", "BR_only"):
                transition = b["within_error"] - br["within_error"]
            record = {"level2": int(group), "area": area, "genus": genus, "roster_species": len(species),
                      "status": status, "observed_genus_mass": P,
                      "B_genus_mass": b["predicted_genus_mass"], "BR_genus_mass": br["predicted_genus_mass"],
                      "B_overlap_weight": b["overlap_weight"], "BR_overlap_weight": br["overlap_weight"],
                      "B_conditional_profile_error": b["conditional_profile_error"], "BR_conditional_profile_error": br["conditional_profile_error"],
                      "total_gain": b["species_error_contribution"] - br["species_error_contribution"],
                      "genus_gain": b["genus_error"] - br["genus_error"],
                      "within_gain": b["within_error"] - br["within_error"],
                      "conditional_profile_gain": profile, "overlap_weight_gain": overlap,
                      "genus_support_transition_gain": transition}
            gain_residuals(record)
            require(max(abs(record[k]) for k in RESIDUALS) < TOL, "per-genus gain identities")
            paired.append(record)
    genus_models, genus_gains = pd.DataFrame(models), pd.DataFrame(paired)
    require(len(genus_models) == 324 and len(genus_gains) == 162, "complete genus-area model/contrast grid")
    require(genus_gains.status.value_counts().to_dict() == {"common_positive": 128, "observed_absent": 34},
            "frozen no-transition genus support")
    multi = genus_gains[genus_gains.roster_species > 1]
    require(multi.status.value_counts().to_dict() == {"common_positive": 105, "observed_absent": 3}, "105 common multispecies units")
    write_csv(out / "genus_model_losses.csv", genus_models)
    write_csv(out / "genus_area_gains.csv", genus_gains)

    # All 58 areas remain in the model-loss receipt, with undefined losses for observed-empty areas.
    area_model_rows = []
    for support in support_rows:
        rows = f[f.area == support["area"]]
        for label in MODELS:
            good = support["status"] == "RETAINED"
            sub = genus_models[(genus_models.area == support["area"]) & (genus_models.model == label)]
            species_error = float(0.5 * np.sum((np.sqrt(rows.p_observed) - np.sqrt(rows["p_" + label])) ** 2)) if good else np.nan
            genus_error = float(sub.genus_error.sum()) if good else np.nan
            within_error = float(sub.within_error.sum()) if good else np.nan
            residual = species_error - genus_error - within_error
            if good:
                require(abs(residual) < TOL, "per-area Hellinger chain identity")
            area_model_rows.append({"level2": support["level2"], "area": support["area"], "model": label,
                                    "status": "DESCRIPTIVE" if good else "NO_OBSERVED_WEIGHT",
                                    "species_error": species_error, "genus_error": genus_error,
                                    "within_error": within_error, "chain_residual": residual})
    area_models = pd.DataFrame(area_model_rows)
    write_csv(out / "area_model_losses.csv", area_models)
    area_components = genus_gains.groupby(["level2", "area"], as_index=False)[GAINS].sum()
    for k in RESIDUALS:
        area_components[k] = [gain_residuals(dict(r))[k] for r in area_components.to_dict("records")]
    coverage = genus_gains.assign(common_positive_multispecies_observed_mass=np.where(
        (genus_gains.status == "common_positive") & (genus_gains.roster_species > 1), genus_gains.observed_genus_mass, 0.0))
    cv = coverage.groupby(["level2", "area"], as_index=False).common_positive_multispecies_observed_mass.sum()
    area_components = area_components.merge(cv, on=["level2", "area"], validate="one_to_one")
    require(area_components.common_positive_multispecies_observed_mass.between(-TOL, 1 + TOL).all(), "observed mass coverage bounds")
    write_csv(out / "area_components.csv", area_components)

    group_models = []
    for (group, label), rows in area_models.groupby(["level2", "model"], sort=True):
        use = rows[rows.status == "DESCRIPTIVE"]
        rec = {"level2": int(group), "model": label, "all_areas": len(rows), "eligible_areas": len(use),
               "status": "DESCRIPTIVE" if len(use) else "NO_OBSERVED_WEIGHT"}
        rec.update({k: float(use[k].mean()) if len(use) else np.nan for k in LOSSES})
        rec["chain_residual"] = rec["species_error"] - rec["genus_error"] - rec["within_error"]
        group_models.append(rec)
    group_models = pd.DataFrame(group_models)
    write_csv(out / "group_model_losses.csv", group_models)
    group_components = area_components.groupby("level2", as_index=False)[GAINS + ["common_positive_multispecies_observed_mass"]].mean()
    group_components["areas"] = group_components.level2.map(area_components.groupby("level2").size())
    for k in RESIDUALS:
        group_components[k] = [gain_residuals(dict(r))[k] for r in group_components.to_dict("records")]
    write_csv(out / "group_components.csv", group_components)
    total_gain = float(group_components.total_gain.mean())
    summaries = {k: gain_summary(group_components[k], total_gain) for k in GAINS}
    overall = {k: summaries[k]["mean_gain"] for k in GAINS}
    gain_residuals(overall)
    require(max(abs(overall[k]) for k in RESIDUALS) < TOL, "full-mean attribution identities")
    model_summaries = {label: {k: float(group_models[(group_models.model == label) & (group_models.eligible_areas > 0)][k].mean())
                               for k in LOSSES} for label in MODELS}
    for v in model_summaries.values():
        v["chain_residual"] = v["species_error"] - v["genus_error"] - v["within_error"]
        require(abs(v["chain_residual"]) < TOL, "full-mean model chain identity")

    # Every genus is represented in every retained area; all genus tables retain the full denominator.
    genus_group = genus_gains.groupby(["level2", "genus"], as_index=False)[GAINS].mean()
    genus_group["areas"] = genus_group.level2.map(area_components.groupby("level2").size())
    for k in RESIDUALS:
        genus_group[k] = [gain_residuals(dict(r))[k] for r in genus_group.to_dict("records")]
    write_csv(out / "genus_group_components.csv", genus_group)
    genus_summary = []
    genus_details = {}
    for genus, rows in genus_group.groupby("genus", sort=True):
        u = genus_gains[genus_gains.genus == genus]
        rec = {"genus": genus, "roster_species": len(EXPECTED_GENERA[genus]), "areas": 27, "groups": 6,
               "common_positive_units": int((u.status == "common_positive").sum()),
               "observed_absent_units": int((u.status == "observed_absent").sum())}
        components = {k: gain_summary(rows[k], total_gain) for k in GAINS}
        for k, value in components.items():
            rec[k] = value["mean_gain"]
            rec[k + "_signed_net_gain_share"] = value["signed_net_gain_share"]
        gain_residuals(rec)
        genus_summary.append(rec)
        genus_details[genus] = {"roster_species": len(EXPECTED_GENERA[genus]), "common_positive_units": rec["common_positive_units"],
                                "observed_absent_units": rec["observed_absent_units"], "component_summaries": components}
    genus_summary = pd.DataFrame(genus_summary)
    write_csv(out / "genus_summary.csv", genus_summary)
    for k in GAINS:
        require(abs(float(genus_summary[k].sum()) - overall[k]) < TOL, "genus contributions sum to full mean: " + k)

    # Independent of the attribution arithmetic: replay every fixed12 source and prior composition value.
    replay = Replay()
    old_f = csv_bytes(previous["processed_forecasts.csv.gz"], True, True)
    old_f = old_f[old_f.composition_roster]
    old_f = old_f.rename(columns={"CF_background": "B_raw", "CF_both_R_background": "BR_raw",
        "CF_background_projected": "B_projected", "CF_both_R_background_projected": "BR_projected",
        "composition_p_observed": "p_observed", "composition_p_CF_background": "p_B",
        "composition_p_CF_both_R_background": "p_BR"})
    replay.frame(f, old_f, ["bat", "area"], ["level2", "mapped_fraction", "B_raw", "BR_raw", "B_projected", "BR_projected",
                 "p_observed", "p_B", "p_BR"], "fixed12_forecasts")
    old_area = csv_bytes(previous["area_endpoints.csv"], round_trip=True).set_index("area")
    for row in area_models.to_dict("records"):
        replay.value(row["species_error"], old_area.loc[row["area"], "hellinger_error_" + MODELS[row["model"]]],
                     "area_composition." + row["area"] + "." + row["model"])
    old_group = csv_bytes(previous["group_model_errors.csv"], round_trip=True)
    old_group = old_group[old_group.endpoint == ENDPOINT].set_index(["level2", "model"])
    for row in group_models.to_dict("records"):
        old_row = old_group.loc[(row["level2"], MODELS[row["model"]])]
        for new_key, old_key in (("species_error", "error"), ("all_areas", "all_areas"), ("eligible_areas", "eligible_areas"), ("status", "status")):
            replay.value(row[new_key], old_row[old_key], f"group_model.{row['level2']}.{row['model']}.{new_key}")
    old_contrast = csv_bytes(previous["group_contrasts.csv"], round_trip=True)
    old_contrast = old_contrast[(old_contrast.endpoint == ENDPOINT) & (old_contrast.comparison == COMPARISON)].set_index("level2")
    for row in group_components.to_dict("records"):
        replay.value(row["total_gain"], old_contrast.loc[row["level2"], "gain"], "group_contrast." + str(row["level2"]))
    old_full = old["comparisons"][COMPARISON]["endpoint_summaries"][ENDPOINT]
    for actual, key in ((model_summaries["B"]["species_error"], "baseline_error"),
                        (model_summaries["BR"]["species_error"], "candidate_error"), (total_gain, "gain"),
                        (total_gain / model_summaries["B"]["species_error"], "relative_error_reduction"),
                        (summaries["total_gain"]["positive_groups"], "positive_groups"), (27, "areas"), (6, "groups")):
        replay.value(actual, old_full[key], "full_contrast." + key)
    for i, value in enumerate(summaries["total_gain"]["leave_one_group_gain_range"]):
        replay.value(value, old_full["leave_one_group_gain_range"][i], "full_contrast.leave_one_group[" + str(i) + "]")
    replay_result = replay.result()
    replay_result["reference_result_sha256"] = B60D_RESULT_SHA
    write_json(out / "b60d_replay.json", replay_result)

    support = {"original_areas": 58, "original_groups": 11, "fixed_species": 12,
               "retained_areas": 27, "retained_groups": 6, "excluded_observed_empty_areas": 31,
               "genus_rosters": EXPECTED_GENERA, "genera": 6, "multispecies_genera": 4,
               "genus_area_units": 162, "genus_support_counts": genus_gains.status.value_counts().to_dict(),
               "multispecies_genus_support_counts": multi.status.value_counts().to_dict(),
               "minimum_informative_groups": 8, "broad_transfer_status": "SUPPORT_STOP",
               "no_new_area_or_taxon_exclusions": True,
               "mean_common_positive_multispecies_observed_mass": float(group_components.common_positive_multispecies_observed_mass.mean())}
    write_json(out / "support_census.json", support)
    levels = {"genus_area": genus_gains, "area": area_components, "group": group_components,
              "genus_group": genus_group, "genus_summary": genus_summary}
    gain_errors = {level: {k: float(table[k].abs().max()) for k in RESIDUALS} for level, table in levels.items()}
    gain_errors["overall"] = {k: abs(overall[k]) for k in RESIDUALS}
    require(max(v for level in gain_errors.values() for v in level.values()) < TOL, "all aggregation gain identities")
    singleton = genus_gains[genus_gains.roster_species == 1]
    singleton_max = float(singleton[["within_gain", "conditional_profile_gain", "overlap_weight_gain", "genus_support_transition_gain"]].abs().to_numpy().max())
    require(singleton_max < TOL, "singleton attribution zero")
    require((genus_gains.genus_support_transition_gain == 0).all(), "zero expected support-transition gain")
    checks = {"status": "PASS", "source_hashes": "PASS", "b60d_replay": "PASS",
              "max_genus_model_chain_abs_error": float(genus_models.chain_residual.abs().max()),
              "max_genus_model_product_abs_error": float(genus_models.product_residual.abs().max()),
              "max_area_model_chain_abs_error": float(area_models.chain_residual.abs().max()),
              "max_group_model_chain_abs_error": float(group_models.chain_residual.abs().max()),
              "gain_identity_abs_errors": gain_errors, "max_singleton_gain_abs_error": singleton_max,
              "minimum_raw_within_loss_component": float(genus_models.within_error.min()),
              "conditional_h_undefined_rows": int(genus_models.conditional_profile_error.isna().sum()),
              "no_component_clipping": True, "no_models_fit": True, "no_random_draws": True}
    write_json(out / "numerical_checks.json", checks)
    result = {"stage": "B60E", "attribution_status": "COMPUTED", "all_attributions_descriptive": True,
              "broad_transfer_status": "SUPPORT_STOP", "new_models_fit": False, "new_hypothesis_tests": False,
              "total_composition_gain_previously_known": True,
              "comparison": {"name": COMPARISON, "baseline": MODELS["B"], "candidate": MODELS["BR"]},
              "source_receipts": receipts, "support": support, "model_summaries": model_summaries,
              "component_summaries": summaries, "genus_summaries": genus_details,
              "overall_gain_identity_residuals": {k: overall[k] for k in RESIDUALS},
              "b60d_replay": replay_result, "checks": checks,
              "claim_limits": {"independent_resource_identity_test": False, "phylogenetic_branch_length_control": False,
                               "local_coexistence_or_temporal_turnover": False, "causal_mediation": False,
                               "new_geographic_support": False, "vertical_or_FHD_test": False,
                               "additional_model_comparisons": False}}
    write_json(out / "result.json", result)
    finish_manifest(out)
    print(json.dumps(native({"stage": "B60E", "attribution_status": "COMPUTED", "broad_transfer_status": "SUPPORT_STOP",
                             "model_summaries": model_summaries, "component_summaries": summaries,
                             "coverage": support["mean_common_positive_multispecies_observed_mass"],
                             "b60d_replay": replay_result}), indent=2, allow_nan=False))


if __name__ == "__main__":
    require(len(sys.argv) == 4, "usage: script ATLAS_ZIP B60D_ZIP OUTDIR")
    run(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
