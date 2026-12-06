#!/usr/bin/env python3
"""Reconstruct FG5 scores from saved predictions; never import or fit a model."""
import argparse
import csv
import hashlib
import io
import json
import math
import zipfile
from collections import defaultdict
from pathlib import Path

GUILDS = {
    "canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
    "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"],
}
MODELS = ["CF", "CF_BG", "CF_BG_OWN", "CF_BG_OPP", "CF_BG_SAME", "CF_BG_OWN_OPP", "CF_BG_OWN_HALF"]
CONTRASTS = {
    "own_vs_opposing_primary": ("CF_BG_OPP", "CF_BG_OWN"),
    "own_vs_background": ("CF_BG", "CF_BG_OWN"),
    "own_vs_same_guild": ("CF_BG_SAME", "CF_BG_OWN"),
    "own_conditional_on_opposing": ("CF_BG_OPP", "CF_BG_OWN_OPP"),
    "upper_half_given_own_secondary": ("CF_BG_OWN", "CF_BG_OWN_HALF"),
    "total_resource_context_only": ("CF", "CF_BG_OWN"),
}
FOLDS = {"core": ["79", "80", "82", "83", "84"], "broad": ["79", "80", "82", "83", "84", "85"]}
PROTOCOL_COMMIT = "db10221d25d17c4d77eff913d82bc091525e5902"
PROTOCOL_SHA = "e1436114d71cab7366b0135b95879d70a05aed2b3cb0e6c7cbc0d5e02beeb69f"
FG4_ZIP_SHA = "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a"
KEYS = ["frame", "guild", "bat", "level2", "area"]
TOL = 1e-12


def sha(b):
    return hashlib.sha256(b).hexdigest()


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def key(row):
    return tuple(row[k] for k in KEYS)


def mean(values):
    values = list(values)
    return math.fsum(values) / len(values)


def close(a, b, label, tolerance=TOL):
    assert math.isfinite(a) and math.isfinite(b), label
    difference = abs(a - b)
    assert difference <= tolerance, (label, a, b, difference)
    return difference


def sigmoid(eta):
    if eta >= 0:
        return 1 / (1 + math.exp(-eta))
    value = math.exp(eta)
    return value / (1 + value)


def cross_entropy(y, eta):
    return max(eta, 0) + math.log1p(math.exp(-abs(eta))) - y * eta


def score_table(predictions, ce=False):
    grouped = defaultdict(lambda: defaultdict(list))
    for r in predictions:
        species_fold = tuple(r[k] for k in KEYS[:-1])
        y = float(r["observed"])
        assert 0 <= y <= 1
        for model in MODELS:
            value = cross_entropy(y, float(r["eta_" + model])) if ce else (y - float(r[model])) ** 2
            assert math.isfinite(value) and value >= -TOL
            grouped[species_fold][model].append(value)
    assert len(grouped) == 66
    return {k: {m: mean(v) for m, v in q.items()} for k, q in grouped.items()}


def summarize(table, ce=False):
    output = {}
    for frame, folds in FOLDS.items():
        guild_values, fold_values = {}, {}
        for guild, species in GUILDS.items():
            fold = {f: {m: mean(table[frame, guild, bat, f][m] for bat in species) for m in MODELS} for f in folds}
            fold_values[guild] = fold
            avg = {m: mean(fold[f][m] for f in folds) for m in MODELS}
            comparisons = {}
            for tag, (base, model) in CONTRASTS.items():
                d = {f: fold[f][base] - fold[f][model] for f in folds}
                leave = [mean(v for other, v in d.items() if other != held) for held in folds]
                comparisons[tag] = {
                    "mean_gain": mean(d.values()), "relative_gain": mean(d.values()) / avg[base] if avg[base] > 0 else None,
                    "positive_folds": sum(x > 0 for x in d.values()), "fold_gains": d,
                    "leave_one_fold_min": min(leave), "leave_one_fold_max": max(leave),
                }
            guild_values[guild] = {
                "species": species, "genera": len({s.split()[0] for s in species}), "folds": len(folds),
                "mean_fractional_cross_entropy" if ce else "mean_mse": avg, "contrasts": comparisons,
            }
        differences = {}
        for tag, (base, model) in CONTRASTS.items():
            c, u = fold_values["canopy"], fold_values["understory"]
            d = {f: (c[f][base] - c[f][model]) - (u[f][base] - u[f][model]) for f in folds}
            leave = [mean(v for other, v in d.items() if other != held) for held in folds]
            differences[tag] = {"canopy_minus_understory_gain": mean(d.values()), "fold_differences": d,
                                "positive_folds": sum(v > 0 for v in d.values()),
                                "leave_one_fold_min": min(leave), "leave_one_fold_max": max(leave)}
        output[frame] = {"guilds": guild_values, "between_guild_gain_differences": differences}
    return output


def compare_nested(actual, reported, path=""):
    if isinstance(actual, dict):
        assert actual.keys() == reported.keys(), (path, actual.keys(), reported.keys())
        return max([0.] + [compare_nested(actual[k], reported[k], path + "/" + k) for k in actual])
    if isinstance(actual, list):
        assert len(actual) == len(reported), path
        return max([0.] + [compare_nested(a, b, path + "/" + str(i)) for i, (a, b) in enumerate(zip(actual, reported))])
    if isinstance(actual, (int, float)) and not isinstance(actual, bool):
        return close(float(actual), float(reported), path)
    assert actual == reported, (path, actual, reported)
    return 0.


def flags(arms):
    within, between = {}, {}
    for arm, frames in arms.items():
        within[arm] = {}
        for guild in GUILDS:
            checks = {}
            for frame, folds in FOLDS.items():
                d = frames[frame]["guilds"][guild]["contrasts"]["own_vs_opposing_primary"]
                checks[frame] = {"mean_positive": d["mean_gain"] > 0,
                                 "at_least_two_thirds_positive": 3 * d["positive_folds"] >= 2 * len(folds),
                                 "every_leave_one_fold_positive": d["leave_one_fold_min"] > 0}
            within[arm][guild] = {"passes_both_geographies": all(all(v.values()) for v in checks.values()), "components": checks}
        checks = {}
        for frame, folds in FOLDS.items():
            d = frames[frame]["between_guild_gain_differences"]["own_vs_opposing_primary"]
            checks[frame] = {"mean_favors_understory": d["canopy_minus_understory_gain"] < 0,
                             "at_least_two_thirds_favor_understory": 3 * sum(v < 0 for v in d["fold_differences"].values()) >= 2 * len(folds),
                             "every_leave_one_fold_favors_understory": d["leave_one_fold_max"] < 0}
        between[arm] = {"passes_both_geographies": all(all(v.values()) for v in checks.values()), "components": checks}
    robust = all(within[a]["understory"]["passes_both_geographies"] for a in ["fractional_logit", "clipped_ridge"])
    return within, between, robust


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fg5-root", type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument("--fg4-zip", type=Path, default=Path(__file__).resolve().parents[2] / "fg4_work/inputs/fg4_verified.zip")
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--fits-complete", action="store_true", help="Use only after root confirms all frozen FG5 fits are complete")
    args = p.parse_args()
    if not args.fits_complete:
        raise SystemExit("Verifier prepared. No new scores computed. Supply --fits-complete after the parent completion notice.")
    newroot = args.fg5_root.resolve()
    folder = newroot / "fg5_results"
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    assert sha((newroot / "FG5_BOUNDED_RESPONSE_PROTOCOL.md").read_bytes()) == PROTOCOL_SHA
    manifest = json.loads((folder / "manifest.json").read_text())
    assert manifest["audit_only"] is False and manifest["protocol_commit"] == PROTOCOL_COMMIT
    assert manifest["protocol_sha256"] == PROTOCOL_SHA
    assert manifest["code_sha256"] == sha((newroot / "fg5_bounded_response.py").read_bytes())
    assert manifest["reference_solver_sha256"] == sha((newroot / "fg5_independent_solver.py").read_bytes())
    for name, info in manifest["files"].items():
        content = (folder / name).read_bytes()
        assert len(content) == info["bytes"] and sha(content) == info["sha256"], name
    raw = args.fg4_zip.read_bytes()
    assert sha(raw) == FG4_ZIP_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        old = list(csv.DictReader(io.StringIO(z.read("held_predictions.csv").decode())))
    bounded = rows(folder / "fractional_logit_predictions.csv")
    clipped = rows(folder / "clipped_ridge_predictions.csv")
    collections = {"raw_ridge": old, "clipped_ridge": clipped, "fractional_logit": bounded}
    lookups = {}
    for name, data in collections.items():
        lookups[name] = {key(r): r for r in data}
        assert len(data) == len(lookups[name]) == 318
        assert lookups[name].keys() == lookups["raw_ridge"].keys()
    expected_species_folds = {(f, g, b, h) for f, folds in FOLDS.items() for g, bats in GUILDS.items() for b in bats for h in folds}
    assert {k[:-1] for k in lookups["raw_ridge"]} == expected_species_folds
    response_error = projection_error = probability_error = 0.
    raw_removed = defaultdict(lambda: defaultdict(list))
    for k, oldrow in lookups["raw_ridge"].items():
        y = float(oldrow["observed"])
        assert 0 <= y <= 1
        for name in ["fractional_logit", "clipped_ridge"]:
            response_error = max(response_error, close(y, float(lookups[name][k]["observed"]), "unchanged response"))
        for model in MODELS:
            eta = float(lookups["fractional_logit"][k]["eta_" + model])
            probability = float(lookups["fractional_logit"][k][model])
            assert math.isfinite(eta) and 0 <= probability <= 1
            probability_error = max(probability_error, close(probability, sigmoid(eta), "saved eta/probability"))
            raw_prediction = float(oldrow[model])
            projected = float(lookups["clipped_ridge"][k][model])
            projection_error = max(projection_error, close(projected, min(1., max(0., raw_prediction)), "interval projection"))
            before, after = (y - raw_prediction) ** 2, (y - projected) ** 2
            assert after <= before + TOL, "projection increased an individual squared error"
            raw_removed[k[:-1]][model].append(before - after)
    loss_tables = {name: score_table(data) for name, data in collections.items()}
    ce_table = score_table(bounded, ce=True)
    loss_difference = 0.
    for name, actual in list(loss_tables.items()) + [("fractional_logit_ce", ce_table)]:
        filename = "fractional_logit_species_fold_cross_entropy.csv" if name == "fractional_logit_ce" else name + "_species_fold_mse.csv"
        reported = rows(folder / filename)
        stored = {tuple(r[k] for k in KEYS[:-1]): r for r in reported}
        assert len(reported) == len(stored) == 66 and stored.keys() == actual.keys()
        for k, q in actual.items():
            for model in MODELS:
                loss_difference = max(loss_difference, close(q[model], float(stored[k][model]), filename))
    arms = {name: summarize(table) for name, table in loss_tables.items()}
    ce = summarize(ce_table, ce=True)
    within, between, robust = flags(arms)

    # Inspect the published result only after the independent reconstruction above.
    reported = json.loads((folder / "result.json").read_text())
    assert reported["stage"] == "FG5" and reported["protocol_commit"] == PROTOCOL_COMMIT
    summary_error = compare_nested(arms, reported["arms_mse"], "arms_mse")
    summary_error = max(summary_error, compare_nested(ce, reported["fractional_logit_cross_entropy_secondary"], "CE"))
    compare_nested(within, reported["within_guild_consistency"], "within_flags")
    compare_nested(between, reported["between_guild_direction_consistency"], "between_flags")
    assert robust == reported["understory_robust_to_both_bounded_treatments"]
    removal = []
    every_model_removed = {}
    identity_error = 0.
    for frame in FOLDS:
        every_model_removed[frame] = {}
        for guild in GUILDS:
            r, c = arms["raw_ridge"][frame]["guilds"][guild], arms["clipped_ridge"][frame]["guilds"][guild]
            removed = {m: r["mean_mse"][m] - c["mean_mse"][m] for m in MODELS}
            assert min(removed.values()) >= -TOL
            every_model_removed[frame][guild] = removed
            ro, rw = removed["CF_BG_OPP"], removed["CF_BG_OWN"]
            dr, dc = (q["contrasts"]["own_vs_opposing_primary"]["mean_gain"] for q in [r, c])
            err = close(dc, dr - (ro - rw), "gain-removal identity")
            identity_error = max(identity_error, err)
            removal.append({"frame": frame, "guild": guild, "raw_gain": dr, "clipped_gain": dc,
                            "opposing_mse_removed": ro, "own_mse_removed": rw,
                            "relative_outside_error_advantage": ro - rw,
                            "fraction_of_raw_gain_removed": (dr - dc) / dr if dr > 0 else None, "identity_error": err})
    decomposition_error = compare_nested(removal, reported["projection_gain_decomposition"], "projection decomposition")
    stored_removal = rows(folder / "projection_gain_decomposition.csv")
    assert len(stored_removal) == 4
    for actual, stored in zip(removal, stored_removal):
        for name, value in actual.items():
            if name in ["frame", "guild"]:
                assert stored[name] == value
            elif value is None:
                assert stored[name] == ""
            else:
                decomposition_error = max(decomposition_error, close(value, float(stored[name]), "decomposition CSV"))

    diagnostics = rows(folder / "fit_diagnostics.csv")
    expected_fits = {k + (model,) for k in expected_species_folds for model in MODELS}
    dkeys = {tuple(r[k] for k in KEYS[:-1]) + (r["model"],) for r in diagnostics}
    assert len(diagnostics) == len(dkeys) == 462 and dkeys == expected_fits
    assert len(json.loads((folder / "fitted_parameters.json").read_text())) == 462
    bounds = {"newton_gradient_inf": 1e-10, "reference_gradient_inf": 1e-8,
              "objective_difference": 1e-10, "prediction_difference": 1e-6, "beta_difference": 1e-6}
    diagnostic_max = {}
    for name, limit in bounds.items():
        values = [float(r[name]) for r in diagnostics]
        assert all(math.isfinite(v) and 0 <= v <= limit for v in values), name
        diagnostic_max[name] = max(values)
    assert all(0 <= float(r["held_min"]) <= float(r["held_max"]) <= 1 for r in diagnostics)
    for r in diagnostics:
        held_n = sum(key(x)[:-1] == tuple(r[k] for k in KEYS[:-1]) for x in bounded)
        area_n = 25 if r["frame"] == "core" else 30
        assert int(r["held_n"]) == held_n and int(r["train_n"]) == area_n - held_n
    v = reported["verification"]
    assert v["prediction_rows_per_model"] == 318 and v["species_fold_pairs"] == 66 and v["new_fits"] == 462
    assert v["FG4_models_refitted"] == 0 and v["bounded_out_of_range_predictions"] == 0 and v["projection_rowwise_inequality_pass"] is True
    failures = sum(r["reference_optimizer_success"].lower() == "false" for r in diagnostics)
    assert failures == v["reference_false_success_flags_but_certified"]
    cert_mapping = {"newton_gradient_inf": "newton_max_gradient_inf", "reference_gradient_inf": "reference_max_gradient_inf",
                    "objective_difference": "solver_max_objective_difference", "prediction_difference": "solver_max_prediction_difference",
                    "beta_difference": "solver_max_beta_difference"}
    for source, dest in cert_mapping.items():
        close(diagnostic_max[source], v[dest], dest)
    probabilities = [float(r[m]) for r in bounded for m in MODELS]
    close(min(probabilities), v["bounded_probability_min"], "probability minimum")
    close(max(probabilities), v["bounded_probability_max"], "probability maximum")
    review = {
        "status": "PASS", "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
        "main_model_code_imported": False, "new_models_fitted_by_verifier": 0,
        "published_result_opened_after_independent_score_reconstruction": True,
        "prediction_rows_per_arm": 318, "model_columns_per_arm": 7, "species_fold_rows_per_score_table": 66,
        "fit_diagnostics_rows": 462, "all_manifest_output_hashes_verified": True,
        "old_prediction_key_set_identical": True, "response_max_abs_difference": response_error,
        "eta_probability_max_abs_difference": probability_error,
        "species_fold_score_max_abs_difference": loss_difference,
        "all_aggregate_contrast_and_CE_max_abs_difference": summary_error,
        "all_descriptive_consistency_flags_match": True,
        "projection_probability_max_abs_difference": projection_error,
        "projection_rowwise_squared_error_inequality": True,
        "projection_gain_removal_identity_max_abs_error": identity_error,
        "projection_published_decomposition_max_abs_difference": decomposition_error,
        "all_model_MSE_removed_by_projection": every_model_removed,
        "numerical_certificate_maxima": diagnostic_max,
        "reference_status_false_but_all_numerical_checks_pass": failures,
        "bounded_probability_range": [min(probabilities), max(probabilities)],
        "within_guild_consistency": within, "between_guild_direction_consistency": between,
        "understory_robust_to_both_bounded_treatments": robust,
        "recomputed_primary": {a: {f: {g: q["guilds"][g]["contrasts"]["own_vs_opposing_primary"] for g in GUILDS} for f, q in fs.items()} for a, fs in arms.items()},
        "code_sha256": manifest["code_sha256"], "independent_verifier_sha256": sha(Path(__file__).read_bytes()),
    }
    (output / "independent_scoring_review.json").write_text(json.dumps(review, indent=2) + "\n")
    lines = ["# FG5 independent scoring review", "", "**PASS.** Saved predictions were reconstructed without importing any fitting code or fitting any new model.", "",
             "The published result was opened only after all independent species-fold scores, guild/fold aggregates, contrasts and consistency flags had been computed.", "",
             "## Primary MSE contrast", "", "Gain = opposing-model MSE minus own-model MSE. Equal area, then equal species, then equal fold weights.", "",
             "| Arm | Geography | Guild | Own MSE | Opposing MSE | Relative gain | Positive folds |", "|---|---|---|---:|---:|---:|---:|"]
    for arm, fs in arms.items():
        for frame, q in fs.items():
            for guild in GUILDS:
                x = q["guilds"][guild]
                p = x["contrasts"]["own_vs_opposing_primary"]
                lines.append(f"| {arm} | {frame} | {guild} | {x['mean_mse']['CF_BG_OWN']:.10f} | {x['mean_mse']['CF_BG_OPP']:.10f} | {100*p['relative_gain']:.4f}% | {p['positive_folds']}/{x['folds']} |")
    lines.extend(["", "## Verification", "",
                  f"- 318 prediction rows per arm; all 66 species-fold combinations and 462 fit diagnostics are present.",
                  f"- Species-fold MSE and fractional cross-entropy maximum difference: {loss_difference:.4g}.",
                  f"- Every primary and secondary contrast, fold count, leave-one-fold range and CE aggregate matches; maximum difference: {summary_error:.4g}.",
                  f"- Saved probabilities agree with stable sigmoid of saved eta within {probability_error:.4g}.",
                  f"- Projection is exactly clip(raw,0,1) within {projection_error:.4g}, never increases an individual squared error, and satisfies the gain-removal identity within {identity_error:.4g}.",
                  "- All descriptive within-guild and between-guild consistency flags match the frozen specification.",
                  "- All saved numerical certificates satisfy the frozen gradient/objective/prediction thresholds. This audit checks the certificates, not a third independent refit.",
                  "", f"Understory robust-to-both-bounded-treatments flag: **{robust}**. This is a descriptive sensitivity flag, not a significance test.",
                  "", "All detailed components and code/input provenance are retained in `independent_scoring_review.json` and the preceding input replay receipt."])
    (output / "SCORING_REVIEW.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({k: review[k] for k in ["status", "prediction_rows_per_arm", "species_fold_rows_per_score_table", "fit_diagnostics_rows", "species_fold_score_max_abs_difference", "all_aggregate_contrast_and_CE_max_abs_difference", "all_descriptive_consistency_flags_match", "projection_rowwise_squared_error_inequality", "understory_robust_to_both_bounded_treatments"]}, indent=2))


if __name__ == "__main__":
    main()
