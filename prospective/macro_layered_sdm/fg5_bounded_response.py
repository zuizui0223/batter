"""FG5 fixed-data fractional-logit sensitivity; never refit FG4 ridge models."""
import argparse
import hashlib
import io
import json
import platform
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.special import expit

HERE = Path(__file__).resolve().parent
PROTOCOL_COMMIT = "db10221d25d17c4d77eff913d82bc091525e5902"
PROTOCOL_SHA = "e1436114d71cab7366b0135b95879d70a05aed2b3cb0e6c7cbc0d5e02beeb69f"
FG4_CODE_SHA = "0cee121e5fe2a531452ccc96f379178ab508625540bc084aa0c858f60164920d"
REFERENCE_SOLVER_SHA = "02db0819bd0a3b948bef772e90b6366a38a8b5cf8ce1d56afe5243e1f50c0dc7"
INPUT_PINS = {"fg4.zip": "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a",
              "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e"}
DESIGN_ZIP_SHA = "9e42c492d6d3a54ba8ac19ea1b5925f3efbd8390591b29ae442f8e3ff13f5014"
DESIGN_CSV_SHA = "1d68821de5fd11f22c45ef828260185b143961ea66b89f5efbf62b58281d6f45"
NATIVE_ADD_SHA = "34c5d540ca85a3ab10ae34ec35f7cc5c2d311ba40e1739d8a1188f5cde76adfa"
PENALTY = .05


def require(value, message):
    if not bool(value):
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def dump(value):
    return json.dumps(value, indent=2, allow_nan=False,
                      default=lambda x: x.item() if isinstance(x, np.generic) else str(x))


def table(raw, **kwargs):
    return pd.read_csv(io.BytesIO(raw), **kwargs)


def archive(path, pin):
    raw = path.read_bytes()
    require(sha(raw) == pin, path.name + " SHA256")
    z = zipfile.ZipFile(io.BytesIO(raw))
    require(z.testzip() is None, path.name + " CRC")
    return z


require(sha((HERE / "fg4_expanded_guild_macro.py").read_bytes()) == FG4_CODE_SHA, "frozen FG4 helper source")
# Import constants and the pure aggregation function only; no FG4 fit is called.
from fg4_expanded_guild_macro import GUILDS, SPECIES, BASE, MODELS, CONTRASTS, summary


def prepare(root, out):
    require(sha((HERE / "FG5_BOUNDED_RESPONSE_PROTOCOL.md").read_bytes()) == PROTOCOL_SHA, "frozen FG5 protocol")
    z = archive(root / "fg4.zip", INPUT_PINS["fg4.zip"])
    manifest = json.loads(z.read("manifest.json"))
    for name, item in manifest["files"].items():
        require(sha(z.read(name)) == item["sha256"], "FG4 member " + name)
    old = json.loads(z.read("result.json"))
    support = json.loads(z.read("source_support.json"))
    require(old["fixed_cohort"] == GUILDS and support["fixed_cohort"] == GUILDS, "identical cohort")
    E = table(z.read("area_predictors.csv"), dtype={"area": str, "level2": str})
    Y = table(z.read("species_area_mapped_fraction.csv"), index_col=0)
    old_pred = table(z.read("held_predictions.csv"), dtype={"level2": str})
    food = table(z.read("external_food_sets.csv"), dtype=str, keep_default_na=False)
    require(len(E) == 63 and Y.shape == (63, 6) and len(food) == 2302 and len(old_pred) == 318, "FG4 table census")
    require(not food.duplicated(["frame", "level2", "bat", "accepted_id"]).any(), "unique fixed food taxa")
    n = archive(root / "b58f.zip", INPUT_PINS["b58f.zip"])
    native = table(n.read("plant_native_areas.csv"), dtype=str, keep_default_na=False)
    raw = (HERE / "fg3_source_audit/candidate_native_areas.csv").read_bytes()
    require(sha(raw) == NATIVE_ADD_SHA, "Piper native addition pin")
    extra = table(raw, dtype=str, keep_default_na=False)
    extra.accepted_id = extra.accepted_id.str.replace(r"\.0$", "", regex=True)
    native = pd.concat([native, extra[extra.accepted_id.eq("2559296")]], ignore_index=True).drop_duplicates()
    plants = {p: set(q.area) for p, q in native.groupby("accepted_id")}
    require(set(food.accepted_id) <= set(plants), "all fixed plant IDs have native areas")
    rows = []
    for frame, hi in [("core", 84), ("broad", 85)]:
        e = E[E.level2.astype(int).between(79, hi)].sort_values("area")
        fs = support["frames"][frame]
        require(len(e) == fs["areas"] and int(e.parent_n.sum()) == fs["parents"], "fixed geographic support")
        for held in fs["eligible_folds"]:
            q = food[food.frame.eq(frame) & food.level2.eq(held)]
            sets = {s: set(q.loc[q.bat.eq(s), "accepted_id"]) for s in SPECIES}
            require(min(map(len, sets.values())) >= 3, "unchanged external food support")
            union = set.union(*sets.values())
            resources = {s: [sum(a in plants[p] for p in ids) / len(ids) for a in e.area] for s, ids in sets.items()}
            bg = [sum(a in plants[p] for p in union) / len(union) for a in e.area]
            for guild, species in GUILDS.items():
                opposite = GUILDS["understory" if guild == "canopy" else "canopy"]
                opposing = np.mean([resources[s] for s in opposite], axis=0)
                for bat in species:
                    same = np.mean([resources[s] for s in species if s != bat], axis=0)
                    for j, a in enumerate(e.to_dict("records")):
                        rows.append({"frame": frame, "held_level2": held, "role": "held" if a["level2"] == held else "train",
                                     "area": a["area"], "area_level2": a["level2"], "bat": bat, "guild": guild,
                                     "parent_n": int(a["parent_n"]), **{c: a[c] for c in BASE + ["rel_half"]},
                                     "own_resource": resources[bat][j], "opposing_resource": opposing[j],
                                     "same_resource": same[j], "background_resource": bg[j], "own_native_taxa": len(sets[bat])})
    design = pd.DataFrame(rows)
    keys = ["frame", "held_level2", "area", "bat"]
    require(len(design) == 1830 and design.role.eq("held").sum() == 318 and not design.duplicated(keys).any(), "complete fixed design")
    iz = archive(HERE / "fg5_input_audit.zip", DESIGN_ZIP_SHA)
    raw = iz.read("frozen_fg5_predictors.csv")
    require(sha(raw) == DESIGN_CSV_SHA, "independent full-design snapshot")
    reference = table(raw, dtype={"held_level2": str, "area_level2": str}).set_index(keys).sort_index()
    actual = design.set_index(keys).sort_index()
    require(actual.index.equals(reference.index) and set(actual.columns) == set(reference.columns), "independent design keys")
    error = 0.0
    for c in actual:
        if pd.api.types.is_numeric_dtype(actual[c]):
            d = float(np.max(np.abs(actual[c].to_numpy() - reference[c].to_numpy())))
            require(d < 1e-12, "independent full-design column " + c)
            error = max(error, d)
        else:
            require(actual[c].equals(reference[c]), "independent design labels " + c)
    design.to_csv(out / "frozen_design_replay.csv", index=False)
    # Only exact replay of already known FG4 values is performed in prepare().
    check = design[design.role.eq("held")].rename(columns={"held_level2": "level2"})
    k = ["frame", "level2", "area", "bat"]
    p = old_pred.set_index(k).sort_index()
    c = check.set_index(k).sort_index()
    held_error = float(np.max(np.abs(p[["own_resource", "opposing_resource", "same_resource", "background_resource"]].to_numpy()
                                      - c[["own_resource", "opposing_resource", "same_resource", "background_resource"]].to_numpy())))
    require(held_error < 1e-12, "saved held food predictor replay")
    for r in old_pred.itertuples():
        require(abs(Y.loc[r.area, r.bat] - r.observed) < 1e-12, "saved response replay")
    receipt = {"status": "PASS", "new_models_scored": False, "protocol_commit": PROTOCOL_COMMIT,
               "input_sha256": INPUT_PINS, "independent_design_zip_sha256": DESIGN_ZIP_SHA,
               "independent_design_csv_sha256": DESIGN_CSV_SHA, "candidate_native_sha256": NATIVE_ADD_SHA,
               "design_rows": len(design), "train_rows": int(design.role.eq("train").sum()), "held_rows": int(design.role.eq("held").sum()),
               "full_design_max_abs_difference": error, "held_predictor_max_abs_difference": held_error,
               "cohort": GUILDS, "new_source_records_added": 0, "FG4_models_refitted": 0}
    (out / "input_replay.json").write_text(dump(receipt) + "\n")
    return design, Y, old_pred, old, support


def newton_fit(train_x, train_y, test_x):
    mu, sd = train_x.mean(0), train_x.std(0)
    keep = sd > 1e-12
    A = np.c_[np.ones(len(train_x)), (train_x[:, keep] - mu[keep]) / sd[keep]]
    B = np.c_[np.ones(len(test_x)), (test_x[:, keep] - mu[keep]) / sd[keep]]
    y = np.asarray(train_y, float)
    require(np.isfinite(A).all() and np.isfinite(B).all() and np.isfinite(y).all(), "finite fit inputs")
    require(y.min() >= 0 and y.max() <= 1 and 0 < y.mean() < 1, "finite unpenalized-intercept optimum")
    penalty = np.r_[0.0, np.full(A.shape[1] - 1, PENALTY)]
    beta = np.zeros(A.shape[1])
    beta[0] = np.log(y.mean()) - np.log1p(-y.mean())

    def objective(b):
        eta = A @ b
        return float(np.mean(np.logaddexp(0., eta) - y * eta) + .5 * np.dot(penalty * b, b))

    backtracks = 0
    roundoff_acceptances = 0
    for iteration in range(200):
        eta = A @ beta
        p = expit(eta)
        grad = A.T @ (p - y) / len(y) + penalty * beta
        gnorm = float(np.max(np.abs(grad)))
        if gnorm <= 1e-10:
            break
        hessian = A.T @ ((p * (1 - p))[:, None] * A) / len(y) + np.diag(penalty)
        step = np.linalg.solve(hessian, grad)
        decrease = float(grad @ step)
        require(decrease > 0, "positive Newton descent")
        previous = objective(beta)
        roundoff = 8 * np.finfo(float).eps * max(1., abs(previous))
        rate = 1.0
        for attempt in range(60):
            proposal = beta - rate * step
            proposed_objective = objective(proposal)
            if proposed_objective <= previous - 1e-4 * rate * decrease:
                break
            # Synthetic-only case 13 exposed cancellation at the objective's
            # rounding scale. Certify a tiny step by strict score reduction;
            # the final 1e-10 convergence criterion remains unchanged.
            if decrease <= roundoff and proposed_objective <= previous + roundoff:
                proposed_gradient = A.T @ (expit(A @ proposal) - y) / len(y) + penalty * proposal
                if np.max(np.abs(proposed_gradient)) < gnorm:
                    roundoff_acceptances += 1
                    break
            rate *= .5
        else:
            raise ValueError("Newton line search failed")
        backtracks += attempt
        beta = proposal
    else:
        raise ValueError("Newton convergence stop")
    eta = B @ beta
    pred = expit(eta)
    require(np.isfinite(eta).all() and np.isfinite(pred).all() and pred.min() >= 0 and pred.max() <= 1, "bounded finite prediction")
    return {"probability": pred, "eta": eta, "beta": beta, "keep": keep, "mu": mu, "sd": sd,
            "objective": objective(beta), "gradient_inf_norm": gnorm, "iterations": iteration,
            "backtracks": backtracks, "roundoff_acceptances": roundoff_acceptances}


def losses(predictions, metric="mse"):
    rows = []
    for key, q in predictions.groupby(["frame", "guild", "bat", "level2"], sort=True):
        row = dict(zip(["frame", "guild", "bat", "level2"], key))
        row["test_areas"] = len(q)
        for model in MODELS:
            if metric == "mse":
                v = (q.observed.to_numpy() - q[model].to_numpy()) ** 2
            else:
                eta = q["eta_" + model].to_numpy()
                v = np.logaddexp(0., eta) - q.observed.to_numpy() * eta
            require(np.isfinite(v).all() and v.min() >= -1e-12, "finite proper score")
            row[model] = float(np.mean(v))
        rows.append(row)
    result = pd.DataFrame(rows)
    require(len(result) == 66, "complete species-fold score rectangle")
    return result


def frames(loss_table, metric="mse"):
    output = {}
    for frame in ["core", "broad"]:
        item = summary(loss_table[loss_table.frame.eq(frame)])
        if metric != "mse":
            for g in GUILDS:
                item["guilds"][g]["mean_fractional_cross_entropy"] = item["guilds"][g].pop("mean_mse")
        output[frame] = item
    return output


def score(root, out, prepared):
    design, Y, old_pred, old, support = prepared
    require(sha((HERE / "fg5_independent_solver.py").read_bytes()) == REFERENCE_SOLVER_SHA, "independent reference solver pin")
    from fg5_independent_solver import fit_fractional_logit
    predicted, diagnostics, parameters = [], [], []
    for (frame, held, bat), q0 in design.groupby(["frame", "held_level2", "bat"], sort=True):
        q = q0.sort_values("area")
        train = q.role.eq("train").to_numpy()
        test = ~train
        require(train.sum() >= 15 and test.sum() >= 3 and q.loc[train, "area_level2"].nunique() >= 3, "unchanged fold eligibility")
        require(q.loc[test, "area_level2"].eq(held).all() and not q.loc[train, "area_level2"].eq(held).any(), "train-held disjointness")
        y = Y.loc[q.area, bat].to_numpy()
        env = q[BASE].to_numpy(float)
        bg, own, opp, same, half = [q[c].to_numpy(float) for c in ["background_resource", "own_resource", "opposing_resource", "same_resource", "rel_half"]]
        matrices = {"CF": env, "CF_BG": np.c_[env, bg], "CF_BG_OWN": np.c_[env, bg, own],
                    "CF_BG_OPP": np.c_[env, bg, opp], "CF_BG_SAME": np.c_[env, bg, same],
                    "CF_BG_OWN_OPP": np.c_[env, bg, own, opp], "CF_BG_OWN_HALF": np.c_[env, bg, own, half]}
        fitted = {}
        for model, X in matrices.items():
            a = newton_fit(X[train], y[train], X[test])
            b = fit_fractional_logit(X[train], y[train], X[test])
            objective_error = abs(a["objective"] - b["objective"])
            prediction_error = float(np.max(np.abs(a["probability"] - b["probability"])))
            beta_error = float(np.max(np.abs(a["beta"] - b["beta"])))
            require(np.array_equal(a["keep"], b["keep"]), "independent standardization selection")
            require(objective_error <= 1e-10 and prediction_error <= 1e-6 and beta_error <= 1e-6, "independent same-objective optimizer agreement")
            fitted[model] = a
            key = {"frame": frame, "guild": q.guild.iloc[0], "bat": bat, "level2": held, "model": model}
            diagnostics.append({**key, "train_n": int(train.sum()), "held_n": int(test.sum()),
                                "kept_predictors": int(a["keep"].sum()), "dropped_columns": np.flatnonzero(~a["keep"]).tolist(),
                                "newton_iterations": a["iterations"], "newton_backtracks": a["backtracks"],
                                "newton_roundoff_acceptances": a["roundoff_acceptances"],
                                "newton_gradient_inf": a["gradient_inf_norm"], "reference_gradient_inf": b["gradient_inf_norm"],
                                "reference_optimizer_success": b["optimizer_success"], "reference_optimizer_status": b["optimizer_status"],
                                "reference_optimizer_message": b["optimizer_message"], "objective_difference": objective_error,
                                "prediction_difference": prediction_error, "beta_difference": beta_error,
                                "objective": a["objective"], "held_min": float(a["probability"].min()), "held_max": float(a["probability"].max())})
            parameters.append({**key, "beta": a["beta"].tolist(), "mean": a["mu"].tolist(), "sd": a["sd"].tolist(), "keep": a["keep"].tolist()})
        for j, (_, r) in enumerate(q.loc[test].iterrows()):
            row = {"frame": frame, "guild": r.guild, "bat": bat, "level2": held, "area": r.area, "observed": float(Y.loc[r.area, bat])}
            for model, a in fitted.items():
                row[model] = float(a["probability"][j])
                row["eta_" + model] = float(a["eta"][j])
            predicted.append(row)
    fresh = pd.DataFrame(predicted)
    keys = ["frame", "guild", "bat", "level2", "area"]
    require(len(fresh) == 318 and len(diagnostics) == 462 and not fresh.duplicated(keys).any(), "complete bounded fit census")
    require(fresh.set_index(keys).sort_index().index.equals(old_pred.set_index(keys).sort_index().index), "identical old-new prediction keys")
    fresh.to_csv(out / "fractional_logit_predictions.csv", index=False)
    pd.DataFrame(diagnostics).to_csv(out / "fit_diagnostics.csv", index=False)
    (out / "fitted_parameters.json").write_text(dump(parameters) + "\n")
    # Read the just-written deliverable to produce the reported scores.
    fresh = pd.read_csv(out / "fractional_logit_predictions.csv", dtype={"level2": str})
    clipped = old_pred.copy(deep=True)
    clipped[MODELS] = np.clip(clipped[MODELS].to_numpy(), 0., 1.)
    raw_se = (old_pred[MODELS].to_numpy() - old_pred.observed.to_numpy()[:, None]) ** 2
    clip_se = (clipped[MODELS].to_numpy() - clipped.observed.to_numpy()[:, None]) ** 2
    require((clip_se <= raw_se + 1e-12).all(), "projection cannot increase any squared error")
    clipped.to_csv(out / "clipped_ridge_predictions.csv", index=False)
    arms = {}
    loss_tables = {}
    for tag, pred in [("raw_ridge", old_pred), ("clipped_ridge", clipped), ("fractional_logit", fresh)]:
        l = losses(pred)
        l.to_csv(out / (tag + "_species_fold_mse.csv"), index=False)
        loss_tables[tag] = l
        arms[tag] = frames(l)
    replay = max(abs(arms["raw_ridge"][f]["guilds"][g]["mean_mse"][m] - old["frames"][f]["guilds"][g]["mean_mse"][m])
                 for f in ["core", "broad"] for g in GUILDS for m in MODELS)
    require(replay < 1e-12, "unchanged saved FG4 baseline replay")
    ce = losses(fresh, metric="fractional_cross_entropy")
    ce.to_csv(out / "fractional_logit_species_fold_cross_entropy.csv", index=False)
    removal_rows = []
    for f in ["core", "broad"]:
        for g in GUILDS:
            r = arms["raw_ridge"][f]["guilds"][g]
            c = arms["clipped_ridge"][f]["guilds"][g]
            ro = r["mean_mse"]["CF_BG_OPP"] - c["mean_mse"]["CF_BG_OPP"]
            rw = r["mean_mse"]["CF_BG_OWN"] - c["mean_mse"]["CF_BG_OWN"]
            dr = r["contrasts"]["own_vs_opposing_primary"]["mean_gain"]
            dc = c["contrasts"]["own_vs_opposing_primary"]["mean_gain"]
            err = abs(dc - (dr - (ro - rw)))
            require(err < 1e-12, "projection gain-removal identity")
            removal_rows.append({"frame": f, "guild": g, "raw_gain": dr, "clipped_gain": dc,
                                 "opposing_mse_removed": ro, "own_mse_removed": rw, "relative_outside_error_advantage": ro - rw,
                                 "fraction_of_raw_gain_removed": (dr - dc) / dr if dr > 0 else None, "identity_error": err})
    pd.DataFrame(removal_rows).to_csv(out / "projection_gain_decomposition.csv", index=False)
    consistency = {}
    between = {}
    for tag, fs in arms.items():
        consistency[tag] = {}
        for g in GUILDS:
            components = {}
            for f in ["core", "broad"]:
                q = fs[f]["guilds"][g]
                d = q["contrasts"]["own_vs_opposing_primary"]
                components[f] = {"mean_positive": d["mean_gain"] > 0, "at_least_two_thirds_positive": d["positive_folds"] * 3 >= q["folds"] * 2,
                                 "every_leave_one_fold_positive": d["leave_one_fold_min"] > 0}
            consistency[tag][g] = {"passes_both_geographies": all(all(v.values()) for v in components.values()), "components": components}
        flags = {}
        for f in ["core", "broad"]:
            d = fs[f]["between_guild_gain_differences"]["own_vs_opposing_primary"]
            v = list(d["fold_differences"].values())
            flags[f] = {"mean_favors_understory": d["canopy_minus_understory_gain"] < 0,
                        "at_least_two_thirds_favor_understory": sum(x < 0 for x in v) * 3 >= len(v) * 2,
                        "every_leave_one_fold_favors_understory": d["leave_one_fold_max"] < 0}
        between[tag] = {"passes_both_geographies": all(all(x.values()) for x in flags.values()), "components": flags}
    d = pd.DataFrame(diagnostics)
    result = {"stage": "FG5", "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
              "arms_mse": arms, "fractional_logit_cross_entropy_secondary": frames(ce, metric="fractional_cross_entropy"),
              "within_guild_consistency": consistency, "between_guild_direction_consistency": between,
              "understory_robust_to_both_bounded_treatments": all(consistency[t]["understory"]["passes_both_geographies"] for t in ["clipped_ridge", "fractional_logit"]),
              "projection_gain_decomposition": removal_rows,
              "verification": {"prediction_rows_per_model": len(fresh), "species_fold_pairs": len(ce), "new_fits": len(d), "FG4_models_refitted": 0,
                               "old_baseline_max_abs_difference": replay, "newton_max_gradient_inf": float(d.newton_gradient_inf.max()),
                               "newton_total_roundoff_acceptances": int(d.newton_roundoff_acceptances.sum()),
                               "reference_max_gradient_inf": float(d.reference_gradient_inf.max()), "solver_max_objective_difference": float(d.objective_difference.max()),
                               "solver_max_prediction_difference": float(d.prediction_difference.max()), "solver_max_beta_difference": float(d.beta_difference.max()),
                               "reference_false_success_flags_but_certified": int((~d.reference_optimizer_success).sum()),
                               "bounded_probability_min": float(fresh[MODELS].min().min()), "bounded_probability_max": float(fresh[MODELS].max().max()),
                               "bounded_out_of_range_predictions": int(((fresh[MODELS] < 0) | (fresh[MODELS] > 1)).to_numpy().sum()),
                               "projection_rowwise_inequality_pass": True},
              "limitations": ["Post hoc sensitivity on known FG4 outcomes; not new independent data",
                              "Same numerical penalty has different effective shrinkage under different losses",
                              "Clipping cannot worsen individual MSE, so only relative model contrasts are informative",
                              "Six species/four genera; guild and genus confounded; no naive p-values or causal guild inference",
                              "Native plant checklists and mapped-range fractions, not fruit supply, abundance or foraging heights"]}
    (out / "result.json").write_text(dump(result) + "\n")
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--audit-only", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    prepared = prepare(args.root, args.out)
    if not args.audit_only:
        result = score(args.root, args.out, prepared)
        print("FG5_RESULT", dump({"understory_robust_to_both_bounded_treatments": result["understory_robust_to_both_bounded_treatments"],
                                  "within_guild_consistency": result["within_guild_consistency"], "verification": result["verification"]}), flush=True)
    manifest = {"protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA, "audit_only": args.audit_only,
                "code_sha256": sha(Path(__file__).read_bytes()), "reference_solver_sha256": REFERENCE_SOLVER_SHA,
                "input_sha256": INPUT_PINS, "independent_design_zip_sha256": DESIGN_ZIP_SHA, "candidate_native_sha256": NATIVE_ADD_SHA,
                "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
                "files": {p.name: {"bytes": p.stat().st_size, "sha256": sha(p.read_bytes())} for p in sorted(args.out.iterdir())
                          if p.is_file() and p.name != "manifest.json"}}
    (args.out / "manifest.json").write_text(dump(manifest) + "\n")


if __name__ == "__main__":
    main()
