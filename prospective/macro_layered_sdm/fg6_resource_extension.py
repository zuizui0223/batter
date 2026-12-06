"""FG6 fixed food-source/roster extension. No FG4 or FG5 model is refitted.

Execution is blocked until the parent fills the committed protocol and frozen
input archive pins. --audit-only never decodes the new species' response.
"""
import argparse
import hashlib
import io
import json
import platform
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.special import expit

HERE = Path(__file__).resolve().parent
PROTOCOL_FILE = "FG6_RESOURCE_EXTENSION_PROTOCOL.md"
PROTOCOL_COMMIT = "e1ffed29c0fbe21ce1c5d96bb1d7e156a9894dd9"
PROTOCOL_SHA = "c43686a7d866943b585faac758b323df6a29b476480de3e25db24025e95c33c8"
FROZEN_INPUT_SHA = "f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e"
INPUT_PINS = {
    "fg4.zip": "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a",
    "fg5.zip": "8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739",
    "b54.zip": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
}
RANGE_MEMBER_SHA = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
FG5_CODE_SHA = "22c3e3ea42838340969c3b140eb98f85b5ffb57f4b948088d5bab22f459d5faf"
FG4_CODE_SHA = "0cee121e5fe2a531452ccc96f379178ab508625540bc084aa0c858f60164920d"
REFERENCE_CODE_SHA = "02db0819bd0a3b948bef772e90b6366a38a8b5cf8ce1d56afe5243e1f50c0dc7"
PENALTY = .05
BASE = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy",
        "between_js", "horizontal_entropy", "RH98", "npp", "x", "y"]
RESOURCES = ["own_resource", "opposing_resource", "same_resource", "background_resource"]
FEATURES = {
    "CF": BASE,
    "CF_BG": BASE + ["background_resource"],
    "CF_BG_OWN": BASE + ["background_resource", "own_resource"],
    "CF_BG_OPP": BASE + ["background_resource", "opposing_resource"],
    "CF_BG_SAME": BASE + ["background_resource", "same_resource"],
    "CF_BG_OWN_OPP": BASE + ["background_resource", "own_resource", "opposing_resource"],
    "CF_BG_OWN_HALF": BASE + ["background_resource", "own_resource", "rel_half"],
}
MODELS = list(FEATURES)
CONTRASTS = {
    "own_vs_opposing_primary": ("CF_BG_OPP", "CF_BG_OWN"),
    "own_vs_background": ("CF_BG", "CF_BG_OWN"),
    "own_vs_same_guild": ("CF_BG_SAME", "CF_BG_OWN"),
    "own_conditional_on_opposing": ("CF_BG_OPP", "CF_BG_OWN_OPP"),
    "upper_half_given_own_secondary": ("CF_BG_OWN", "CF_BG_OWN_HALF"),
    "total_resource_context_only": ("CF", "CF_BG_OWN"),
}
GUILDS6 = {
    "canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
    "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"],
}
NEW_SPECIES = "sturnira tildae"
GUILDS7 = {g: ss + ([NEW_SPECIES] if g == "understory" else []) for g, ss in GUILDS6.items()}
SPECIES6 = sum(GUILDS6.values(), [])
SPECIES7 = sum(GUILDS7.values(), [])
FITTED_ARMS = ["munster6", "updated6", "expanded7"]
ARMS = ["baseline6", "munster6", "updated6", "expanded7_common6", "expanded7"]
COHORTS = {arm: GUILDS7 if arm == "expanded7" else GUILDS6 for arm in ARMS}
FOLDS = {"core": ["79", "80", "82", "83", "84"], "broad": ["79", "80", "82", "83", "84", "85"]}
FRAME_SUPPORT = {"core": (25, 1094, 24), "broad": (30, 1153, 29)}
DESIGN_KEYS = ["frame", "held_level2", "area", "bat"]
PRED_KEYS = ["frame", "guild", "bat", "level2", "area"]


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def dump(value):
    return json.dumps(value, indent=2, allow_nan=False,
                      default=lambda x: x.item() if isinstance(x, np.generic) else str(x))


def read_csv(raw, round_trip=True, **kwargs):
    if round_trip:
        kwargs.setdefault("float_precision", "round_trip")
    return pd.read_csv(io.BytesIO(raw), **kwargs)


def archive(path, expected):
    raw = path.read_bytes()
    require(sha(raw) == expected, path.name + " SHA256")
    z = zipfile.ZipFile(io.BytesIO(raw))
    require(z.testzip() is None, path.name + " CRC")
    return z


def member(z, suffix):
    names = [n for n in z.namelist() if n == suffix or n.endswith("/" + suffix)]
    require(len(names) == 1, "unique member " + suffix)
    return z.read(names[0])


def verify_manifest(z):
    m = json.loads(member(z, "manifest.json"))
    for name, item in m["files"].items():
        require(sha(member(z, name)) == item["sha256"], "archive member " + name)
    return m


def protocol_gate():
    require(re.fullmatch(r"[0-9a-f]{40}", PROTOCOL_COMMIT) is not None, "committed FG6 protocol placeholder not filled")
    require(re.fullmatch(r"[0-9a-f]{64}", PROTOCOL_SHA) is not None, "FG6 protocol hash placeholder not filled")
    require(re.fullmatch(r"[0-9a-f]{64}", FROZEN_INPUT_SHA) is not None, "frozen FG6 input hash placeholder not filled")
    require(sha((HERE / PROTOCOL_FILE).read_bytes()) == PROTOCOL_SHA, "frozen FG6 protocol")
    for name, pin in [("fg5_bounded_response.py", FG5_CODE_SHA), ("fg4_expanded_guild_macro.py", FG4_CODE_SHA),
                      ("fg5_independent_solver.py", REFERENCE_CODE_SHA)]:
        require(sha((HERE / name).read_bytes()) == pin, "unchanged helper " + name)


def validate_design(q, arm):
    species = sum(COHORTS[arm].values(), [])
    expected = 305 * len(species)
    count_columns = ["own_native_taxa"]
    if "background_native_taxa" in q.columns:
        count_columns.append("background_native_taxa")
    else:
        require(arm == "baseline6", "only legacy FG5 design may omit background count")
    require(len(q) == expected and not q.duplicated(DESIGN_KEYS).any(), arm + " unique complete design")
    require(set(q.bat) == set(species), arm + " fixed species")
    require(set(q.role) == {"train", "held"}, arm + " role labels")
    require(np.isfinite(q[BASE + ["rel_half"] + RESOURCES + ["parent_n"] + count_columns].to_numpy(float)).all(), arm + " finite design")
    require(((q[RESOURCES] >= 0) & (q[RESOURCES] <= 1)).to_numpy().all(), arm + " native fractions bounded")
    require((q.own_native_taxa >= 3).all(), arm + " minimum admitted food taxa")
    require((q[count_columns] % 1 == 0).to_numpy().all(), arm + " integer food-set sizes")
    if "background_native_taxa" in q.columns:
        require((q.background_native_taxa >= q.own_native_taxa).all(), arm + " background union contains each own-food set")
        require(q.groupby(["frame", "held_level2"]).background_native_taxa.nunique().eq(1).all(), arm + " one background union per fold")
    for frame, (narea, nparent, nheldarea) in FRAME_SUPPORT.items():
        f = q[q.frame.eq(frame)]
        require(set(f.held_level2) == set(FOLDS[frame]), arm + " fixed held folds")
        for held in FOLDS[frame]:
            for bat in species:
                v = f[f.held_level2.eq(held) & f.bat.eq(bat)].sort_values("area")
                require(len(v) == narea and v.area.is_unique and int(v.parent_n.sum()) == nparent, arm + " exact frame support")
                require((v.parent_n >= 5).all() and v.own_native_taxa.nunique() == 1, arm + " parent/taxon support")
                require((v.role.eq("held") == v.area_level2.eq(held)).all(), arm + " train/held disjointness")
                require(v.role.eq("held").sum() >= 3 and v.role.eq("train").sum() >= 15, arm + " fold sizes")
                require(v.loc[v.role.eq("train"), "area_level2"].nunique() >= 3, arm + " training groups")
                expected_guild = next(g for g, ss in COHORTS[arm].items() if bat in ss)
                require(v.guild.eq(expected_guild).all(), arm + " fixed guild label")
        require(len(f[f.role.eq("held")]) == len(species) * nheldarea, arm + " exact held area coverage")


def prepare(root, out):
    protocol_gate()
    zs = {name: archive(root / name, pin) for name, pin in INPUT_PINS.items()}
    m4, m5 = verify_manifest(zs["fg4.zip"]), verify_manifest(zs["fg5.zip"])
    require(m5["code_sha256"] == FG5_CODE_SHA and m5["reference_solver_sha256"] == REFERENCE_CODE_SHA, "FG5 executed helper identities")
    require(m5["audit_only"] is False, "completed FG5 baseline")
    frozen = archive(HERE / "fg6_frozen_inputs.zip", FROZEN_INPUT_SHA)
    raw = member(frozen, "design.csv")
    dtypes = {"held_level2": str, "area_level2": str, "area": str}
    design = read_csv(raw, dtype=dtypes)
    required = ["arm", "frame", "held_level2", "role", "area", "area_level2", "bat", "guild", "parent_n"] + BASE + ["rel_half"] + RESOURCES + ["own_native_taxa", "background_native_taxa"]
    require(set(design.columns) == set(required), "frozen design column schema")
    require(set(design.arm) == set(FITTED_ARMS) and len(design) == 5795, "three frozen design arms")
    require(not design.duplicated(["arm"] + DESIGN_KEYS).any(), "globally unique design keys")
    for arm in FITTED_ARMS:
        validate_design(design[design.arm.eq(arm)], arm)
    old_design = read_csv(member(zs["fg5.zip"], "frozen_design_replay.csv"), dtype=dtypes)
    validate_design(old_design, "baseline6")
    # CF13 and the secondary foliage axis must be exactly the saved FG5 inputs.
    k = ["frame", "held_level2", "area"]
    envcols = ["area_level2", "role", "parent_n"] + BASE + ["rel_half"]
    env = old_design[k + envcols].drop_duplicates().set_index(k).sort_index()
    require(env.index.is_unique, "one frozen environmental design per area/fold")
    for arm in FITTED_ARMS:
        for bat, q in design[design.arm.eq(arm)].groupby("bat"):
            a = q.set_index(k).sort_index()
            require(a.index.equals(env.index), "same environmental area/fold keys")
            for col in envcols:
                require(np.array_equal(a[col].to_numpy(), env[col].to_numpy()), "unchanged exact environment " + col)
    E = read_csv(member(zs["fg4.zip"], "area_predictors.csv"), dtype={"area": str, "level2": str})
    require(len(E) == 63 and E.area.is_unique, "fixed 63 environmental areas")
    (out / "area_predictors.csv").write_bytes(member(zs["fg4.zip"], "area_predictors.csv"))
    (out / "frozen_design.csv").write_bytes(raw)
    receipt = {"status": "PASS", "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
               "input_sha256": INPUT_PINS, "frozen_input_zip_sha256": FROZEN_INPUT_SHA, "design_csv_sha256": sha(raw),
               "design_rows": len(design), "held_rows": int(design.role.eq("held").sum()),
               "arm_design_rows": design.groupby("arm").size().to_dict(),
               "arm_held_rows": design[design.role.eq("held")].groupby("arm").size().to_dict(),
               "new_species_response_read": False, "new_models_fitted": False,
               "source_gate_responsibility": "Parent-frozen source audit; runner validates exact complete predictor rectangle"}
    (out / "input_audit.json").write_text(dump(receipt) + "\n")
    return design, old_design, E, zs


def responses(E, zs, out):
    # Preserve the actual FG5 old-response CSV parser, rather than silently
    # changing already fitted responses at a last binary digit.
    Y = read_csv(member(zs["fg4.zip"], "species_area_mapped_fraction.csv"), round_trip=False, index_col=0)
    require(Y.shape == (63, 6) and set(Y.columns) == set(SPECIES6) and set(Y.index) == set(E.area), "saved old response rectangle")
    parent = read_csv(member(zs["b58f.zip"], "parent_botanical_area.csv"), dtype=str, keep_default_na=False)
    require(parent.parent_id.is_unique and int(parent.area_status.eq("UNIQUE").sum()) == 1645, "parent source census")
    parent = parent[parent.area_status.eq("UNIQUE") & parent.area.isin(E.area)].copy()
    require(len(parent) == 1602, "63-area parent census")
    counts = parent.groupby("area").size()
    require(np.array_equal(counts.loc[E.area].to_numpy(), E.parent_n.to_numpy()), "exact area-parent counts")
    parent["parent_id"] = parent.parent_id.astype(int)
    require(parent.parent_id.between(0, 51119).all(), "parent index range")
    raw = member(zs["b54.zip"], "all_bat_range_cache.npz")
    require(sha(raw) == RANGE_MEMBER_SHA, "pinned B54 response member")
    # FIRST NEW-SPECIES RESPONSE DECODE: prepare() already checked the committed
    # protocol and immutable full design. Only S. tildae is unpacked.
    with np.load(io.BytesIO(raw), allow_pickle=False) as z:
        names = [" ".join(str(x).strip().casefold().replace("_", " ").split()) for x in z["names"]]
        require(len(names) == 1141 and len(set(names)) == 1141 and names.count(NEW_SPECIES) == 1, "unique new range taxon")
        packed = z["packed"]
        require(packed.shape == (1141, 6390), "B54 packed dimensions")
        bits = np.unpackbits(packed[names.index(NEW_SPECIES)], count=51120)
    Y[NEW_SPECIES] = pd.Series({a: float(bits[parent.loc[parent.area.eq(a), "parent_id"].to_numpy()].mean()) for a in E.area})
    Y = Y.loc[E.area, SPECIES7]
    require(Y.shape == (63, 7) and np.isfinite(Y.to_numpy()).all() and Y.min().min() >= 0 and Y.max().max() <= 1, "full bounded response rectangle")
    Y.to_csv(out / "species_area_mapped_fraction.csv")
    return Y


def fit_key(frame, held, bat, model):
    return (str(frame), str(held), str(bat), str(model))


def signature(q, y, model):
    X = q[FEATURES[model]].to_numpy(float)
    roles = q.role.to_numpy(str)
    meta = {"frame": q.frame.iloc[0], "held": q.held_level2.iloc[0], "bat": q.bat.iloc[0], "model": model,
            "features": FEATURES[model], "areas": q.area.tolist(), "roles": roles.tolist(),
            "penalty": PENALTY, "intercept_penalized": False, "train_sd_ddof": 0, "train_sd_min": 1e-12,
            "newton_code_sha256": FG5_CODE_SHA, "reference_code_sha256": REFERENCE_CODE_SHA}
    # Canonical zero signs make the fingerprint agree with exact numeric array
    # equality; no rounding or tolerance is used for cache admission.
    xb = np.ascontiguousarray(np.where(X == 0, 0., X), dtype="<f8").tobytes()
    yb = np.ascontiguousarray(np.where(y == 0, 0., y), dtype="<f8").tobytes()
    fingerprint = sha(json.dumps(meta, sort_keys=True, separators=(",", ":")).encode() + xb + yb)
    return fingerprint, {"meta": meta, "X": X, "y": y.copy(), "train": roles == "train"}


def replay_parameters(record, X, y, train):
    p = record["parameters"]
    context = record["source_arm"] + "/" + record["source_fit_id"] + ": "
    mu, sd = X[train].mean(0), X[train].std(0)
    keep = sd > 1e-12
    require(np.array_equal(keep, p["keep"]), context + "cached training constant-column rule")
    require(np.array_equal(mu, p["mean"]) and np.array_equal(sd, p["sd"]), context + "cached exact train-only scaling")
    A = np.c_[np.ones(int(train.sum())), (X[train][:, keep] - mu[keep]) / sd[keep]]
    B = np.c_[np.ones(int((~train).sum())), (X[~train][:, keep] - mu[keep]) / sd[keep]]
    beta = np.asarray(p["beta"], float)
    eta = A @ beta
    penalty = np.r_[0., np.full(len(beta) - 1, PENALTY)]
    objective = float(np.mean(np.logaddexp(0., eta) - y[train] * eta) + .5 * np.dot(penalty * beta, beta))
    gradient = A.T @ (expit(eta) - y[train]) / len(A) + penalty * beta
    gnorm = float(np.max(np.abs(gradient)))
    held_eta, held_p = B @ beta, expit(B @ beta)
    eta_error = float(np.max(np.abs(held_eta - record["eta"])))
    prediction_error = float(np.max(np.abs(held_p - record["probability"])))
    objective_error = abs(objective - record["diagnostics"]["objective"])
    require(gnorm <= 1e-10, context + "cached primary gradient certificate")
    require(eta_error < 1e-12 and prediction_error < 1e-12 and objective_error < 1e-12, context + "cached coefficient/score/held prediction replay")
    return {"cache_replay_gradient_inf": gnorm, "cache_replay_objective_error": objective_error,
            "cache_replay_eta_error": eta_error, "cache_replay_prediction_error": prediction_error}


def build_old_cache(old_design, Y, z5):
    pred = read_csv(member(z5, "fractional_logit_predictions.csv"), dtype={"level2": str})
    diag = read_csv(member(z5, "fit_diagnostics.csv"), dtype={"level2": str})
    params = json.loads(member(z5, "fitted_parameters.json"))
    require(len(pred) == 318 and len(diag) == 462 and len(params) == 462, "complete saved FG5 fit cache")
    require(not pred.duplicated(PRED_KEYS).any(), "unique saved FG5 predictions")
    dmap = {fit_key(r["frame"], r["level2"], r["bat"], r["model"]): r for r in diag.to_dict("records")}
    pmap = {fit_key(r["frame"], r["level2"], r["bat"], r["model"]): r for r in params}
    require(len(dmap) == len(pmap) == 462, "unique saved FG5 parameter keys")
    cache = {}
    for (frame, held, bat), q in old_design.groupby(["frame", "held_level2", "bat"], sort=True):
        q = q.sort_values("area")
        y = Y.loc[q.area, bat].to_numpy(float)
        test = q.role.eq("held").to_numpy()
        a = pred[pred.frame.eq(frame) & pred.level2.eq(held) & pred.bat.eq(bat)].set_index("area").loc[q.loc[test, "area"]]
        require(np.array_equal(a.observed.to_numpy(), y[test]), "saved FG5 exact held responses")
        for model in MODELS:
            key = fit_key(frame, held, bat, model)
            fingerprint, inputs = signature(q, y, model)
            require(fingerprint not in cache, "unique saved fit fingerprint")
            record = {**inputs, "source_arm": "baseline6", "source_fit_id": "|".join(key),
                      "probability": a[model].to_numpy(float), "eta": a["eta_" + model].to_numpy(float),
                      "parameters": {"beta": np.asarray(pmap[key]["beta"], float), "mean": np.asarray(pmap[key]["mean"], float),
                                     "sd": np.asarray(pmap[key]["sd"], float), "keep": np.asarray(pmap[key]["keep"], bool),
                                     "reference_beta": None, "reference_mean": None, "reference_sd": None, "reference_keep": None},
                      "diagnostics": dmap[key]}
            replay_parameters(record, inputs["X"], y, inputs["train"])
            cache[fingerprint] = record
    require(len(cache) == 462, "complete old-model cache without refits")
    return cache, pred


def evaluate_new(q, y, model, newton_fit, reference_fit):
    fingerprint, inputs = signature(q, y, model)
    X, train = inputs["X"], inputs["train"]
    a = newton_fit(X[train], y[train], X[~train])
    b = reference_fit(X[train], y[train], X[~train])
    require(np.array_equal(a["keep"], b["keep"]) and np.array_equal(a["mu"], b["mu"]) and np.array_equal(a["sd"], b["sd"]), "independent identical preprocessing")
    objective_error = abs(a["objective"] - b["objective"])
    prediction_error = float(np.max(np.abs(a["probability"] - b["probability"])))
    beta_error = float(np.max(np.abs(a["beta"] - b["beta"])))
    require(a["gradient_inf_norm"] <= 1e-10 and b["gradient_inf_norm"] <= 1e-8, "fixed actual-gradient certificates")
    require(objective_error <= 1e-10 and prediction_error <= 1e-6 and beta_error <= 1e-6, "independent same-objective agreement")
    diagnostics = {"train_n": int(train.sum()), "held_n": int((~train).sum()), "kept_predictors": int(a["keep"].sum()),
                   "dropped_columns": json.dumps(np.flatnonzero(~a["keep"]).tolist()), "newton_iterations": a["iterations"],
                   "newton_backtracks": a["backtracks"], "newton_roundoff_acceptances": a["roundoff_acceptances"],
                   "newton_gradient_inf": a["gradient_inf_norm"], "reference_gradient_inf": b["gradient_inf_norm"],
                   "reference_optimizer_success": b["optimizer_success"], "reference_optimizer_status": b["optimizer_status"],
                   "reference_optimizer_message": b["optimizer_message"], "reference_iterations": b["iterations"],
                   "objective_difference": objective_error, "prediction_difference": prediction_error, "beta_difference": beta_error,
                   "objective": a["objective"], "held_min": float(a["probability"].min()), "held_max": float(a["probability"].max())}
    parameters = {"beta": a["beta"], "mean": a["mu"], "sd": a["sd"], "keep": a["keep"],
                  "reference_beta": b["beta"], "reference_mean": b["mu"], "reference_sd": b["sd"], "reference_keep": b["keep"]}
    return fingerprint, {**inputs, "probability": a["probability"], "eta": a["eta"], "parameters": parameters, "diagnostics": diagnostics}


def loss_table(pred, cohort, metric):
    rows = []
    for key, q in pred.groupby(["frame", "guild", "bat", "level2"], sort=True):
        row = dict(zip(["frame", "guild", "bat", "level2"], key))
        row["test_areas"] = len(q)
        y = q.observed.to_numpy(float)
        for model in MODELS:
            if metric == "mse":
                value = (y - q[model].to_numpy(float)) ** 2
            else:
                eta = q["eta_" + model].to_numpy(float)
                value = np.logaddexp(0., eta) - y * eta
            require(np.isfinite(value).all() and value.min() >= -1e-12, "finite nonnegative held loss")
            row[model] = float(value.mean())
        rows.append(row)
    result = pd.DataFrame(rows)
    require(len(result) == 11 * sum(map(len, cohort.values())), "complete species-fold loss rectangle")
    return result


def summarize(losses, cohort, metric):
    frames = {}
    metric_key = "mean_mse" if metric == "mse" else "mean_fractional_cross_entropy"
    for frame in FOLDS:
        guilds, fold_tables = {}, {}
        for guild, species in cohort.items():
            q = losses[losses.frame.eq(frame) & losses.guild.eq(guild)]
            require(set(q.bat) == set(species) and set(q.level2) == set(FOLDS[frame]), "fixed summary species/folds")
            require(q.groupby("level2").size().eq(len(species)).all(), "species-equal complete guild folds")
            fold = q.groupby("level2", sort=True)[MODELS].mean()
            fold_tables[guild] = fold
            mean = fold.mean()
            contrasts = {}
            for name, (base, model) in CONTRASTS.items():
                delta = fold[base] - fold[model]
                leave = (delta.sum() - delta) / (len(delta) - 1)
                contrasts[name] = {"mean_gain": float(delta.mean()), "relative_gain": float(delta.mean() / mean[base]) if mean[base] > 0 else None,
                                   "positive_folds": int((delta > 0).sum()), "fold_gains": delta.to_dict(),
                                   "leave_one_fold_min": float(leave.min()), "leave_one_fold_max": float(leave.max())}
            guilds[guild] = {"species": species, "genera": len({s.split()[0] for s in species}), "folds": len(fold),
                             metric_key: mean.to_dict(), "contrasts": contrasts}
        differences = {}
        for name, (base, model) in CONTRASTS.items():
            c, u = fold_tables["canopy"], fold_tables["understory"]
            delta = (c[base] - c[model]) - (u[base] - u[model])
            leave = (delta.sum() - delta) / (len(delta) - 1)
            differences[name] = {"canopy_minus_understory_gain": float(delta.mean()), "fold_differences": delta.to_dict(),
                                 "positive_folds": int((delta > 0).sum()), "leave_one_fold_min": float(leave.min()), "leave_one_fold_max": float(leave.max())}
        frames[frame] = {"guilds": guilds, "between_guild_gain_differences": differences}
    return frames


def consistency(arms):
    within, between = {}, {}
    for arm, frames in arms.items():
        within[arm] = {}
        for guild in GUILDS6:
            components = {}
            for frame, data in frames.items():
                g = data["guilds"][guild]
                d = g["contrasts"]["own_vs_opposing_primary"]
                components[frame] = {"mean_positive": d["mean_gain"] > 0,
                                     "at_least_two_thirds_positive": d["positive_folds"] * 3 >= g["folds"] * 2,
                                     "every_leave_one_fold_positive": d["leave_one_fold_min"] > 0}
            within[arm][guild] = {"passes_both_geographies": all(all(v.values()) for v in components.values()), "components": components}
        components = {}
        for frame, data in frames.items():
            d = data["between_guild_gain_differences"]["own_vs_opposing_primary"]
            values = list(d["fold_differences"].values())
            components[frame] = {"mean_favors_understory": d["canopy_minus_understory_gain"] < 0,
                                 "at_least_two_thirds_favor_understory": sum(v < 0 for v in values) * 3 >= len(values) * 2,
                                 "every_leave_one_fold_favors_understory": d["leave_one_fold_max"] < 0}
        between[arm] = {"passes_both_geographies": all(all(v.values()) for v in components.values()), "components": components}
    return within, between


def recursive_difference(a, b, path=""):
    if isinstance(a, dict):
        require(isinstance(b, dict) and a.keys() == b.keys(), "baseline replay keys " + path)
        return max((recursive_difference(a[k], b[k], path + "/" + k) for k in a), default=0.)
    if isinstance(a, list):
        require(isinstance(b, list) and len(a) == len(b), "baseline list " + path)
        return max((recursive_difference(x, y, path) for x, y in zip(a, b)), default=0.)
    if isinstance(a, (float, int)) and not isinstance(a, bool):
        require(isinstance(b, (float, int)), "baseline numeric type " + path)
        return float(abs(a - b))
    require(a == b, "baseline exact value " + path)
    return 0.


def score(prepared, out):
    design, old_design, E, zs = prepared
    Y = responses(E, zs, out)
    # These imports call neither previous prepare() nor previous score().
    from fg5_bounded_response import newton_fit
    from fg5_independent_solver import fit_fractional_logit
    cache, old_pred = build_old_cache(old_design, Y, zs["fg5.zip"])
    (out / "baseline_fg5_predictions.csv").write_bytes(member(zs["fg5.zip"], "fractional_logit_predictions.csv"))
    predicted, diagnostics, parameters = [], [], []
    for arm in FITTED_ARMS:
        rows = design[design.arm.eq(arm)]
        for (frame, held, bat), q in rows.groupby(["frame", "held_level2", "bat"], sort=True):
            q = q.sort_values("area")
            y = Y.loc[q.area, bat].to_numpy(float)
            test = q.role.eq("held").to_numpy()
            fitted = {}
            for model in MODELS:
                fingerprint, inputs = signature(q, y, model)
                key = {"arm": arm, "frame": frame, "guild": q.guild.iloc[0], "bat": bat, "level2": held, "model": model}
                try:
                    if fingerprint in cache:
                        record = cache[fingerprint]
                        require(inputs["meta"] == record["meta"] and np.array_equal(inputs["X"], record["X"]) and np.array_equal(y, record["y"]), "exact cache admission")
                        origin = "reused_fg5" if record["source_arm"] == "baseline6" else "reused_fg6"
                    else:
                        fp, record = evaluate_new(q, y, model, newton_fit, fit_fractional_logit)
                        require(fp == fingerprint, "new-fit fingerprint")
                        record["source_arm"] = arm
                        record["source_fit_id"] = "|".join(fit_key(frame, held, bat, model))
                        cache[fingerprint] = record
                        origin = "new_fit"
                    replay = replay_parameters(record, inputs["X"], y, inputs["train"])
                except Exception as exc:
                    (out / "fit_failure.json").write_text(dump({**key, "status": "STOP", "full_input_sha256": fingerprint,
                                                               "completed_logical_evaluations": len(diagnostics), "error": str(exc),
                                                               "fallback_or_selective_drop": False}) + "\n")
                    raise RuntimeError("FG6 fit gate failed for " + "/".join([arm, frame, held, bat, model]) + ": " + str(exc)) from exc
                # Saved reference statuses, including precision-loss flags,
                # are retained unchanged for every cache reuse.
                d = {k: v for k, v in record["diagnostics"].items() if k not in ["frame", "guild", "bat", "level2", "model"]}
                diagnostics.append({**key, "evaluation_origin": origin, "cache_source_arm": record["source_arm"],
                                    "cache_source_fit_id": record["source_fit_id"], "full_input_sha256": fingerprint,
                                    "reference_coefficients_available": record["parameters"]["reference_beta"] is not None,
                                    **d, **replay})
                pp = {k: None if v is None else np.asarray(v).tolist() for k, v in record["parameters"].items()}
                parameters.append({**key, "evaluation_origin": origin, "cache_source_arm": record["source_arm"],
                                   "cache_source_fit_id": record["source_fit_id"], "full_input_sha256": fingerprint,
                                   "feature_columns": FEATURES[model], **pp})
                fitted[model] = record
            for j, (_, r) in enumerate(q.loc[test].iterrows()):
                row = {"arm": arm, "frame": frame, "guild": r.guild, "bat": bat, "level2": held, "area": r.area,
                       "observed": float(Y.loc[r.area, bat])}
                for model, fit in fitted.items():
                    row[model] = float(fit["probability"][j])
                    row["eta_" + model] = float(fit["eta"][j])
                predicted.append(row)
    pred = pd.DataFrame(predicted)
    diag = pd.DataFrame(diagnostics)
    require(len(pred) == 1007 and len(diag) == 1463 and len(parameters) == 1463, "complete logical fit and prediction census")
    require(not pred.duplicated(["arm"] + PRED_KEYS).any(), "unique predictions")
    require(not diag.duplicated(["arm", "frame", "bat", "level2", "model"]).any(), "unique logical fits")
    require(np.isfinite(pred[MODELS + ["eta_" + m for m in MODELS]].to_numpy()).all(), "all held estimates finite")
    require(((pred[MODELS] >= 0) & (pred[MODELS] <= 1)).to_numpy().all(), "all held estimates bounded")
    pred.to_csv(out / "held_predictions.csv", index=False)
    diag.to_csv(out / "fit_diagnostics.csv", index=False)
    (out / "fitted_parameters.json").write_text(dump(parameters) + "\n")
    # Report scores from the saved deliverable, using round-trip float reads.
    pred = read_csv((out / "held_predictions.csv").read_bytes(), dtype={"level2": str})
    arm_preds = {"baseline6": old_pred}
    for arm in FITTED_ARMS:
        arm_preds[arm] = pred[pred.arm.eq(arm)].drop(columns="arm").copy()
    arm_preds["expanded7_common6"] = arm_preds["expanded7"][arm_preds["expanded7"].bat.isin(SPECIES6)].copy()
    arm_preds["expanded7_common6"].to_csv(out / "expanded7_common6_predictions.csv", index=False)
    mse, ce = {}, {}
    for arm in ARMS:
        p = arm_preds[arm]
        require(len(p) == (371 if arm == "expanded7" else 318), "fixed per-arm prediction rectangle")
        for metric, dest in [("mse", mse), ("fractional_cross_entropy", ce)]:
            loss = loss_table(p, COHORTS[arm], metric)
            loss.to_csv(out / f"{arm}_species_fold_{metric}.csv", index=False)
            dest[arm] = summarize(loss, COHORTS[arm], metric)
    old_result = json.loads(member(zs["fg5.zip"], "result.json"))
    replay_mse = recursive_difference(mse["baseline6"], old_result["arms_mse"]["fractional_logit"])
    replay_ce = recursive_difference(ce["baseline6"], old_result["fractional_logit_cross_entropy_secondary"])
    require(max(replay_mse, replay_ce) < 1e-12, "all old FG5 summaries replay without refit")
    within, between = consistency(mse)
    decomposition, changes = [], []
    for frame in FOLDS:
        for guild in GUILDS6:
            gs = {a: mse[a][frame]["guilds"][guild] for a in ARMS}
            gain = {a: gs[a]["contrasts"]["own_vs_opposing_primary"]["mean_gain"] for a in ARMS}
            steps = [gain[b] - gain[a] for a, b in zip(ARMS[:-1], ARMS[1:])]
            error = abs((gain[ARMS[-1]] - gain[ARMS[0]]) - sum(steps))
            require(error < 1e-12, "absolute gain telescoping identity")
            decomposition.append({"frame": frame, "guild": guild, **{"gain_" + a: gain[a] for a in ARMS},
                                  "new_study_gain_change": steps[0], "author_reassessment_gain_change": steps[1],
                                  "resource_pool_gain_change": steps[2], "species_composition_gain_change": steps[3],
                                  "total_gain_change": gain[ARMS[-1]] - gain[ARMS[0]], "identity_error": error})
            for a, b in zip(ARMS[:-1], ARMS[1:]):
                own_improvement = gs[a]["mean_mse"]["CF_BG_OWN"] - gs[b]["mean_mse"]["CF_BG_OWN"]
                opp_improvement = gs[a]["mean_mse"]["CF_BG_OPP"] - gs[b]["mean_mse"]["CF_BG_OPP"]
                require(abs(gain[b] - gain[a] - (own_improvement - opp_improvement)) < 1e-12, "underlying MSE change identity")
                changes.append({"frame": frame, "guild": guild, "from_arm": a, "to_arm": b,
                                "gain_from": gain[a], "gain_to": gain[b], "gain_change": gain[b] - gain[a],
                                "own_mse_improvement": own_improvement, "opposing_mse_improvement": opp_improvement})
    pd.DataFrame(decomposition).to_csv(out / "sequential_gain_decomposition.csv", index=False)
    pd.DataFrame(changes).to_csv(out / "sequential_underlying_mse_changes.csv", index=False)
    new = diag[diag.evaluation_origin.eq("new_fit")]
    origin_counts = diag.evaluation_origin.value_counts().to_dict()
    require(sum(origin_counts.values()) == 1463 and int(new.reference_coefficients_available.sum()) == len(new), "complete new/reused accounting")
    result = {"stage": "FG6", "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
              "primary_arm": "expanded7", "arm_order_for_descriptive_decomposition": ARMS,
              "cohorts": COHORTS, "arms_mse": mse, "arms_fractional_cross_entropy_secondary": ce,
              "within_guild_consistency": within, "between_guild_direction_consistency": between,
              "expanded_understory_consistency": within["expanded7"]["understory"]["passes_both_geographies"],
              "sequential_gain_decomposition": decomposition,
              "verification": {"design_rows": len(design), "new_arm_prediction_rows": len(pred), "logical_model_evaluations": len(diag),
                               "evaluations_by_origin": origin_counts, "new_fits": len(new), "FG4_models_refitted": 0, "FG5_models_refitted": 0,
                               "baseline_mse_max_abs_difference": replay_mse, "baseline_ce_max_abs_difference": replay_ce,
                               "newton_max_gradient_inf_all_evaluations": float(diag.newton_gradient_inf.max()),
                               "cache_replay_max_gradient_inf": float(diag.cache_replay_gradient_inf.max()),
                               "reference_max_gradient_inf_all_evaluations": float(diag.reference_gradient_inf.max()),
                               "solver_max_objective_difference": float(diag.objective_difference.max()),
                               "solver_max_prediction_difference": float(diag.prediction_difference.max()),
                               "solver_max_beta_difference": float(diag.beta_difference.max()),
                               "reference_false_flags_all_evaluations": int((~diag.reference_optimizer_success.astype(bool)).sum()),
                               "reference_false_flags_new_fits": int((~new.reference_optimizer_success.astype(bool)).sum()),
                               "new_fit_newton_roundoff_acceptances": int(new.newton_roundoff_acceptances.sum()),
                               "bounded_probability_min": float(pred[MODELS].min().min()), "bounded_probability_max": float(pred[MODELS].max().max()),
                               "bounded_out_of_range_predictions": 0,
                               "new_reference_coefficients_saved": True, "cached_FG5_reference_coefficients_unavailable": True},
              "limitations": ["Exploratory extension after known FG4/FG5 outcomes; not independent confirmation",
                              "S. asperum is a reference-specific historical authored operational taxon, not a voucher redetermination",
                              "Seven species/five genera still have complete guild-genus confounding",
                              "Native plant checklist and mapped-range fractions are proxies, not local fruit or feeding-height measurements",
                              "Core and broad geographic frames overlap; descriptive flags are not p-values",
                              "The telescoping decomposition describes analysis changes, not causal biological mediation",
                              "Existing FG5 results and its failed both-bounded-treatment flag remain unchanged"]}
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
        r = score(prepared, args.out)
        print("FG6_RESULT", dump({"expanded_understory_consistency": r["expanded_understory_consistency"], "verification": r["verification"]}), flush=True)
    manifest = {"stage": "FG6", "audit_only": args.audit_only, "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
                "code_sha256": sha(Path(__file__).read_bytes()), "fg5_code_sha256": FG5_CODE_SHA, "reference_code_sha256": REFERENCE_CODE_SHA,
                "input_sha256": INPUT_PINS, "frozen_input_zip_sha256": FROZEN_INPUT_SHA,
                "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
                "files": {f.name: {"bytes": f.stat().st_size, "sha256": sha(f.read_bytes())} for f in sorted(args.out.iterdir())
                          if f.is_file() and f.name != "manifest.json"}}
    (args.out / "manifest.json").write_text(dump(manifest) + "\n")


if __name__ == "__main__":
    main()
