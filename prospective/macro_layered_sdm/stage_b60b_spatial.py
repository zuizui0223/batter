"""Fixed B60B environmental designs, block uncertainty and held-block checks.

This module does not load data or run analyses on import. Bootstrap predictors
retain their original scales; cross-validation learns scales on training cells.
"""
import numpy as np
import pandas as pd

CONDITION_LIMIT = 1e8
REQUIRED = ("within_entropy", "between_js", "horizontal_entropy")


def blocks(df, grid):
    return df.row.to_numpy(int) // grid * 1000 + df.col.to_numpy(int) // grid


def weights(df, grid):
    if not len(df):
        raise ValueError("Cannot weight an empty cell set")
    _, inverse, counts = np.unique(blocks(df, grid), return_inverse=True,
                                    return_counts=True)
    return 1.0 / (len(counts) * counts[inverse])


def _weight(w, n):
    w = np.asarray(w, float)
    if w.shape != (n,) or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
        raise ValueError("Invalid nonnegative regression weights")
    return w / w.sum()


def _rank(X, w):
    A = X * np.sqrt(w)[:, None]
    singular = np.linalg.svd(A, compute_uv=False)
    tol = singular[0] * max(A.shape) * np.finfo(float).eps
    rank = int((singular > tol).sum())
    condition = float(singular[0] / singular[-1]) if singular[-1] > 0 else None
    return rank, condition


def prepare_design(df, columns, w, required=REQUIRED):
    columns = list(columns)
    w = _weight(w, len(df))
    raw = df[columns].to_numpy(float)
    info = {"observations": len(df), "removed": []}
    if not np.isfinite(raw).all():
        return {"status": "SUPPORT_STOP", "X": None, "names": [],
                "columns": [], "mu": np.array([]), "sd": np.array([]),
                "info": {**info, "reason": "nonfinite predictors"}}
    mu = w @ raw
    sd = np.sqrt(np.maximum(w @ ((raw - mu) ** 2), 0.0))
    keep, zs = [], []
    for j, name in enumerate(columns):
        if sd[j] <= 1e-12:
            info["removed"].append([name, "constant"])
            continue
        z = (raw[:, j] - mu[j]) / sd[j]
        hit = next((columns[k] for k, v in zip(keep, zs)
                    if min(np.max(abs(z - v)), np.max(abs(z + v))) <= 1e-12), None)
        if hit is not None:
            info["removed"].append([name, "exact_affine_duplicate:" + hit])
            continue
        keep.append(j)
        zs.append(z)
    retained = [columns[j] for j in keep]
    X = np.c_[np.ones(len(df)), np.column_stack(zs)] if zs else np.ones((len(df), 1))
    rank, condition = _rank(X, w)
    missing = [name for name in required if name not in retained]
    reason = ("required terms absent: " + ",".join(missing) if missing else
              "rank deficient" if rank != X.shape[1] else
              "condition number exceeds limit" if condition is None or condition > CONDITION_LIMIT else None)
    info.update(rank=rank, design_columns=X.shape[1], condition_number=condition,
                condition_limit=CONDITION_LIMIT, reason=reason)
    return {"status": "COMPUTED" if reason is None else "SUPPORT_STOP", "X": X,
            "names": ["intercept"] + retained, "columns": retained,
            "mu": mu[keep], "sd": sd[keep], "info": info}


def fit(design, Y, w):
    if design["status"] != "COMPUTED":
        raise ValueError("Cannot fit an unsupported design")
    X, Y = design["X"], np.asarray(Y, float)
    w = _weight(w, len(X))
    if len(Y) != len(X) or not np.isfinite(Y).all():
        raise ValueError("Invalid response")
    root = np.sqrt(w)
    return np.linalg.lstsq(X * root[:, None],
                          Y * (root if Y.ndim == 1 else root[:, None]), rcond=None)[0]


def influence(design, w, term="within_entropy"):
    X = design["X"]
    w = _weight(w, len(X))
    j = design["names"].index(term)
    nuisance = np.delete(X, j, axis=1)
    root = np.sqrt(w)
    projection = np.linalg.lstsq(nuisance * root[:, None], X[:, j] * root, rcond=None)[0]
    residual = X[:, j] - nuisance @ projection
    denominator = float(w @ (residual ** 2))
    if denominator <= 0 or not np.isfinite(denominator):
        raise ValueError("No residual predictor variation")
    return w * residual / denominator


def spatial_bootstrap(regions, n=1999, seed=(20261206, 60, 4)):
    rng = np.random.default_rng(seed)
    draws = pd.DataFrame({"draw": np.arange(n)})
    summaries, values, valids = {}, [], []
    for region in sorted(regions):
        item = regions[region]
        X, Y = item["design"]["X"], np.asarray(item["residual"], float)
        if Y.shape != (len(X), 2) or not np.isfinite(Y).all():
            raise ValueError("Bootstrap requires finite wing/acoustic residual columns")
        w = _weight(item["w"], len(X))
        j = item["design"]["names"].index("within_entropy")
        group, inverse = np.unique(blocks(item["data"], 10), return_inverse=True)
        counts = rng.multinomial(len(group), np.full(len(group), 1 / len(group)), size=n)
        answer, valid, reason = np.full((n, 2), np.nan), np.zeros(n, bool), np.full(n, "", object)
        for b in range(n):
            wb = _weight(w * counts[b, inverse], len(w))
            rank, condition = _rank(X, wb)
            if rank != X.shape[1]:
                reason[b] = "rank deficient"
            elif condition is None or condition > CONDITION_LIMIT:
                reason[b] = "condition number exceeds limit"
            else:
                coefficients = fit(item["design"], Y, wb)[j]
                if np.isfinite(coefficients).all():
                    answer[b], valid[b] = coefficients, True
                else:
                    reason[b] = "nonfinite fit"
        draws[region + "_valid"] = valid
        draws[region + "_failure"] = reason
        draws[region + "_wing"] = answer[:, 0]
        draws[region + "_acoustic"] = answer[:, 1]
        draws[region + "_difference"] = answer[:, 1] - answer[:, 0]
        summaries[region] = {"blocks10": len(group), "valid_draws": int(valid.sum()),
                             "failures": pd.Series(reason[~valid]).value_counts().astype(int).to_dict()}
        values.append(answer)
        valids.append(valid)
    joint = np.logical_and.reduce(valids) if valids else np.zeros(n, bool)
    mean = np.mean(np.stack(values), axis=0) if values else np.full((n, 2), np.nan)
    mean[~joint] = np.nan
    difference = mean[:, 1] - mean[:, 0]
    draws["joint_valid"] = joint
    draws["mean_wing"], draws["mean_acoustic"] = mean[:, 0], mean[:, 1]
    draws["mean_difference"] = difference
    enough = int(joint.sum()) >= 1900
    interval = np.quantile(difference[joint], [.025, .975]).tolist() if enough else None
    domain_intervals = ({k: np.quantile(mean[joint, i], [.025, .975]).tolist()
                         for i, k in enumerate(["wing", "acoustic"])} if enough else None)
    summary = {"status": "COMPUTED" if enough else "SUPPORT_STOP", "draws": n,
               "joint_valid_draws": int(joint.sum()), "required_joint_valid": 1900,
               "interval": interval, "mean_contrast_interval": interval,
               "domain_intervals": domain_intervals,
               "regions": summaries, "predictor_scales": "fixed original regional scales",
               "interval_target": "equal-region difference slope, joint-valid draw indices only"}
    return summary, draws


def spatial_cv(regions):
    rows, predictions, region_summary = [], [], {}
    for region in sorted(regions):
        item = regions[region]
        data = item["data"]
        response = np.asarray(item["residual"], float)
        if response.shape != (len(data), 2) or not np.isfinite(response).all():
            raise ValueError("CV requires finite wing/acoustic residual columns")
        Y = response[:, 1] - response[:, 0]
        b10 = blocks(data, 10)
        retained = item["design"]["columns"]
        for block in np.unique(b10):
            test, train = b10 == block, b10 != block
            row = {"region": region, "held_block10": int(block), "train_cells": int(train.sum()),
                   "test_cells": int(test.sum()), "status": "SUPPORT_STOP", "reason": None}
            if not train.any():
                row["reason"] = "empty training set"
                rows.append(row)
                continue
            wt, wtest = weights(data.loc[train], 5), weights(data.loc[test], 5)
            design = prepare_design(data.loc[train], retained, wt)
            row["full_condition"] = design["info"].get("condition_number")
            if design["status"] != "COMPUTED" or design["columns"] != retained:
                row["reason"] = "training design unsupported or changed: " + str(design["info"])
                rows.append(row)
                continue
            row["train_residual_df"] = int(train.sum()) - design["X"].shape[1]
            if row["train_residual_df"] < 20:
                row["reason"] = "fewer than 20 residual training degrees of freedom"
                rows.append(row)
                continue
            j = design["names"].index("within_entropy")
            select = np.arange(design["X"].shape[1]) != j
            base = {**design, "X": design["X"][:, select]}
            rank, condition = _rank(base["X"], wt)
            row["base_condition"] = condition
            if rank != base["X"].shape[1] or condition is None or condition > CONDITION_LIMIT:
                row["reason"] = "baseline training design unsupported"
                rows.append(row)
                continue
            Xtest = np.c_[np.ones(test.sum()), (data.loc[test, retained].to_numpy(float) - design["mu"]) / design["sd"]]
            y0, y1 = Xtest[:, select] @ fit(base, Y[train], wt), Xtest @ fit(design, Y[train], wt)
            if not np.isfinite(y0).all() or not np.isfinite(y1).all():
                row["reason"] = "nonfinite held prediction"
                rows.append(row)
                continue
            mse0, mse1 = float(wtest @ ((Y[test] - y0) ** 2)), float(wtest @ ((Y[test] - y1) ** 2))
            row.update(status="COMPUTED", M0_MSE=mse0, M1_MSE=mse1, gain=mse0-mse1)
            rows.append(row)
            predictions.extend({"region": region, "held_block10": int(block), "parent_id": int(parent),
                                "observed_difference": float(y), "prediction_M0": float(a),
                                "prediction_M1": float(b), "test_weight": float(w)}
                               for parent, y, a, b, w in zip(data.loc[test, "parent_id"], Y[test], y0, y1, wtest))
        valid = [r for r in rows if r["region"] == region and r["status"] == "COMPUTED"]
        coverage = sum(r["test_cells"] for r in valid) / len(data)
        mse0 = float(np.mean([r["M0_MSE"] for r in valid])) if valid else None
        mse1 = float(np.mean([r["M1_MSE"] for r in valid])) if valid else None
        region_summary[region] = {"eligible_cells": len(data), "eligible_folds": len(np.unique(b10)),
                                  "valid_folds": len(valid), "held_cell_coverage": coverage,
                                  "M0_MSE": mse0, "M1_MSE": mse1,
                                  "gain": mse0-mse1 if valid else None,
                                  "positive_folds": sum(r["gain"] > 0 for r in valid),
                                  "support_pass": len(valid) >= 8 and coverage >= .8}
    valid = [r for r in rows if r["status"] == "COMPUTED"]
    enough = bool(region_summary) and all(r["support_pass"] for r in region_summary.values())
    positive = sum(r["gain"] > 0 for r in valid)
    region_means_available = bool(region_summary) and all(r["valid_folds"] for r in region_summary.values())
    means = {k: float(np.mean([r[k] for r in region_summary.values()])) if region_means_available else None
             for k in ["M0_MSE", "M1_MSE", "gain"]}
    passed = (enough and all(r["gain"] > 0 for r in region_summary.values())
              and 3 * positive >= 2 * len(valid))
    return ({"status": "COMPUTED" if enough else "SUPPORT_STOP", "regions": region_summary,
             "paired_valid_folds": len(valid), "positive_folds": positive,
             "positive_fold_fraction": positive / len(valid) if valid else None,
             "equal_region": means, "screen_pass": bool(passed),
             "target": "fixed repertoire-adjusted disparity difference; paired-valid held locations"},
            pd.DataFrame(rows), pd.DataFrame(predictions))
