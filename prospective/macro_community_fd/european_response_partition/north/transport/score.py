"""Reproduce the historical known-taxa fit, then score four fixed northern pairs.

Run with single-threaded BLAS. Only aggregate or block-count summaries are saved.
Use ../input/prepare.py (see the top-level report) for immutable original sources.
"""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize


HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "input"
FOCAL = "5218507"
OTHERS = ["2432655", "2432439", "2432389", "5218522"]
SEED = 20261129


def prepare():
    source = INPUT / "src/fixed_northern_transfer_v1.py"
    text = source.read_text()
    marker = "# Trait tables use exact physical source"
    assert text.count(marker) == 1
    ns = {"__file__": str(source)}
    initial = os.getcwd()
    os.chdir(INPUT)
    try:
        exec(compile(text.split(marker)[0], str(source), "exec"), ns)
    finally:
        os.chdir(initial)
    return ns


def fit_and_score(ns):
    archive, north = ns["A"], ns["B"]
    ids = np.array([ns["ix"][k] for k in ns["roster"]])
    old = np.ones(len(archive["z"]), dtype=bool)
    new = np.isin(north["sa"], ids) & np.isin(north["sb"], ids)
    trait = pd.read_csv(INPUT / "northern_transfer/trait_audit.csv", dtype={"species_key": str}).set_index("species_key")
    ar = trait.loc[ns["roster"], "AR"].to_numpy()
    az = (ar - ar.mean()) / ar.std()
    count = len(ar)
    projection = np.eye(count) - np.ones((count, count))/count - np.outer(az, az)/count
    lookup = {key: idx for idx, key in enumerate(ids)}
    transform = ns["transforms"](old)

    def design(d, mask):
        env, profile = transform(d, mask)
        sa = [lookup[i] for i in d["sa"][mask]]
        sb = [lookup[i] for i in d["sb"][mask]]
        diff = np.eye(count)[sa] - np.eye(count)[sb]
        projected = diff @ projection
        base = np.column_stack([(projected[:, :, None] * env[:, None, :]).reshape(len(env), -1),
                                (diff @ az)[:, None] * env])
        return base, diff * profile[:, None]

    X, R = design(archive, old)
    Y, S = design(north, new)
    weight = ns["weights"](archive, old)

    def solve(matrix):
        result = minimize(ns["obj"], np.zeros(matrix.shape[1]),
                          args=(np.ascontiguousarray(matrix), weight),
                          method="L-BFGS-B", jac=True,
                          options={"maxiter": 400, "ftol": 1e-12, "gtol": 1e-7})
        if not result.success:
            raise RuntimeError(result.message)
        return result.x

    base = solve(X)
    full = solve(np.column_stack([X, R]))
    baseline = Y @ base
    ablated = Y @ full[:-count]
    full_lp = ablated + S @ full[-count:]
    scores = np.full((len(new), 3), np.nan)
    scores[new] = -np.logaddexp(0, -np.column_stack([baseline, full_lp, ablated]))
    north_weight = ns["weights"](north, new)
    observed = north_weight @ scores[new, :2]
    prior = json.loads((INPUT / "northern_transfer/report.json").read_text())["known_species_transfer"]
    expected = np.array([prior["scores"][label] for label in ["flex_base", "flex_profile"]])
    max_error = float(np.max(np.abs(observed - expected)))
    assert int(new.sum()) == prior["scored_comparisons"] and max_error < 1e-8
    endpoints = np.unique(np.r_[archive["ca"], archive["cb"]])
    sd = archive["raw"][endpoints, -1].std()
    slopes = dict(zip(ns["roster"], full[-count:] * .1 / sd))
    return scores, slopes, max_error


def pair_row(ns, scores, slopes, other):
    north = ns["B"]
    s, t = sorted([ns["ix"][other], ns["ix"][FOCAL]])
    match = (north["sa"] == s) & (north["sb"] == t)
    cells = np.unique(np.r_[north["ca"][match], north["cb"][match]])
    group_sources = np.asarray(north["sources"])
    src = group_sources[north["gi"]]
    blocks = np.unique(north["block"][match])
    providers = np.unique(src[match])
    delta_r50 = north["raw"][north["ca"][match], -1] - north["raw"][north["cb"][match], -1]
    row = {"taxon": other, "comparisons": int(match.sum()), "nonzero_R50": int(np.count_nonzero(delta_r50)),
           "blocks": len(blocks), "providers": len(providers), "endpoints": len(cells),
           "training_difference": float(slopes[other]-slopes[FOCAL]),
           "eligible": bool(match.sum() >= 10 and len(blocks) >= 3)}
    if not row["eligible"]:
        return row
    assert np.isfinite(scores[match]).all()
    gains = np.column_stack([scores[:, 1] - scores[:, 0], scores[:, 1] - scores[:, 2]])

    def average(mask):
        return ns["weights"](north, mask) @ gains[mask]

    pts = average(match)
    by_block = np.stack([average(match & (north["block"] == b)) for b in blocks])
    assert np.allclose(pts, by_block.mean(axis=0))
    rng = np.random.default_rng(SEED)
    boot = by_block[rng.integers(0, len(blocks), size=(5000,len(blocks)))].mean(axis=1)
    omit = np.stack([average(match & (src != p)) for p in providers]) if len(providers)>1 else None
    for i, name in enumerate(["gain_refit_base", "gain_switch_R50"]):
        row[name] = float(pts[i])
        row[name+"_pos_blocks"] = int(np.count_nonzero(by_block[:,i] > 0))
        row[name+"_q025"],row[name+"_q975"] = np.quantile(boot[:,i],[.025,.975]).tolist()
        if omit is not None:
            row[name+"_omit_min"],row[name+"_omit_max"] = np.quantile(omit[:,i],[0,1]).tolist()
    return row


if __name__ == "__main__":
    source = prepare()
    row_scores, coefs, error = fit_and_score(source)
    rows = [pair_row(source, row_scores, coefs, other) for other in OTHERS]
    pd.DataFrame(rows).to_csv(HERE / "four_pair_scores.csv", index=False)
    (HERE / "replay.json").write_text(json.dumps({"original_known_species": 10, "rows": 47741,
        "max_abs_score_replay_error": error, "pairwise_conditional_bootstrap_draws": 5000,
        "methods":["full model vs separately fitted original baseline", "full model vs same fitted nuisance with R50 term disabled"]}, indent=2))
    print(pd.DataFrame(rows).to_string(index=False), flush=True)
