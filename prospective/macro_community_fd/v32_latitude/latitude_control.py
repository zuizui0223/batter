"""Score calibrated latitude and climate analogs on the frozen V32 map cells.

python latitude_control.py primary.npz broad.npz original_v32_result.json output.json
Input arrays are cell coordinates (rc), region (reg), latitude (lat), the six
WorldClim predictors (X), true 12-category proportions (Y_raw), and V32's
species-level strategy scale (scale). Outputs are regional/aggregate scores.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist


def balanced_weights(regions, blocks):
    """Give equal total weight to each region and each block within a region."""
    result = np.zeros(len(regions))
    unique_regions = np.unique(regions)
    for r in unique_regions:
        take = regions == r
        keys, ids, sizes = np.unique(blocks[take], return_inverse=True, return_counts=True)
        result[take] = 1 / (len(unique_regions) * len(keys) * sizes[ids])
    assert np.isclose(result.sum(), 1)
    return result


def native_block_folds(rc, grain):
    blocks = rc // grain
    def order(key):
        return hashlib.sha256(repr(tuple(key)).encode()).hexdigest()
    keys = sorted(set(map(tuple, blocks)), key=order)
    mapping = {key:i % 5 for i,key in enumerate(keys)}
    return np.array([mapping[tuple(x)] for x in blocks])


def project_simplex(x):
    sorted_x = np.sort(x, axis=1)[:, ::-1]
    shifts = (sorted_x.cumsum(axis=1) - 1) / np.arange(1, x.shape[1] + 1)
    last = (sorted_x > shifts).sum(axis=1) - 1
    assert np.all(last >= 0)
    result = np.maximum(x - shifts[np.arange(len(x)), last, None], 0)
    assert np.allclose(result.sum(axis=1), 1)
    return result


def source_analog(x, y, regions, blocks, train, target, include_ties):
    weight = balanced_weights(regions[train], blocks[train])
    mean = weight @ x[train]
    sd = np.sqrt(weight @ ((x[train] - mean) ** 2))
    sd[sd < 1e-12] = 1
    z = (x - mean) / sd
    q = z[target]
    output = np.zeros((len(q), y.shape[1]))
    source_regions = np.unique(regions[train])
    for r in source_regions:
        source = np.flatnonzero(train & (regions == r))
        assert len(source) >= 64
        for start in range(0, len(q), 64):
            end = min(start + 64, len(q))
            distances = cdist(q[start:end], z[source], metric="sqeuclidean")
            nearest = np.argsort(distances, axis=1, kind="stable")[:, :64]
            for i, ranks in enumerate(nearest):
                d = distances[i]
                limit = d[ranks[-1]]
                if include_ties:
                    ranks = np.flatnonzero(d <= limit + 1e-12)
                ids = source[ranks]
                _, block, n = np.unique(blocks[ids], return_inverse=True, return_counts=True)
                weights = np.exp(-d[ranks] / (2 * max(limit, 1e-12))) / n[block]
                output[start+i] += (weights / weights.sum()) @ y[ids] / len(source_regions)
    assert np.allclose(output.sum(axis=1), 1)
    return output


def calibrated_loss(pred, y, blocks, folds, scale):
    obs_err = np.zeros(len(y))
    for k in range(5):
        test = folds == k
        cal = folds == (k + 1) % 5
        assert cal.sum() >= 30 and test.sum() >= 30
        assert not set(blocks[cal]) & set(blocks[test])
        weight = balanced_weights(np.zeros(cal.sum()), blocks[cal])
        center = weight @ y[cal]
        if pred is None:
            est = center
        else:
            est = project_simplex(pred[test] + (center - weight @ pred[cal]))
        obs_err[test] = ((est - y[test]) ** 2).sum(axis=1) / scale**2
    return float(balanced_weights(np.zeros(len(y)), blocks) @ obs_err)


def compare(reference, candidate):
    delta = reference - candidate
    omit = [float(np.delete(delta, i).mean()) for i in range(len(delta))]
    return {"percent_lower_mse":float(100 * delta.mean() / reference.mean()),
            "regions_improved":int((delta > 0).sum()), "min_omit_one_mean_gain":min(omit)}


def score(path, ref, cohort):
    a = np.load(path, allow_pickle=False)
    x, y, rc = a["X"], a["Y_raw"], a["rc"].astype(np.int64)
    lat = np.abs(a["lat"].reshape(-1,1))
    scale = float(a["scale"].item())
    reg = a["reg"].astype(str)
    assert x.shape == (len(reg), 6) and y.shape == (len(reg),12)
    assert np.isfinite(x).all() and np.isfinite(lat).all() and (lat<=90).all()
    assert len(np.unique(rc,axis=0)) == len(rc) == ref["cells"]
    assert np.allclose(y.sum(axis=1), 1) and (y >= 0).all() and scale > 0
    features = {"C":(x,False), "L":(lat,True), "L64":(lat,False), "CL":(np.c_[x,lat],False)}
    results = {}
    for grain in [5, 10]:
        _, blocks = np.unique(rc // grain, axis=0, return_inverse=True)
        region_scores = {}
        drift = []
        for r in sorted(set(reg)):
            target = reg == r
            train = ~target & ~np.isin(blocks, blocks[target])
            f = native_block_folds(rc[target], grain)
            yt = y[target]
            scores = {"T":calibrated_loss(None, yt, blocks[target], f, scale)}
            for name, (feature, ties) in features.items():
                pred = source_analog(feature, y, reg, blocks, train, target, ties)
                scores[name] = calibrated_loss(pred, yt, blocks[target], f, scale)
            archived = ref["tests"]["climate"][str(grain)]["regions"][r]["MSE"]
            j = ref["domain_order"].index("strategy")
            drift.extend([abs(scores["T"] - archived["T"][j]), abs(scores["C"] - archived["A"][j])])
            region_scores[r] = scores
        assert max(drift)<1e-9, (cohort,grain,max(drift))
        by = {k:np.array([row[k] for row in region_scores.values()]) for k in ["T",*features]}
        pairs = [("L","T"),("C","L"),("CL","L"),("C","L64"),("CL","L64")]
        comparisons={f"{a}_versus_{b}": compare(by[b],by[a]) for a,b in pairs}
        results[str(grain)] = {"regions":region_scores,"mean_mse":{k:float(v.mean()) for k,v in by.items()},
                               "comparisons":comparisons,"max_v32_replay_error":max(drift)}
    return results


def main():
    parser = argparse.ArgumentParser()
    for name in ["primary", "broad", "reference", "output"]:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    ref=json.loads(args.reference.read_text())
    result = {k:score(getattr(args,k),ref["cohorts"][k],k) for k in ["primary","broad"]}
    q=[v["comparisons"]["CL_versus_L"] for x in result.values() for v in x.values()]
    result["passes_design_rule"] = all(s["regions_improved"] >= 5 and s["min_omit_one_mean_gain"]>0
                                        and s["percent_lower_mse"]>0 for s in q)
    result["inputs_sha256"]={k:hashlib.sha256(getattr(args,k).read_bytes()).hexdigest()
                             for k in ["primary","broad","reference"]}
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
