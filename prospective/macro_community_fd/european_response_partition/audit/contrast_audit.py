"""Summarize every estimable interspecific contrast across the two native axes."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import numpy as np
import pandas as pd
from scipy.linalg import helmert, block_diag


def summarize_cluster(frame, expected_cov, point, transform, h):
    draws = frame.to_numpy(float)
    cov = np.cov(draws, rowvar=False, ddof=1)
    np.testing.assert_allclose(cov, expected_cov, atol=1e-10, rtol=1e-6)
    if len(draws) < 100 or not np.isfinite(draws).all():
        raise ValueError("Too few finite bootstrap draws for a simultaneous band")
    size = draws.shape[1] // 2
    totals = draws.reshape(-1, 2, size).sum(axis=2)
    if np.max(abs(totals)) > 1e-6:
        raise ValueError("Native-axis coefficients are not centered")
    vals = draws @ transform.T
    theta = point @ transform.T
    sd = vals.std(axis=0, ddof=1)
    if (sd <= 0).any():
        raise ValueError("Degenerate contrast")
    maxima = np.max(abs((vals - vals.mean(axis=0)) / sd), axis=1)
    critical = np.quantile(maxima, .95, method="higher")
    lo, hi = theta - critical*sd, theta + critical*sd
    # Secondary sensitivity to the difference between the fitted point and
    # the mean of cluster bootstrap estimates for this regularized estimator.
    point_maxima = np.max(abs((vals-theta)/sd),axis=1)
    point_critical = np.quantile(point_maxima,.95,method="higher")
    qs = np.quantile(vals, [.025, .975], axis=0)
    eigen = np.linalg.eigvalsh(h @ cov @ h.T)
    report = {
        "draws": len(draws), "max_abs_sum_zero": float(np.max(abs(totals))),
        "contrast_cov_min_eigen": float(min(eigen)),
        "contrast_cov_rank": int(np.linalg.matrix_rank(h @ cov @ h.T)),
        "max_sd_units_critical_value": float(critical),
        "point_centered_critical_value": float(point_critical),
        "max_abs_bootstrap_mean_minus_point": float(np.max(abs(vals.mean(axis=0)-theta))),
    }
    return {"point_centered_low":theta-point_critical*sd,
            "point_centered_high":theta+point_critical*sd,
            "se":sd, "bias":vals.mean(axis=0)-theta, "marginal_low":qs[0],
            "marginal_high":qs[1], "simultaneous_low":lo, "simultaneous_high":hi}, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = pd.read_csv(args.source / "point.csv", dtype={"species_key":str})
    data = data.set_index(["axis", "species_key"])
    axes = ["r50", "pavd"]
    keys = sorted(set(data.index.get_level_values("species_key")))
    index = pd.MultiIndex.from_product([axes, keys], names=data.index.names)
    data = data.loc[index]
    columns = [f"{a}:{k}" for a,k in index]
    n = len(keys)
    shapes, records = [], []
    for axis_i,axis in enumerate(axes):
        for i,j in combinations(range(n),2):
            v = np.zeros(n*2)
            v[n*axis_i+i],v[n*axis_i+j]=1,-1
            shapes.append(v)
            records.append((axis, data.loc[(axis,keys[i]),"species"],
                                  data.loc[(axis,keys[j]),"species"]))
    pairs = pd.DataFrame(records, columns=["axis","species_a","species_b"])
    mat = np.asarray(shapes)
    point = data["estimate"].to_numpy()
    pairs["estimate_a_minus_b"] = mat @ point
    h = block_diag(helmert(n), helmert(n))
    report = {"native_change": .1, "contrasts_in_joint_family": len(pairs), "designs":{}}
    for scheme in ["spatial","provider"]:
        frame = pd.read_csv(args.source / f"{scheme}_draws.csv")[columns]
        cv = pd.read_csv(args.source / f"{scheme}_covariance.csv", index_col=0)
        vals, r = summarize_cluster(frame, cv.loc[columns, columns], point, mat,h)
        for name,vec in vals.items():
            pairs[f"{scheme}_{name}"] = vec
        pairs[f"{scheme}_side"] = np.where(vals["simultaneous_low"]>0,1,
                                           np.where(vals["simultaneous_high"]<0,-1,0))
        pairs[f"{scheme}_point_side"] = np.where(vals["point_centered_low"]>0,1,
                                       np.where(vals["point_centered_high"]<0,-1,0))
        r["nonzero_by_axis"] = pairs.groupby("axis")[f"{scheme}_side"].apply(
            lambda x:int((x!=0).sum())).to_dict()
        report["designs"][scheme]=r
    pairs["both_same_side"] = (pairs.spatial_side!=0)&(pairs.provider_side==pairs.spatial_side)
    report["both_nonzero_same_side_by_axis"] = pairs.groupby("axis").both_same_side.sum().to_dict()
    pairs["both_point_centered_same_side"]=(pairs.spatial_point_side!=0)&(pairs.spatial_point_side==pairs.provider_point_side)
    report["both_nonzero_point_centered_by_axis"] = pairs.groupby("axis").both_point_centered_same_side.sum().to_dict()
    args.output.mkdir(exist_ok=True,parents=True)
    pairs.to_csv(args.output/"all_species_pair_contrasts.csv",index=False)
    (args.output/"joint_contrast_audit.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
