"""Omnibus bootstrap check and marginal working models for common and regional slopes."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import helmert

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE / "partition"))
from fit import fit


def squared_distances(a, b):
    # Squared distances between independent draws, in orthonormal coordinates.
    return np.maximum(0, (a*a).sum(axis=1)[:, None] + (b*b).sum(axis=1) - 2 * a @ b.T)


def analyze(input_dir, main):
    point = pd.read_csv(input_dir / "points.csv")
    labels = point.species.to_list()
    H = helmert(len(labels), full=False)
    E, N = [point[k].to_numpy() for k in ("europe","north")]
    names = labels
    phy = np.load(BASE / "traits/phylo_covariance.npz")
    order = [list(phy["species"]).index(n) for n in names]
    trees = phy["matrices"][:, order, :][:, :, order]
    assert trees.shape == (20, len(names), len(names))
    tr = pd.read_csv(BASE / "traits/traits.csv").set_index("species")
    x = np.log(tr.loc[names, "AR"].to_numpy())
    results, models = [], []
    for scheme in ["block", "provider"]:
        # Source domain scales remain fixed. Regions have disjoint providers and blocks.
        en = [pd.read_csv(input_dir/f"{r}_{scheme}_draws.csv")[labels].dropna().to_numpy()
              for r in ("europe","north")]
        e, n = [z @ H.T for z in en]
        obs = float(np.sum((H @ (N-E))**2))
        centered_e, centered_n = e.mean(0), n.mean(0)
        fitted_e, fitted_n = H@E, H@N
        for centering,a,b in [("bootstrap_mean",centered_e,centered_n),("fitted_point",fitted_e,fitted_n)]:
            null = squared_distances(e-a, n-b)
            tail = (null >= obs).mean()
            results.append({"roster":len(names),"scheme":scheme,"centering":centering,"n_europe":len(e),
                "n_north":len(n),"observed_squared_norm":obs,"null_95":np.quantile(null,.95),
                "null_tail_fraction":tail,
                "bootstrap_center_drift_norm":np.linalg.norm((centered_n-fitted_n)-(centered_e-fitted_e))})
        if not main:
            continue
        S = sum(np.cov(z,rowvar=False) for z in en)/4
        for axis,y in [("two_region_mean",(E+N)/2),("half_north_minus_europe",(N-E)/2)]:
            for scale in [.05,.10,.20]:
                kw = dict(y=y,S=S,x=x,trees=trees,train=np.arange(len(y)),test=[],trait=True,pool=True,scale=scale)
                fitrow=fit(**kw)
                if scale==.10:
                    fine=fit(**kw,counts=(63,33))
                    err=max(abs(fitrow[k]-fine[k]) for k in ("beta_mean","tau_mean","lambda_mean"))
                    assert err<.002
                else:
                    err=None
                models.append({"axis":axis,"scheme":scheme,"prior_scale":scale,"quad_check":err,**fitrow})
    return results,models


if __name__=="__main__":
    inputs=HERE.parent / "inputs"
    out, models = analyze(inputs, True)
    subset=inputs/"core"
    if subset.is_dir():
        core,_=analyze(subset, False)
        out.extend(core)
    for name in ("refit8","refit7"):
        refit=HERE.parent/name
        if refit.is_dir():
            restricted,_=analyze(refit, False)
            out.extend(restricted)
    pd.DataFrame(out).to_csv(HERE/"profile_check.csv",index=False)
    (HERE/"marginal_models.json").write_text(json.dumps(models,indent=2,allow_nan=False)+"\n")
    print(pd.DataFrame(out).to_string(index=False))
