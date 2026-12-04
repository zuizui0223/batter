"""Compare BM, one-optimum OU and independent species effects on field layer use."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "resource_climate_layers"
# End points are the limits of the same fixed-root, unit-tip-variance kernel.
HALF = [np.inf, 128, 64, 32, 16, 8, 4, 2, 1, .5, .25, 0]
FRACTION = np.linspace(0, 1, 11)
VAR = np.r_[0, np.exp(np.arange(-4.5, 5.01, .125))]
SIMULATIONS = 499


def kernels(ages):
    crown = ages.max(axis=(1,2))[:,None,None]
    output = []
    for half in HALF:
        if np.isinf(half):
            correlation = 1 - ages / crown
        elif half == 0:
            correlation = np.broadcast_to(np.eye(ages.shape[-1]), ages.shape)
        else:
            rate = 2*np.log(2)/half
            correlation = np.exp(-rate*ages) * np.expm1(-rate*(crown-ages)) / np.expm1(-rate*crown)
        matrix = correlation.mean(axis=0)
        assert np.allclose(np.diag(matrix),1) and np.linalg.eigvalsh(matrix).min() > -1e-8
        output.append(matrix)
    return output


def restricted_data(sub, cap):
    n = sub.low.to_numpy() + sub.high.to_numpy()
    n_eff = np.minimum(n, cap)
    hi = n_eff * sub.high.to_numpy() / n + .5
    lo = n_eff * sub.low.to_numpy() / n + .5
    y = np.log(hi/lo) - np.log(sub.effort_ratio.to_numpy())
    w = (1/hi + 1/lo)**-.5
    x = pd.get_dummies(sub.forest, dtype=float).to_numpy()
    transform = null_space((w[:,None]*x).T).T * w
    assert np.allclose(transform@x,0) and np.allclose((transform/w)@(transform/w).T, np.eye(len(transform)))
    return transform@y, transform


def design(sub, transform, matrices):
    tips = sub.tip.to_numpy()
    identity = transform@transform.T
    candidates = []
    for kernel in matrices:
        phy = transform@kernel[np.ix_(tips,tips)]@transform.T
        for fraction in FRACTION:
            values, axes = np.linalg.eigh(fraction*phy+(1-fraction)*identity)
            assert values.min() > -1e-7
            diagonal = 1 + VAR[:,None]*np.maximum(0,values)
            candidates.append((axes, 1/diagonal, np.log(diagonal).sum(axis=1)))
    return candidates


def profile(z, candidates):
    # z contains one observed or many simulated REML contrast vectors.
    scores, var_indices = [], []
    for axes, inv, det in candidates:
        criterion = det[:,None] + inv@((axes.T@z)**2)
        best = np.argmin(criterion,axis=0)
        scores.append(criterion[best,np.arange(z.shape[1])])
        var_indices.append(best)
    shape = (len(HALF),len(FRACTION),z.shape[1])
    return np.reshape(scores,shape), np.reshape(var_indices,shape)


def fit(sub, cap, matrices, seed=None):
    y, transform = restricted_data(sub,cap)
    candidates = design(sub, transform, matrices)
    raw, variances = profile(y[:,None], candidates)
    scores = raw[:,:,0]
    best_f = scores.argmin(axis=1)
    by_half = scores.min(axis=1)
    best = by_half.argmin()
    delta = np.maximum(0,by_half - by_half[best])
    result = dict(rows=len(sub), species=sub.species.nunique(), forests=sub.forest.nunique(),
                  half_life_ma=HALF[best], gain_2logL_over_BM=delta[0], gain_2logL_over_independent=delta[-1],
                  variance_grid=VAR[variances[best,best_f[best],0]], species_fraction=FRACTION[best_f[best]],
                  bootstrap_BM_p=np.nan, bootstrap_independent_p=np.nan)
    if seed is not None:
        for base, key in [(0,"bootstrap_BM_p"), (len(HALF)-1,"bootstrap_independent_p")]:
            idx = base*len(FRACTION) + best_f[base]
            axes, inv, det = candidates[idx]
            v = variances[base,best_f[base],0]
            rng = np.random.default_rng(seed+base)
            sim = axes@((1/np.sqrt(inv[v]))[:,None]*rng.normal(size=(len(y),SIMULATIONS)))
            sim_scores,_ = profile(sim,candidates)
            improvement = sim_scores[base].min(axis=0)-sim_scores.min(axis=(0,1))
            result[key] = (1 + np.sum(improvement >= delta[base]-1e-8))/(SIMULATIONS+1)
    rows = [dict(half_life_ma=h, relative_deviance=d, species_fraction=FRACTION[j],
                 variance_grid=VAR[variances[i,j,0]]) for i,(h,d,j) in enumerate(zip(HALF,delta,best_f))]
    return result, rows


def main():
    f = pd.read_csv(BASE/"field.csv")
    archive = np.load(HERE/"field_node_ages.npz")
    names = archive["names"].tolist()
    f["tip"] = f.species.map({s:i for i,s in enumerate(names)})
    f = f.dropna(subset="tip").copy()
    f["tip"] = f.tip.astype(int)
    ages = archive["ages_ma"]
    matrices = kernels(ages)
    results, curves = [], []
    for i,(method,group) in enumerate(f.groupby("method")):
        scenarios = [(5,30,"all"),(10,30,"all"),(5,10,"all"),(5,np.inf,"all")]
        scenarios.extend((5,30,forest) for forest in sorted(group.forest.unique()))
        for cutoff,cap,excluded in scenarios:
            sub = group[(group.low+group.high >= cutoff) & group.forest.ne(excluded)]
            key = dict(method=method, cutoff=cutoff, effective_count_cap=cap, excluded_forest=excluded, trees="mean20")
            primary = cutoff==5 and cap==30 and excluded=="all"
            res, rows = fit(sub,cap,matrices,seed=812+i if primary else None)
            results.append({**key,**res})
            if primary:
                curves.extend({**key,**r} for r in rows)
        sub = group[group.low+group.high>=5]
        for j, draw in enumerate(archive["draw_indices"]):
            key = dict(method=method, cutoff=5, effective_count_cap=30, excluded_forest="all", trees=f"draw_{draw}")
            res,_ = fit(sub,30,kernels(ages[j:j+1]))
            results.append({**key,**res})
    pd.DataFrame(results).to_csv(HERE/"vertical_models.csv",index=False,float_format="%.10g")
    pd.DataFrame(curves).to_csv(HERE/"half_life_profiles.csv",index=False,float_format="%.10g")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
