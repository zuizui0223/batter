"""Exploratory variance decomposition and held-forest upper-layer prediction.

Input: immutable all_pair_layer_transfer archive on parent commit 56fada3.
Run from any directory: python prospective/phylogenetic_layer_meta_regression/analysis.py
Use --forecast to also run leave-one-forest-out models (no held data in fitting).
"""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import expit, xlogy, xlog1py
from numpy.polynomial.hermite import hermgauss
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer"
COMPONENTS = ("phylogeny", "species", "forest", "species_forest")
MODELS = {"null": (2, 3), "iid": (1, 2, 3), "phylogenetic": (0, 1, 2, 3)}
SCENARIOS = {"primary": (5, 30), "min10": (10, 30), "cap100": (5, 100), "uncapped": (5, np.inf)}
STARTS = (np.array([1., .25, .25, .36]), np.array([.16, 1., 1., .16]))


def load_inputs():
    df = pd.read_csv(INPUT / "field_inventory.csv")
    with np.load(INPUT / "node_ages.npz", allow_pickle=False) as f:
        names, ages = f["names"].tolist(), f["ages_ma"].astype(float)
    assert ages.shape == (20, len(names), len(names))
    assert len(set(names)) == len(names)
    assert np.allclose(ages, ages.transpose(0, 2, 1))
    assert np.allclose(ages.diagonal(axis1=1, axis2=2), 0)
    k = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    assert np.allclose(np.diag(k), 1)
    assert np.linalg.eigvalsh(k).min() > 0
    assert len(df) == 594 and df.species.nunique() == 194
    assert not df.duplicated(["forest", "condition", "method", "species"]).any()
    df["tip"] = df.species.map(dict(zip(names, range(len(names)))))
    return df, k


def panel(df, method, minimum, cap):
    d = df.loc[(df.method == method) & (df.records >= minimum) &
               df.tip.notna() & (df.forest != "PedrasGrandes")].dropna(
                   subset=["low", "high", "effort_ratio"]).copy()
    assert (d.effort_ratio > 0).all()
    assert np.allclose(d.low + d.high, d.records)
    d = d.loc[d.groupby(["forest", "condition"]).forest.transform("size") >= 2].copy()
    d["tip"] = d.tip.astype(int)
    n = np.minimum(cap, d.records.to_numpy())
    h, l = n*d.high/d.records + .5, n*d.low/d.records + .5
    d["y"], d["v"] = np.log(h/l/d.effort_ratio), 1/h + 1/l
    return d.reset_index(drop=True)


def fit(d, k, model="phylogenetic"):
    tips, forests = d.tip.to_numpy(), d.forest.to_numpy()
    s = (tips[:, None] == tips).astype(float)
    f = (forests[:, None] == forests).astype(float)
    active = list(MODELS[model])
    kernels = np.stack([k[np.ix_(tips, tips)], s, f, s*f])[active]
    n = len(d)
    eye, one = np.eye(n), np.ones(n)
    y, v = d.y.to_numpy(), d.v.to_numpy()

    def objective(t, detail=False):
        c = np.einsum("i,ijk->jk", t, kernels)
        c[np.diag_indices(n)] += v
        l = cho_factor(c, lower=True, check_finite=False)
        ci1 = cho_solve(l, one, check_finite=False)
        ciy = cho_solve(l, y, check_finite=False)
        xx = one @ ci1
        beta = (one @ ciy)/xx
        a = ciy - beta*ci1
        val = .5*(2*np.log(np.diag(l[0])).sum() + np.log(xx) + (y-beta) @ a)
        if detail:
            theta = np.zeros(4)
            theta[active] = t
            return dict(theta=theta, objective=float(val), beta=float(beta),
                        se=float(xx**-.5), factor=l, alpha=a, ci1=ci1, xx=xx)
        ci = cho_solve(l, eye, check_finite=False)
        proj = ci - np.outer(ci1, ci1)/xx
        grad = .5*np.einsum("ij,kij->k", proj-np.outer(a,a), kernels)
        return val, grad

    runs = [minimize(objective, start[active], jac=True, method="L-BFGS-B",
                     bounds=[(0, None)]*len(active),
                     options={"ftol":1e-12, "gtol":1e-7, "maxiter":1000})
            for start in STARTS]
    if not all(x.success for x in runs):
        raise RuntimeError([str(x.message) for x in runs])
    if abs(runs[0].fun-runs[1].fun) > 1e-5:
        raise RuntimeError("Initializations disagree")
    best = min(runs, key=lambda x:x.fun)
    out = objective(best.x, True)
    out["start_objective_gap"] = abs(runs[0].fun-runs[1].fun)
    return out


def summarize(d, result):
    t = result["theta"]
    w = 1/d.v.to_numpy()
    typical = (len(d)-1)/(w.sum()-(w*w).sum()/w.sum())
    total = t.sum()
    return dict(n=len(d), species=d.species.nunique(), forests=d.forest.nunique(),
                typical_working_variance=typical, beta=result["beta"], se=result["se"],
                objective=result["objective"], start_objective_gap=result["start_objective_gap"],
                **{f"var_{c}":v for c,v in zip(COMPONENTS,t)},
                **{f"latent_share_{c}":v/total for c,v in zip(COMPONENTS,t)},
                **{f"i2_working_{c}":v/(total+typical) for c,v in zip(COMPONENTS,t)},
                i2_working_total=total/(total+typical))


def held_forest(d, k):
    # Marginal upper-record probability, NOT conditional pair ranking.
    # Unknown forest and species-by-forest terms are integrated out; the effort
    # ratio is an observation offset. Training includes no row of the held forest.
    nodes, weights = hermgauss(30)
    weights /= np.sqrt(np.pi)
    out = []
    for forest in sorted(d.forest.unique()):
        train = d[d.forest != forest].reset_index(drop=True)
        test = d[d.forest == forest].reset_index(drop=True)
        fits = {model:fit(train,k,model) for model in MODELS}
        ti, tj = test.tip.to_numpy(), train.tip.to_numpy()
        obs = test.high.to_numpy()/test.records.to_numpy()
        seen = np.isin(ti, tj)
        block = test[["method","forest","condition","species","high","low","records","effort_ratio"]].copy()
        block["seen_species"] = seen
        for model, g in fits.items():
            t = g["theta"]
            cross = t[0]*k[np.ix_(ti,tj)] + t[1]*(ti[:,None] == tj)
            solve = cho_solve(g["factor"], cross.T, check_finite=False)
            mu = g["beta"] + cross @ g["alpha"]
            pv = t.sum() - (cross*solve.T).sum(axis=1) + (1-cross@g["ci1"])**2/g["xx"]
            if (pv < -1e-8).any():
                raise RuntimeError("Negative predictive variance")
            p = expit(mu[:,None] + np.log(test.effort_ratio.to_numpy())[:,None] +
                      np.sqrt(2*np.maximum(pv,0))[:,None]*nodes) @ weights
            p = np.clip(p,1e-12,1-1e-12)
            block["p_"+model] = p
            block["loss_"+model] = -xlogy(obs,p)-xlog1py(1-obs,-p)
        out.append(block)
    return pd.concat(out, ignore_index=True)


def score_forecasts(rows):
    losses = ["loss_"+m for m in MODELS]
    results = []
    for support, d in [("all", rows), ("known",rows[rows.seen_species]),("novel", rows[~rows.seen_species])]:
        if d.empty:
            continue
        # First average repeated conditions within forest-species, then species,
        # then forests, so a very large recording archive cannot dominate.
        site = d.groupby(["method","forest","species"])[losses].mean().groupby(["method","forest"]).mean()
        site = site.reset_index()
        for method,g in site.groupby("method"):
            results.append(dict(method=method, support=support, forests=len(g),
                **g[losses].mean().to_dict(),
                phylogenetic_wins_null=int((g.loss_phylogenetic<g.loss_null).sum()),
                phylogenetic_wins_iid=int((g.loss_phylogenetic<g.loss_iid).sum())))
    return pd.DataFrame(results)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--forecast", action="store_true")
    p.add_argument("--method", choices=["capture","acoustic"])
    p.add_argument("--out",type=Path,default=HERE/"reproduced")
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    raw,k=load_inputs()
    methods=[args.method] if args.method else ["capture","acoustic"]
    summaries, forecasts=[],[]
    for m in methods:
        for scenario,(minimum,cap) in SCENARIOS.items():
            d=panel(raw,m,minimum,cap)
            if scenario=="primary":
                assert len(d)=={"capture":231,"acoustic":76}[m]
            summaries.append(dict(method=m, scenario=scenario,
                                  **summarize(d,fit(d,k))))
            if scenario=="primary" and args.forecast:
                forecasts.append(held_forest(d,k))
    pd.DataFrame(summaries).to_csv(args.out/"variance_reml.csv",index=False,float_format="%.10g")
    if forecasts:
        rows=pd.concat(forecasts,ignore_index=True)
        rows.to_csv(args.out/"held_forest_rows.csv",index=False,float_format="%.10g")
        score_forecasts(rows).to_csv(args.out/"held_forest_summary.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
