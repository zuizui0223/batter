"""Flight filters, sensing partitions: exploratory phylogenetic comparative analysis."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).parent))
from guild_map import assign  # noqa: E402

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parents[1] / "work" / "v55b_global"
pred = pd.read_csv(WORK / "macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
tree = np.load(WORK / "macro_fd_v55b_phylo.npz")
C_all = pd.DataFrame(tree["cov"], index=tree["names"], columns=tree["names"])

TRAITS = ["log_AR", "log_WL", "log_PF", "log_duration", "log_band"]
WING, CALL = ["log_AR", "log_WL"], ["log_PF", "log_duration", "log_band"]

sp = (pred.groupby(["species", "genus", "family"], as_index=False)
      .agg(**{t: (t, "first") for t in TRAITS + ["log_BM"]}, rh98=("log1p_RH98", "mean"),
           pavd=("bottom_half_PAVD", "mean"), n_regions=("region", "nunique")))
g = sp.apply(lambda r: assign(r.species, r.genus), axis=1, result_type="expand")
sp[["guild", "level", "uncertain"]] = g
assert sp.species.isin(C_all.index).all()
# trait constancy across regions
for t in TRAITS + ["log_BM"]:
    assert (pred.groupby("species")[t].nunique() == 1).all(), t


def pgls(df, formula_cols, y, lam=None):
    """GLS with Pagel's lambda on a unit-diagonal correlation matrix. Returns dict."""
    C = C_all.loc[df.species, df.species].to_numpy()
    X = np.column_stack([np.ones(len(df))] + [df[c].to_numpy(float) for c in formula_cols])
    Y = df[y].to_numpy(float)
    n, p = X.shape

    def nll(l):
        V = l * C + (1 - l) * np.eye(n)
        L = np.linalg.cholesky(V)
        Xs, Ys = np.linalg.solve(L, X), np.linalg.solve(L, Y)
        b = np.linalg.lstsq(Xs, Ys, rcond=None)[0]
        r = Ys - Xs @ b
        s2 = r @ r / n
        return 0.5 * (n * np.log(2 * np.pi * s2) + 2 * np.log(np.diag(L)).sum() + n), b, Xs, r, s2

    if lam is None:
        res = minimize_scalar(lambda l: nll(l)[0], bounds=(0, 1), method="bounded",
                              options={"xatol": 1e-4})
        lam = float(res.x)
        # check boundaries
        for edge in (0.0, 1.0 - 1e-9):
            if nll(edge)[0] < nll(lam)[0]:
                lam = edge
    val, b, Xs, r, s2 = nll(lam)
    cov_b = s2 * n / (n - p) * np.linalg.inv(Xs.T @ Xs)
    return dict(nll=val, aic=2 * val + 2 * (p + 2), beta=b, se=np.sqrt(np.diag(cov_b)),
                cov=cov_b, lam=lam, n=n, p=p, cols=["(Intercept)"] + list(formula_cols))


def dummies(df, col, levels):
    out = df.copy()
    for lv in levels[1:]:
        out[f"{col}_{lv}"] = (out[col] == lv).astype(float)
    return out, [f"{col}_{lv}" for lv in levels[1:]]


def lr(full, red):
    stat = 2 * (red["nll"] - full["nll"])
    return stat, stats.chi2.sf(stat, full["p"] - red["p"])


def contrast(fit, w):
    w = np.asarray(w, float)
    est = w @ fit["beta"]
    se = np.sqrt(w @ fit["cov"] @ w)
    return est, se


def run_T1_T2(df):
    out = {}
    d3, c3 = dummies(df.assign(L3=df.level), "L3", ["narrow", "edge", "open"])
    d4 = df.assign(L4=np.where(df.level == "narrow", df.guild, df.level))
    d4, c4 = dummies(d4, "L4", ["NG", "NF", "edge", "open"])
    for t in TRAITS:
        m0 = pgls(df, ["log_BM"], t)
        m3 = pgls(d3, ["log_BM"] + c3, t)
        m4 = pgls(d4, ["log_BM"] + c4, t)
        sd = df[t].std()
        # open - narrow (m3): coefficient of L3_open
        i_open = m3["cols"].index("L3_open")
        w = np.zeros(m3["p"]); w[i_open] = 1
        on, on_se = contrast(m3, w)
        # NF - NG (m4)
        i_nf = m4["cols"].index("L4_NF")
        w4 = np.zeros(m4["p"]); w4[i_nf] = 1
        nfng, nfng_se = contrast(m4, w4)
        lr3 = lr(m3, m0); lr4 = lr(m4, m3)
        out[t] = dict(n=m3["n"], lam3=m3["lam"],
                      open_minus_narrow=on, open_minus_narrow_se=on_se,
                      open_minus_narrow_pct=100 * np.expm1(on),
                      level_LR=lr3[0], level_p=lr3[1], dAIC_level=m0["aic"] - m3["aic"],
                      NF_minus_NG=nfng, NF_minus_NG_se=nfng_se, NF_minus_NG_pct=100 * np.expm1(nfng),
                      split_LR=lr4[0], split_p=lr4[1], dAIC_split=m3["aic"] - m4["aic"],
                      ratio_abs=abs(nfng) / abs(on) if on != 0 else np.nan,
                      open_minus_narrow_sd=on / sd, NF_minus_NG_sd=nfng / sd)
    return out


def blup_predict(train, test, cols, y, lam):
    fit = pgls(train, cols, y, lam=lam)
    Cfull = C_all.loc[list(train.species) + list(test.species), list(train.species) + list(test.species)].to_numpy()
    ntr = len(train)
    V = lam * Cfull + (1 - lam) * np.eye(len(Cfull))
    Xtr = np.column_stack([np.ones(ntr)] + [train[c] for c in cols])
    Xte = np.column_stack([np.ones(len(test))] + [test[c] for c in cols])
    r = train[y].to_numpy() - Xtr @ fit["beta"]
    return Xte @ fit["beta"] + V[ntr:, :ntr] @ np.linalg.solve(V[:ntr, :ntr], r)


def run_T3(df, label):
    d3, c3 = dummies(df.assign(L3=df.level), "L3", ["narrow", "edge", "open"])
    base = ["log_BM"] + c3
    models = {"B": base, "W": base + WING, "A": base + CALL, "AW": base + WING + CALL}
    res = {"n": len(d3), "genera": int(d3.genus.nunique())}
    for y in ["rh98", "pavd"]:
        fits = {k: pgls(d3, v, y) for k, v in models.items()}
        lam = fits["B"]["lam"]
        se = {k: [] for k in models}
        # genus-held-out, equal genus weight
        for gname, test in d3.groupby("genus"):
            train = d3[d3.genus != gname]
            for k, v in models.items():
                p = blup_predict(train, test, v, y, fits[k]["lam"])
                se[k].append(np.mean((test[y].to_numpy() - p) ** 2))
        mse = {k: float(np.mean(v)) for k, v in se.items()}
        perg = {k: np.array(v) for k, v in se.items()}
        res[y] = dict(
            AIC={k: f["aic"] for k, f in fits.items()}, lam={k: f["lam"] for k, f in fits.items()},
            MSE=mse,
            call_vs_wing_pct=100 * (1 - mse["A"] / mse["W"]),
            call_vs_base_pct=100 * (1 - mse["A"] / mse["B"]),
            wing_vs_base_pct=100 * (1 - mse["W"] / mse["B"]),
            call_added_to_wing_pct=100 * (1 - mse["AW"] / mse["W"]),
            wing_added_to_call_pct=100 * (1 - mse["AW"] / mse["A"]),
            genera_call_better_than_wing=int((perg["A"] < perg["W"]).sum()),
            genera_total=len(perg["A"]),
        )
        # genus bootstrap of call-vs-wing
        rng = np.random.default_rng(20261201)
        k = len(perg["A"]); boots = []
        for _ in range(4999):
            idx = rng.integers(0, k, k)
            boots.append(100 * (1 - perg["A"][idx].mean() / perg["W"][idx].mean()))
        res[y]["call_vs_wing_ci95"] = list(np.percentile(boots, [2.5, 97.5]))
    return res


def main():
    prim = sp[sp.level != "plant"].copy()
    results = {
        "sample": {
            "all_species": len(sp), "animal_eaters": len(prim),
            "guild_counts": prim.guild.value_counts().to_dict(),
            "uncertain": int(prim.uncertain.sum()),
            "families": prim.family.value_counts().to_dict(),
        },
        "T1T2_primary": run_T1_T2(prim),
        "T1T2_certain_only": run_T1_T2(prim[~prim.uncertain]),
        "T3_primary": run_T3(prim, "primary"),
        "T3_no_CF_families": run_T3(prim[~prim.family.isin(["rhinolophidae", "hipposideridae"])], "noCF"),
        "T3_certain_only": run_T3(prim[~prim.uncertain], "certain"),
    }
    (ROOT / "results.json").write_text(json.dumps(results, indent=1, default=float))
    sp.to_csv(ROOT / "species_guilds.csv", index=False)
    return results


if __name__ == "__main__":
    r = main()
    print(json.dumps(r["sample"], indent=1))
