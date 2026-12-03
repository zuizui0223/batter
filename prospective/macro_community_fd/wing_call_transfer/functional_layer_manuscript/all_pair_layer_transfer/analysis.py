"""Held-forest conditional identity scores across the full dated-tree roster."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, cho_factor, cho_solve, helmert
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
SCENARIOS = {"primary":(5,False), "ten_records":(10,False), "with_Pedras":(5,True)}
MODELS = ("BM", "BM_tip", "donor")
KEY = ["method","a","b"]
SEED = 442903
N_SIM = 4999


def save(df, name):
    options = {"compression":{"method":"gzip", "mtime":0}} if name.endswith(".gz") else {}
    df.to_csv(HERE/name, index=False, float_format="%.11g", lineterminator="\n", **options)


def fit(panel, K, alternative=False):
    """Gaussian REML on within-panel contrasts; repeat conditions share a forest-species term."""
    tips = panel.tip.to_numpy()
    site_species = pd.factorize(pd.MultiIndex.from_frame(panel[["forest","species"]]))[0]
    same_site_tip = (site_species[:,None] == site_species)
    kernels = [K[np.ix_(tips,tips)], same_site_tip.astype(float)]
    if alternative:
        kernels.append((tips[:,None] == tips).astype(float))
    sizes = panel.groupby(["forest","condition"], sort=False).size()
    T = block_diag(*(helmert(int(n)) for n in sizes))
    labels = pd.get_dummies(panel.forest+"@"+panel.condition, dtype=float).to_numpy()
    assert np.allclose(T@labels, 0)
    y = T@panel.y.to_numpy()
    base = (T*panel.v.to_numpy()) @ T.T
    components = np.stack([T@k@T.T for k in kernels])
    eye = np.eye(len(y))
    def objective(theta):
        C = base + np.einsum("i,ijk->jk", theta, components)
        L = cho_factor(C, lower=True)
        alpha = cho_solve(L, y)
        score = (2*np.log(np.diag(L[0])).sum() + y@alpha)/2
        grad = cho_solve(L, eye) - np.outer(alpha, alpha)
        return score, np.einsum("ij,kij->k", grad, components)/2
    solution = minimize(objective, np.ones(len(kernels)), jac=True, method="L-BFGS-B",
                        bounds=[(0,None)]*len(kernels), options={"ftol":1e-11,"maxiter":200})
    assert solution.success, solution.message
    theta = solution.x
    L = cho_factor(base+np.einsum("i,ijk->jk",theta,components),lower=True)
    dual = T.T@cho_solve(L,y)
    population = theta[0]*K[:,tips]
    if alternative:
        population += theta[2]*(np.arange(len(K))[:,None] == tips)
    return population@dual, theta


def counted(panel):
    panel = panel.sort_values(["forest","condition","species"]).copy().reset_index(drop=True)
    eff = np.minimum(panel.records,30)
    high = eff*panel.high/panel.records + .5
    low = eff*panel.low/panel.records + .5
    panel["y"] = np.log(high/low/panel.effort_ratio)
    panel["v"] = 1/high + 1/low
    return panel


def set_pairs(panel, ages):
    out = []
    for (forest,condition), group in panel.groupby(["forest","condition"],sort=False):
        for i,j in combinations(group.index,2):
            a,b = panel.iloc[i],panel.iloc[j]
            na,nb = int(a.records),int(b.records)
            h = int(a.high+b.high)
            out.append((forest,condition,a.species,b.species,i,j,
                        ages[a.tip,b.tip],na,nb,h,int(b.high),max(0,h-na)<min(h,nb)))
    return pd.DataFrame(out, columns=["forest","condition","a","b","i","j","age_ma","n_a","n_b",
                                      "upper","upper_b","informative"])


def table_gains(r, predictions):
    # Log probability ratio to central Fisher distribution, conditional on both margins.
    # Center integer support on the observation so observed*theta cancels analytically.
    h = r.upper
    x = np.arange(max(0,h-r.n_a),min(r.n_b,h)+1,dtype=float)
    combinatorial = (-gammaln(x+1)-gammaln(r.n_b-x+1)
                     -gammaln(h-x+1)-gammaln(r.n_a-h+x+1))
    base = logsumexp(combinatorial)
    return [base-logsumexp(combinatorial+(x-r.upper_b)*d) if np.isfinite(d) else np.nan
            for d in predictions]


def donor_folds(pairs):
    by_pair = pairs.groupby(["a","b"],sort=False)
    for _,g in by_pair:
        pools = {f:rows.index.to_numpy() for f,rows in g.groupby("forest")}
        for forest,targets in pools.items():
            donors = [indices for name,indices in pools.items() if name!=forest]
            if donors:
                indices = np.concatenate(donors)
                weights = np.concatenate([np.full(len(sub),1/len(sub)/len(donors)) for sub in donors])
                yield targets, indices, weights, len(donors)


def compare(panel, K, ages, scenario, method):
    pairs = set_pairs(panel, ages)
    folds = list(donor_folds(pairs))
    y = panel.y.to_numpy()
    i,j = pairs.i.to_numpy(),pairs.j.to_numpy()
    gaps = y[j]-y[i]
    pairs["observed_gap"] = gaps
    pairs["delta_donor"] = np.nan
    pairs["donor_forests"] = 0
    for targets, indices, weights, n in folds:
        pairs.loc[targets,"delta_donor"] = weights@gaps[indices]
        pairs.loc[targets,"donor_forests"] = n
    fits = []
    for forest,g in pairs.groupby("forest"):
        train = panel[panel.forest!=forest]
        for name in MODELS[:2]:
            estimates,theta = fit(train,K,name=="BM_tip")
            ti = panel.tip.to_numpy()
            pairs.loc[g.index,"delta_"+name] = estimates[ti[g.j]]-estimates[ti[g.i]]
            fits.append(dict(scenario=scenario,method=method,forest=forest,model=name,train_sites=train.forest.nunique(),
                             train_species=train.species.nunique(),bm_variance=theta[0],
                             forest_species_variance=theta[1],species_extra_variance=theta[2] if len(theta)>2 else 0))
        known = set(train.species)
        pairs.loc[g.index,"known_species"] = g.a.isin(known).astype(int)+g.b.isin(known).astype(int)
    scores = np.array([table_gains(r,[getattr(r,"delta_"+n) for n in MODELS]) for r in pairs.itertuples()])
    for k,model in enumerate(MODELS):
        pairs["gain_"+model] = scores[:,k]
        pairs["per_record_"+model] = scores[:,k]/(pairs.n_a+pairs.n_b)
    null = rank_null(panel,pairs,folds,K,method) if scenario=="primary" else []
    return pairs.drop(columns=["i","j"]).assign(scenario=scenario,method=method),fits,null


def rank_score(v,p):
    return np.where((np.abs(v)<1e-10)|(np.abs(p)<1e-10),.5,(v*p)>0)


def rank_null(panel,pairs,folds,K,method):
    # A single draw per species + per forest×species is reused in every overlapping dyad.
    rng = np.random.default_rng(SEED+(method=="capture"))
    _,theta = fit(panel,K)
    tips = panel.tip.to_numpy()
    groups = pd.factorize(pd.MultiIndex.from_frame(panel[["forest","species"]]))[0]
    species_term = np.linalg.cholesky(K + np.eye(len(K))*1e-10) @ rng.standard_normal((len(K),N_SIM))
    residual = rng.standard_normal((groups.max()+1,N_SIM))
    draws = (np.sqrt(theta[0])*species_term[tips] + np.sqrt(theta[1])*residual[groups]
             + np.sqrt(panel.v.to_numpy()[:,None])*rng.standard_normal((len(panel),N_SIM)))
    # Within-panel odds differences cancel the forest- and treatment-specific intercept.
    observed = pairs.observed_gap.to_numpy()
    on = pairs.donor_forests.gt(0)
    # Rank is defined for every repeated pair, including recording ties; fixed-margin score separately flags uninformative tables.
    repeat = pairs[on]
    per_condition = repeat.groupby(["forest","a","b"]).forest.transform("size")
    site_pairs = repeat.drop_duplicates(["forest","a","b"]).groupby("forest").size()
    weight = np.zeros(len(pairs))
    weight[on] = 1/(per_condition*repeat.forest.map(site_pairs)*len(site_pairs))
    assert np.isclose(weight.sum(),1.)
    obs = weight[on] @ rank_score(observed[on],repeat.delta_donor.to_numpy())
    results = []
    for batch in np.array_split(draws,50,axis=1):
        gap = batch[pairs.j]-batch[pairs.i]
        total = np.zeros(batch.shape[1])
        for target,idx,w,_ in folds:
            total += weight[target] @ rank_score(gap[target],w@gap[idx])
        results.extend(total)
    sim = np.array(results)
    return [dict(method=method,forests=len(site_pairs),pairs=len(repeat.drop_duplicates(["a","b"])),
                 predicted_rank_accuracy=obs,bm_mean=sim.mean(),lo95=np.quantile(sim,.025),hi95=np.quantile(sim,.975),
                 p_greater=(1+(sim>=obs).sum())/(N_SIM+1),draws=N_SIM,bm_variance=theta[0],local_variance=theta[1])]


def summaries(data):
    forest_rows,pair_rows = [],[]
    for (scenario,method),group in data[data.informative].groupby(["scenario","method"]):
        key = dict(scenario=scenario,method=method)
        for support,rows in [("all",group),("repeat",group[group.donor_forests>0]),
                             ("novel_species",group[group.known_species<2]),
                             ("climate_D_ge_0.8",group[group.climate_D>=.8]),
                             ("sisters",group[group.strict_sister])]:
            if rows.empty:
                continue
            for forest,site in rows.groupby("forest"):
                means = site.groupby(["a","b"])[["per_record_"+m for m in MODELS]].mean()
                record = dict(**key,support=support,forest=forest,informative_pairs=len(means),
                              species=len(set(site.a)|set(site.b)))
                for m in MODELS:
                    # Direct observed-pair forecast requires the repeat panel for matched scores.
                    record[m] = means["per_record_"+m].mean() if support=="repeat" or m!="donor" else np.nan
                forest_rows.append(record)
        for (a,b),g in group.groupby(["a","b"]):
            vals = g.groupby("forest")[["per_record_"+m for m in MODELS]].mean()
            pair_rows.append(dict(**key,a=a,b=b,eligible_forests=len(vals),forests="|".join(vals.index),
                                  climate_D=g.climate_D.iloc[0],age_ma=g.age_ma.iloc[0],strict_sister=g.strict_sister.iloc[0],
                                  BM=vals.per_record_BM.mean(),BM_positive=(vals.per_record_BM>1e-12).sum(),
                                  BM_tip=vals.per_record_BM_tip.mean(),BM_tip_positive=(vals.per_record_BM_tip>1e-12).sum(),
                                  donor=vals.per_record_donor.mean(),donor_forests=vals.per_record_donor.notna().sum(),
                                  donor_positive=(vals.per_record_donor>1e-12).sum()))
    forest = pd.DataFrame(forest_rows)
    save(forest,"forest_scores.csv")
    save(pd.DataFrame(pair_rows),"pair_scores.csv.gz")
    brief = forest.groupby(["scenario","method","support"])[list(MODELS)].mean().reset_index()
    save(brief,"summary.csv")


def main():
    data = pd.read_csv(HERE/"field_inventory.csv")
    with np.load(HERE/"node_ages.npz") as raw:
        ages = raw["ages_ma"]
        tips = list(raw["names"])
    K = (1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    assert np.linalg.eigvalsh(K).min()>0 and np.allclose(np.diag(K),1)
    data["tip"] = data.species.map({s:i for i,s in enumerate(tips)})
    scores, fits, nulls = [],[],[]
    for scenario,(minimum,with_pedras) in SCENARIOS.items():
        subset = data[data.records.ge(minimum)&data.tip.notna() & (with_pedras | data.forest.ne("PedrasGrandes"))].copy()
        subset["tip"] = subset.tip.astype(int)
        for method,panel in subset.groupby("method"):
            if scenario=="with_Pedras" and method=="acoustic":
                continue
            panel = panel[panel.groupby(["forest","condition"]).forest.transform("size")>=2]
            p, f, n = compare(counted(panel),K,ages.mean(axis=0),scenario,method)
            scores.append(p)
            fits.extend(f)
            nulls.extend(n)
    df = pd.concat(scores,ignore_index=True)
    pairs = pd.read_csv(HERE.parent.parent/"sister_species_layers/sisters.csv")
    sisters = {tuple(sorted(r)) for r in pairs[["a","b"]].to_numpy()}
    df["strict_sister"] = [(a,b) in sisters for a,b in zip(df.a,df.b)]
    df = df.merge(pd.read_csv(HERE/"horizontal.csv"),how="left",on=["a","b"],validate="many_to_one")
    save(df,"predictions.csv.gz")
    save(pd.DataFrame(fits),"variance_fits.csv")
    save(pd.DataFrame(nulls),"rank_null.csv")
    summaries(df)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
