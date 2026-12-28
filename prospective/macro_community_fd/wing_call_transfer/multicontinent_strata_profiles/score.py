"""Three-stratum predictions with a fixed Brownian phylogenetic penalty."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.optimize import minimize
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parent
LAYERS = ["ground", "subcanopy", "canopy"]
# Relative effort only. Bavarian recorders were deployed simultaneously for equal nominal times.
EFFORT = {"Amana": [4175, 4506, 4649], "Bavarian": [1, 1, 1]}
MASS = ["mass_g_physical"]
WING = MASS + ["AR", "WL_N_m2"]
DIET = WING + ["dphy_plant", "dphy_invertebrate"]
CALL = DIET + ["PF", "duration", "Band"]
MODELS = {"base": MASS, "wing": WING, "wing_diet": DIET, "wing_diet_call": CALL}
BASIS = helmert(3)  # Two orthonormal contrasts, invariant to the reference category.


def offsets(frame):
    return np.log(np.array([EFFORT[k] for k in frame.forest]))


def predict(train, test, features, kernel, test_log_effort=None):
    mu, sd = train[features].mean(), train[features].std(ddof=0).replace(0, 1)
    tips = train.tip.to_numpy(int)
    chol = np.linalg.cholesky(kernel[np.ix_(tips, tips)])

    def design(d):
        relatedness = kernel[np.ix_(d.tip.to_numpy(int), tips)]
        phylo = np.linalg.solve(chol, relatedness.T).T
        return np.column_stack([np.ones(len(d)), (d[features] - mu) / sd, phylo])

    x = design(train)
    raw = train[LAYERS].to_numpy()
    freq = raw / raw.sum(axis=1, keepdims=True)
    effort = offsets(train)

    def loss(flat):
        beta = flat.reshape(x.shape[1], 2)
        eta = x @ beta @ BASIS + effort
        lp = eta - logsumexp(eta, axis=1, keepdims=True)
        grad = x.T @ (np.exp(lp)-freq) @ BASIS.T
        grad[1:] += beta[1:]
        return -np.sum(freq*lp) + np.sum(beta[1:]**2)/2, grad.ravel()

    opt = minimize(loss, np.zeros(x.shape[1]*2), jac=True, method="L-BFGS-B",
                   options={"ftol":1e-15,"gtol":1e-9,"maxiter":1500,"maxls":50})
    assert opt.success and abs(opt.jac).max() < 1e-6, opt.message
    if test_log_effort is None:
        test_log_effort = offsets(test)
    eta = design(test) @ opt.x.reshape(x.shape[1], 2) @ BASIS + test_log_effort
    return eta - logsumexp(eta, axis=1, keepdims=True)


def clr(matrix):
    logm = np.log(matrix)
    return logm - logm.mean(axis=1, keepdims=True)


def evaluate(test, lp):
    counts = test[LAYERS].to_numpy()
    obs = counts / counts.sum(axis=1, keepdims=True)
    losses = -(obs*lp).sum(axis=1)
    # Within-forest differences of observed and predicted relative layer use for species pairs.
    error = clr(counts + .5) - (lp - lp.mean(axis=1,keepdims=True))
    direct = np.mean([np.mean((error[i]-error[j])**2) for i,j in combinations(range(len(test)),2)])
    assert np.isclose(direct, 2*np.var(error,axis=0,ddof=1).mean())
    return losses, direct


def model_data(regional):
    data = pd.read_csv(ROOT / "profiles.csv").merge(pd.read_csv(ROOT / "traits.csv"),
                                                   on="species", validate="one_to_one")
    tree = np.load(ROOT / "phylogeny.npz")
    data["tip"] = data.species.map(dict(zip(tree["names"],range(len(tree["names"])))))
    models = MODELS
    rosters = [("wing_diet",DIET),("with_call",CALL)]
    if regional:
        ref = pd.read_csv(ROOT/"regional_aspect.csv").set_index("species")
        for col in ["AR","mass_g_physical"]:
            replacement = data.species.map(ref[col]).where(data.forest.eq("Amana"))
            data[col] = replacement.fillna(data[col])
        ar = MASS + ["AR"]
        ar_diet = ar + ["dphy_plant","dphy_invertebrate"]
        ar_call = ar_diet + ["PF","duration","Band"]
        models = {"base":MASS,"aspect":ar,"aspect_diet":ar_diet,"aspect_diet_call":ar_call}
        rosters = [("aspect_diet",ar_diet),("with_call",ar_call)]
    for col in WING + ["PF","duration","Band"]:
        assert data[col].dropna().gt(0).all()
        data[col] = np.log(data[col])
    return data, models, rosters, tree["cov"]


def run(regional=False):
    data, models, rosters, kernel = model_data(regional)
    results, predictions, coverage, selection = [], [], [], []
    for cutoff in (5,10):
        eligible = data[data[LAYERS].sum(axis=1) >= cutoff]
        for roster, required in rosters:
            complete = eligible.dropna(subset=required+["tip"])
            for held in EFFORT:
                test = complete[complete.forest.eq(held)]
                train = complete[complete.forest.ne(held) & ~complete.species.isin(test.species)]
                assert set(train.species).isdisjoint(test.species)
                key = dict(threshold=cutoff,roster=roster,held_forest=held)
                coverage.append(dict(**key,available=len(eligible[eligible.forest.eq(held)]),train=len(train),test=len(test)))
                local = eligible[eligible.forest.eq(held)].copy()
                rates = local[LAYERS].to_numpy() / np.exp(offsets(local))
                peak = rates == rates.max(axis=1,keepdims=True)
                for row, peaks in zip(local.itertuples(), peak):
                    peak_name = LAYERS[np.argmax(peaks)] if peaks.sum()==1 else "tie"
                    selection.append(dict(**key,species=row.species,matched=row.species in set(test.species),
                                          observed_peak_rate_layer=peak_name))
                if min(len(train),len(test))<3:
                    continue
                for model, cols in models.items():
                    if not set(cols).issubset(required):
                        continue
                    lp = predict(train,test,cols,kernel)
                    assert np.allclose(np.exp(lp).sum(axis=1),1)
                    losses, pair_mse = evaluate(test,lp)
                    results.append(dict(**key,model=model,train=len(train),test=len(test),
                                        log_loss=losses.mean(),species_pair_clr_mse=pair_mse))
                    for species, probs, loss in zip(test.species, np.exp(lp), losses):
                        predictions.append(dict(**key,model=model,species=species,log_loss=loss,
                                                **dict(zip(LAYERS,probs))))
    for filename, rows in [("scores.csv",results),("predictions.csv",predictions),("coverage.csv",coverage),
                           ("peak_layer_coverage.csv",selection)]:
        prefix = "regional_" if regional else ""
        pd.DataFrame(rows).to_csv(ROOT/(prefix+filename),index=False,float_format="%.10g")


if __name__ == "__main__":
    run()
    run(regional=True)
