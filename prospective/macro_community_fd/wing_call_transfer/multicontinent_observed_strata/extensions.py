"""Post-design extensions: regional call references and effort-adjusted capture prediction."""
import numpy as np
import pandas as pd
from scipy.special import expit

from score import ROOT, MASS, WING, DIET, ALL, MODELS, cov, predict, read_records


def acoustic_transfer():
    data = read_records().query("method == 'acoustic'").copy()
    regional = pd.read_csv(ROOT / "regional_calls.csv").set_index("species")
    regional["Band"] = regional.high_khz - regional.low_khz
    for col in ["PF", "duration", "Band"]:
        replace = data.species.map(np.log(regional[col]))
        data[col] = replace.fillna(data[col])
    results = []
    for cutoff in [5, 10]:
        d = data[(data.upper + data.lower >= cutoff) | data.unit.eq("calls_per_night")]
        d = d.dropna(subset=ALL + ["tip"])
        for continent, held in d.groupby("continent"):
            test = held[held.groupby("panel").species.transform("size") >= 3]
            other = d[(d.continent != continent) & ~d.species.isin(held.species)]
            train = other[other.groupby("panel").species.transform("size") >= 2]
            if test.empty or train.species.nunique() < 3:
                continue
            for model, cols in MODELS.items():
                fit = test.assign(error=predict(train, test, cols) - test.log_ratio)
                # One panel per study and one study per landscape in the scored acoustic subset.
                panel = fit.groupby(["landscape","study","panel"]).error.var() * 2
                mse = panel.groupby(level=[0,1]).mean().groupby(level=0).mean().mean()
                results.append((cutoff,continent,test.species.nunique(),train.species.nunique(),model,mse))
    pd.DataFrame(results,columns=["threshold","continent","test_species","train_species","model","pair_mse"]).to_csv(
        ROOT / "regional_call_scores.csv",index=False,float_format="%.10g")


def capture_fit(train, test, cols, height_term):
    # Fractional binomial loss balances forests, then species in each forest.
    unique = train.drop_duplicates("species")[cols]
    center, scale = unique.mean(), unique.std(ddof=0).replace(0,1)
    forest_h = train.drop_duplicates("study").canopy_height_m
    def make_features(d):
        z = (d[cols] - center) / scale
        values = [np.ones((len(d),1)), z.to_numpy()]
        if height_term:
            h = (d.canopy_height_m - forest_h.mean()) / forest_h.std(ddof=0)
            values.append(h.to_numpy()[:,None])
            if height_term == "interaction":
                values.append(z[["AR","WL_N_m2"]].mul(h,axis=0).to_numpy())
        return np.column_stack(values)
    x, xnew = make_features(train), make_features(test)
    ids = sorted(train.tip.unique().astype(int))
    chol = np.linalg.cholesky(cov[np.ix_(ids,ids)])
    def phylo_basis(d):
        cross = cov[np.ix_(d.tip.to_numpy(int),ids)]
        return np.linalg.solve(chol,cross.T).T
    sites = pd.get_dummies(train.study,dtype=float).to_numpy()
    x = np.column_stack([x,phylo_basis(train),sites])
    xnew = np.column_stack([xnew,phylo_basis(test),np.zeros((len(test),sites.shape[1]))])
    y = train.upper / (train.upper + train.lower)
    weights = len(train) / (train.study.nunique() * train.groupby("study").species.transform("size"))
    w, y = weights.to_numpy(), y.to_numpy()
    off = np.log(train.upper_effort / train.lower_effort).to_numpy()
    penalty = np.ones(x.shape[1]); penalty[0] = 0
    beta = np.zeros(x.shape[1])
    def loss(b):
        eta = off + x @ b
        return np.sum(w * (np.logaddexp(0, eta) - y * eta)) + np.sum(penalty*b*b) / 2
    for _ in range(100):
        mu = expit(off + x @ beta)
        gradient = x.T @ (w*(mu-y)) + penalty*beta
        if abs(gradient).max() < 1e-8:
            break
        hessian = x.T @ ((w*mu*(1-mu))[:,None] * x) + np.diag(penalty)
        delta = np.linalg.solve(hessian, gradient)
        step = 1.0
        while loss(beta-step*delta) > loss(beta) + 1e-12:
            step *= 0.5
            assert step > 1e-10
        beta -= step*delta
    else:
        raise ValueError("capture fit did not converge")
    return xnew @ beta


def capture_transfer():
    meta = pd.read_csv(ROOT / "forest_effort.csv")
    data = read_records().merge(meta,on="study",validate="many_to_one")
    regional = pd.read_csv(ROOT / "regional_wings.csv").set_index("species")
    records = []
    for roster in ["global", "regional_PH_wing"]:
        frame = data.copy()
        if roster == "regional_PH_wing":
            for col in WING:
                replace = frame.species.map(np.log(regional[col]))
                frame[col] = replace.fillna(frame[col])
        for cutoff in [5,10]:
            d = frame[frame.upper + frame.lower >= cutoff].dropna(subset=DIET+["tip"])
            for continent, held in d.groupby("continent"):
                test = held[held.groupby("study").species.transform("size") >= 3]
                other = d[(d.continent != continent) & ~d.species.isin(held.species)]
                train = other[other.groupby("study").species.transform("size") >= 2]
                if test.empty or train.study.nunique() < 2 or train.canopy_height_m.nunique() < 2:
                    continue
                assert set(train.species).isdisjoint(test.species)
                for model,cols,height_term in [("base",MASS,None),("wing_diet",DIET,None),
                                               ("add_height",DIET,"additive"),("wing_diet_height",DIET,"interaction")]:
                    pred = capture_fit(train,test,cols,height_term)
                    offset = np.log(test.upper_effort / test.lower_effort)
                    eta = pred + offset
                    ll = np.logaddexp(0, eta) - (test.upper/(test.upper+test.lower))*eta
                    for row,r,p,score in zip(test.itertuples(),pred,expit(eta),ll):
                        records.append((cutoff,roster,continent,row.study,row.species,model,
                                        train.species.nunique(),expit(r),p,score))
    cols = ["threshold","roster","continent","study","species","model","train_species",
            "upper_share_equal_effort","upper_share_survey_effort","log_loss"]
    results = pd.DataFrame(records,columns=cols)
    results.to_csv(ROOT / "capture_predictions.csv",index=False,float_format="%.10g")
    group = ["threshold","roster","continent","model"]
    scores = results.groupby(group + ["study"]).log_loss.mean().groupby(level=group).mean().unstack()
    scores.to_csv(ROOT / "capture_scores.csv",float_format="%.10g")


if __name__ == "__main__":
    acoustic_transfer()
    capture_transfer()
