"""Compare fitted variance and a training-only empirical benchmark on identical held records."""
import numpy as np
import pandas as pd

from overlap import CALL, CONTROL, EXTERNAL, OUT, write
from summarize import load_predictions, summarize


def weights(g):
    id_cols = ["s1","s2","a","b"]
    pairs = g[id_cols].drop_duplicates()
    edge = pairs[["s1","s2"]].drop_duplicates()
    degree = pd.concat([edge.s1,edge.s2]).value_counts()
    keys = pd.MultiIndex.from_frame(g[id_cols])
    ekeys = pd.MultiIndex.from_frame(g[["s1","s2"]])
    n_conditions = g.groupby(id_cols).size().reindex(keys).to_numpy()
    n_dyads = pairs.groupby(["s1","s2"]).size().reindex(ekeys).to_numpy()
    w = (1/g.s1.map(degree).to_numpy()+1/g.s2.map(degree).to_numpy())/len(degree)/n_conditions/n_dyads
    assert np.isclose(w.sum(),1)
    return w


def empirical(archived):
    base = archived[archived.model==CALL].copy()
    rows = []
    for (cutoff,target,split),held in base.groupby(["cutoff","target","holdout"]):
        donors = base[(base.cutoff==cutoff)&(base.target==target)&(base.holdout=="individual")]
        for (s1,s2),test in held.groupby(["s1","s2"]):
            exclude = EXTERNAL if split=="five_together" else {s1,s2}
            g = donors[~donors.s1.isin(exclude)&~donors.s2.isin(exclude)]
            x,w = g.observed.to_numpy(),weights(g)
            if target=="change":
                x,w = np.r_[x,-x],np.r_[w/2,w/2]
            idx = np.argsort(x)
            x,w = x[idx],w[idx]
            cw = np.r_[0.,w.cumsum()]
            wx = np.r_[0.,np.cumsum(x*w)]
            half_pair_distance = (w*x)@(2*cw[1:]-w-1)
            vals = test.observed.to_numpy()
            pos = np.searchsorted(x,vals,side="right")
            mean = w@x
            e_abs = (2*cw[pos]-1)*vals+mean-2*wx[pos]
            low,high = x[np.searchsorted(cw[1:],[.05,.95])]
            result = test.assign(model="empirical",latent_mean=np.nan,pred_mean=mean,crps=e_abs-half_pair_distance,
                                 abs_error=abs(vals-mean),low90=low,high90=high,width90=high-low,
                                 covered90=((vals>=low-1e-12)&(vals<=high+1e-12)).astype(float),
                                 squared_pred=np.nan,squared_error=np.nan)
            if target=="change":
                bands = (x>1e-12).astype(int)-(x< -1e-12).astype(int)
                p = np.bincount(bands+1,weights=w,minlength=3)
                category = (vals>1e-12).astype(int)-(vals< -1e-12).astype(int)
                result["p_decrease"],result["p_tie"],result["p_increase"] = p
                result["direction_brier"] = ((np.eye(3)[category+1]-p)**2).sum(axis=1)
            rows.append(result)
    return pd.concat(rows,ignore_index=True)


def main():
    original = load_predictions("predictions.csv.gz")
    fitted = load_predictions("fitted_predictions.csv.gz")
    bench = empirical(original)
    comparisons = [(x+"_fitted",x) for x in ["BM",CONTROL,CALL]]+[
        (CALL+"_fitted",CONTROL+"_fitted"),(CALL+"_fitted","BM_fitted"),
        (CALL+"_fitted","empirical"),(CALL,"empirical"),("BM","empirical")]
    scores,sites,_,means = summarize(pd.concat([original,fitted,bench]),comparisons=comparisons)
    write(scores,"calibration_scores.csv")
    write(means,"calibrated_means.csv")
    write(sites,"calibrated_forests.csv")


if __name__=="__main__":
    main()
