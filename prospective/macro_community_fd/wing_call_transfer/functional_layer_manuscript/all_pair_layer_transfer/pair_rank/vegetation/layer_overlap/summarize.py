"""Aggregate at the forest level, keeping biological and survey-design endpoints distinct."""
import numpy as np
import pandas as pd

from overlap import OUT, CALL, CONTROL, WING, write
from followup import DIET
from profiles import BASE

MEASURES = ["crps","abs_error","direction_brier","covered90","width90","observed","pred_mean","latent_mean",
            "squared_observed","squared_pred","squared_error"]
MODELS = [(CALL,CONTROL),(CALL,"BM"),(WING,CONTROL),(CONTROL,"BM")]


def scopes(g,all_scopes):
    yield "all",g
    if not all_scopes:
        return
    lookup = pd.read_csv(BASE.parent/"global_strategy_layers/observed_species_strategy.csv").set_index("species")
    a,b = [lookup[DIET].reindex(g[name]).reset_index(drop=True) for name in ["a","b"]]
    same = (a.notna() & b.notna() & a.eq(b)).all(axis=1).to_numpy()
    yield "same_strategy",g[same]
    yield "same_genus",g[g.a.str.split("_").str[0]==g.b.str.split("_").str[0]]
    if g.target.iat[0]=="level":
        yield "equal_effort",g[g.equal_net_effort]


def forest_mean(d):
    pairs = d.groupby(["s1","s2","a","b","model"])[MEASURES].mean().reset_index()
    edges = pairs.groupby(["s1","s2","model"])[MEASURES].mean().reset_index()
    ends = pd.concat([edges.rename(columns={col:"forest"})[["forest","model",*MEASURES]] for col in ["s1","s2"]])
    sites = ends.groupby(["forest","model"])[MEASURES].mean().reset_index()
    return pairs,sites


def summarize(d,all_scopes=True,comparisons=MODELS):
    scores,forests,coverage,averages = [],[],[],[]
    for (cutoff,target,split),group in d.groupby(["cutoff","target","holdout"]):
        for scope,g in scopes(group,all_scopes and cutoff==5):
            if g.empty:
                continue
            info = dict(cutoff=cutoff,target=target,holdout=split,scope=scope)
            pairs,sites = forest_mean(g)
            forests.append(sites.assign(**info))
            sample = pairs[pairs.model==CALL]
            coverage.append(dict(**info,forests=sites.forest.nunique(),site_combinations=len(sample[["s1","s2"]].drop_duplicates()),
                                 species=len(set(sample.a)|set(sample.b)),dyads=len(sample[["a","b"]].drop_duplicates()),
                                 dyad_site_combinations=len(sample),tables=(g.model==CALL).sum()))
            for m,sub in sites.groupby("model"):
                averages.append(dict(**info,model=m,**sub[MEASURES].mean().to_dict()))
            for metric in ["crps","abs_error","direction_brier","squared_error"]:
                table = sites.pivot(index="forest",columns="model",values=metric)
                for model,other in comparisons:
                    if model not in table or other not in table:
                        continue
                    both = table[[model,other]].dropna()
                    if both.empty:
                        continue
                    gain = both[other]-both[model]
                    scores.append(dict(**info,metric=metric,model=model,baseline=other,model_loss=both[model].mean(),
                                       baseline_loss=both[other].mean(),gain=gain.mean(),improved=int((gain>1e-12).sum()),
                                       forests=len(gain)))
    return pd.DataFrame(scores),pd.concat(forests),pd.DataFrame(coverage),pd.DataFrame(averages)


def load_predictions(name):
    d = pd.read_csv(OUT/name)
    return d.assign(width90=d.high90-d.low90,squared_error=(d.squared_pred-d.squared_observed)**2)


if __name__=="__main__":
    for suffix,infile in [("","predictions.csv.gz"),("precision_","precision_predictions.csv.gz")]:
        if not (OUT/infile).is_file():
            continue
        tables = summarize(load_predictions(infile),all_scopes=not suffix)
        for filename,data in zip(["scores","forest_scores","coverage","calibration"],tables):
            if not suffix or filename=="scores":
                write(data,suffix+filename+".csv")
