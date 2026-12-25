"""Expand measured traits beyond sister-pair candidates using the original 915-species table."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from followup import BOTH, NEITHER, PARTIAL, coverage, same_strategy
from profiles import OUT, write
from validate_profiles import ConditionalTable, aggregate, evaluate, normal_grid, prepared, sample

DIGEST = "5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023"
KEYS = ["scenario","holdout","forest","condition","a","b"]
SINGLE = "call_interaction"
MODELS = ["BM",NEITHER,*PARTIAL,BOTH]
COMPARISONS = [(s,NEITHER) for s in PARTIAL+[BOTH]] + [(SINGLE,"BM"),(BOTH,"BM")]


def extract(raw_file, field):
    assert sha256(raw_file.read_bytes()).hexdigest() == DIGEST
    raw = pd.read_csv(raw_file,encoding="cp1252")
    raw["species"] = raw.Binomial2019.str.strip().str.lower().str.replace(" ","_",regex=False)
    assert len(raw)==915 and raw.species.is_unique
    cols = ["species","Binomial2019","aspect.ratio","aspect.ratio_ref","peak.f","peak.f_ref"]
    subset = pd.DataFrame({"species":sorted(field.species.unique())}).merge(raw[cols],on="species",how="left",validate="one_to_one")
    write(subset,"reported_traits.csv")


def diagnose_means(d, panel):
    left = d[d.model==NEITHER].set_index(KEYS)
    right = d[d.model==SINGLE].set_index(KEYS).loc[left.index]
    assert not left.index.has_duplicates and (left.observed_sign==right.observed_sign).all()
    counts = panel.set_index(["forest","condition","species"])
    rows = []
    nodes,weights = normal_grid()
    for key,r in left.iterrows():
        _,_,forest,condition,a,b = key
        x,y = counts.loc[(forest,condition,a)],counts.loc[(forest,condition,b)]
        tab = ConditionalTable(int(x.records),int(y.records),int(x.high+y.high),int(y.high))
        ca = right.loc[key]
        for model,mu,sd in [("swap_mean",ca.log_odds,r.sd),("swap_sd",r.log_odds,ca.sd)]:
            prob,loss,_ = tab.predict(mu,sd,nodes,weights)
            rev = prob[1-int(r.donor_sign)] if r.donor_sign else np.nan
            rows.append((*key,model,r.in_range,loss,rev,r.reversed,(rev-r.reversed)**2))
    return pd.DataFrame(rows,columns=KEYS+["model","in_range","rank_brier","p_reverse","reversed","reverse_brier"])


def main(raw_file):
    field,kernel = prepared()
    if raw_file:
        extract(raw_file,field)
    traits = pd.read_csv(OUT/"reported_traits.csv").set_index("species")
    old = pd.read_csv(OUT/"held_predictions.csv.gz")
    old = old[(old.scenario=="measured_traits") & (old.model=="BM") & (old.holdout=="one_forest")]
    original = set(old.a)|set(old.b)
    for col,src in [("log_AR","aspect.ratio"),("log_PF","peak.f")]:
        measured = np.log(field.species.map(traits[src].where(traits[src]>0)))
        reported = field[col].notna()
        assert np.allclose(measured[reported],field.loc[reported,col])
        field[col] = measured
    field = field.dropna(subset=["profile"]).assign(vegetation=lambda x:x.profile)
    all_preds, extra, diagnostic = [],[],[]
    for cutoff,cols,models,name in [(5,["log_AR","log_PF"],MODELS,"all_traits"),
                                   (10,["log_AR","log_PF"],MODELS,"all_traits_ten"),
                                   (5,["log_PF"],["BM",NEITHER,SINGLE],"all_frequency")]:
        panel = sample(field.dropna(subset=cols),cutoff)
        d = evaluate(panel,kernel,name,True,models=models,trait_columns=cols)
        all_preds.append(d)
        if name=="all_traits":
            new = d[~d.a.isin(original) | ~d.b.isin(original)].copy()
            new["scenario"] = "new_member"
            extra.append(new)
            same = same_strategy(d.reset_index(drop=True))
            extra.append(same.assign(scenario="all_traits_same_strategy"))
        if name=="all_frequency":
            diag = diagnose_means(d,panel)
            diagnostic = pd.concat([diag,d[d.model.isin([NEITHER,SINGLE])]],ignore_index=True)
    predictions = pd.concat(all_preds,ignore_index=True)
    write(predictions,"full_trait_predictions.csv.gz")
    scored = pd.concat([predictions,*extra],ignore_index=True)
    forests,contrasts = aggregate(scored,COMPARISONS)
    write(coverage(scored),"full_trait_coverage.csv")
    write(forests,"full_trait_forests.csv")
    write(contrasts,"full_trait_contrasts.csv")
    diag_sites,diag_scores = aggregate(diagnostic,[(s,NEITHER) for s in ["swap_mean","swap_sd",SINGLE]])
    write(diag_sites,"frequency_diagnostic_forests.csv")
    write(diag_scores,"frequency_diagnostic_contrasts.csv")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--source",type=Path,help="Optional original Dryad CSV to regenerate the reported measurements")
    with threadpool_limits(limits=1):
        main(parser.parse_args().source)
