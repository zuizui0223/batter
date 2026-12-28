"""Assess sparse counts and compare observed raw and continuity-adjusted species pairs."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
pairs=pd.read_csv(HERE/"resource_pairs.csv")
summary=[];species=[]
for (cutoff,beta,model),group in pairs.groupby(["cutoff","beta","scenario"]):
    for minimum in [1,5,10]:
        sample=group[group.min_records>=minimum]
        for observation in ["obs_gap","raw_gap"]:
            diff=sample[observation]-sample.pred_gap
            byplot=diff.abs().groupby(sample["plot"]).mean()
            summary.append(dict(cutoff=cutoff,beta=beta,scenario=model,min_each=minimum,observation=observation,
                pair_plots=len(byplot),pair_rows=len(sample),gap_mae=byplot.mean()))
            for (a,b),g in sample.groupby(["species_a","species_b"]):
                observed=np.sign(g[observation]);predicted=np.sign(g.pred_gap)
                species.append(dict(cutoff=cutoff,beta=beta,scenario=model,min_each=minimum,observation=observation,
                  species_a=a,species_b=b,plots=len(g),observed_ties=(observed==0).sum(),
                  correct=((observed==predicted)&(observed!=0)).sum(),predicted_ties=(predicted==0).sum()))
pd.DataFrame(summary).to_csv(HERE/"pair_count_sensitivity.csv",index=False,float_format="%.10g")
pd.DataFrame(species).to_csv(HERE/"pair_order_checks.csv",index=False)
