"""Post hoc specificity check: compare wings against a baseline including diet."""
from pathlib import Path
import numpy as np
import pandas as pd
from score import ROOT, WING, predict

with np.load(ROOT.parent / "work/v55b_global/macro_fd_v55b_phylo.npz") as arch:
    cov = pd.DataFrame(arch["cov"], index=arch["names"], columns=arch["names"])
data = pd.read_csv(ROOT / "species_context.csv").query("in_tree and study != 'Peters'").copy()
diet = pd.read_csv(ROOT / "diet_species.csv")
data = data.merge(diet, on="species", validate="many_to_one").dropna(subset=["AR","WL_N_m2","mass_g_physical","dphy_plant"])
for col, raw in zip(WING, ["mass_g_physical","AR","WL_N_m2"]):
    data[col] = np.log(data[raw])
data["y"] = np.log((data.upper+.5)/(data.lower+.5))
data["panel"] = data.study + "/" + data.context
out = []
for minimum in [5,10]:
    cohort = data[data.upper + data.lower >= minimum]
    for forest, holdout in cohort.groupby("landscape"):
        train = cohort[cohort.landscape != forest]
        for (study, panel), test in holdout.groupby(["study","panel"]):
            if len(test) < 3:
                continue
            for name, features in [("diet",["mass","dphy_plant"]), ("diet_wing",WING+["dphy_plant"])]:
                pred = predict(train,test,features,cov,1)
                err = test.y.to_numpy()-pred
                # Mean squared difference over all distinct species pairs.
                mse = 2 * np.var(err,ddof=1)
                out.append((minimum,forest,study,panel,name,mse))
a = pd.DataFrame(out,columns=["minimum","landscape","study","panel","model","mse"])
keys = ["minimum","landscape","model"]
b = a.groupby(keys+["study"]).mse.mean().groupby(keys).mean().unstack("model")
b["wing_gain_pct"] = (1-b.diet_wing/b.diet)*100
b.to_csv(ROOT/"diet_sensitivity.csv")
print(b.round(3).to_string())
