"""Check discrimination within each region using fixed out-of-fold predictions."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
d = pd.read_csv(root/"outputs/global_trait_structure/forest_guild_predictions_family.csv")
family = pd.read_csv(root/"work/v55b_global/macro_fd_v55b_predictions.csv")[["species","family"]].drop_duplicates()
assert family.species.is_unique
d = d.merge(family, on="species", validate="many_to_one")
keys = ["region","species","label","family","genus","penalty","roster"]
scores = d[d.model.isin(["B","wing"])].pivot(index=keys,columns="model",values="p_open").reset_index()
assert scores[["B","wing"]].notna().all().all()
rows = []
for (tag,penalty,region), g in scores.groupby(["roster","penalty","region"]):
    pairs = g[g.label.eq("open")].merge(g[g.label.eq("narrow")],how="cross",suffixes=("_o","_n"))
    for scope,h in [("all",pairs),("same_family",pairs[pairs.family_o.eq(pairs.family_n)])]:
        results = {}
        for model in ["B","wing"]:
            diff = h[model+"_o"]-h[model+"_n"]
            correct = (diff.gt(0).astype(float)+0.5*diff.eq(0)).rename("correct")
            results[model] = correct.groupby([h.genus_o,h.genus_n]).mean().mean()
        rows.append([tag,penalty,region,scope,len(h),h[["genus_o","genus_n"]].drop_duplicates().shape[0],
                     results["B"],results["wing"],results["wing"]-results["B"]])
regions = pd.DataFrame(rows,columns=["roster","penalty","region","scope","pairs","genus_pairs","base","wing","gain"])
regions.to_csv(root/"within_region_rank.csv",index=False)
print(regions.query("penalty==1").groupby(["roster","scope"]).agg(regions=("gain","count"),pairs=("pairs","sum"),
      base=("base","mean"),wing=("wing","mean"),gain=("gain","mean"),improved=("gain",lambda x:(x>0).sum())).round(4))
