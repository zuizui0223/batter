"""Cross-check the reported pair distances, field ranks and adjusted tests without a refit."""
from itertools import combinations
from pathlib import Path
import re

import numpy as np
import pandas as pd
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
sdm = HERE.parent

pairs = pd.read_csv(HERE/"map_pairs.csv").set_index(["a","b"])
ranks = pd.read_csv(HERE/"forest_pairs.csv")
field = pd.read_csv(sdm/"observations.csv")
scores = pd.read_csv(HERE/"forest_scores.csv")
tests = pd.read_csv(HERE/"trait_phylogeny.csv")
assert len(pairs)==57 and pairs.index.is_unique
assert len(set(map(tuple,ranks[["a","b"]].values)) & set(pairs.index))==55
with Dataset(sdm/"forest_height_sdm.nc") as src:
    names = list(src["species"][:])
    values = src["relative_suitability"][:]
    heights = src["height"][:]
    # Reconstruct each pair one cell at a time using total variation as an independent formula.
    for (a,b),row in pairs.iterrows():
        a_values,b_values = values[names.index(a)],values[names.index(b)]
        matched = ~(np.ma.getmaskarray(a_values)|np.ma.getmaskarray(b_values))
        overlaps,shifts = [],[]
        for y,x in zip(*np.where(matched.sum(0)>=3)):
            z = matched[:,y,x]
            p,q = np.asarray(a_values[z,y,x],float),np.asarray(b_values[z,y,x],float)
            delta=q/q.sum()-p/p.sum()
            overlaps.append(1-abs(delta).sum()/2)
            shifts.append(heights[z]@delta)
        assert len(overlaps)==row.cells
        assert np.isclose(np.mean(overlaps),row.overlap,atol=1e-7)
        assert np.isclose(np.mean(shifts),row.mean_b_minus_a_m,atol=1e-6)

positions = {}
for key,g in field.sort_values("level").groupby(["forest","species"]):
    corrected=g["count"]/g.effort
    positions[key]=np.average(np.arange(len(g))/(len(g)-1),weights=corrected)
for r in ranks.itertuples():
    assert np.isclose(r.observed_gap,positions[r.forest,r.b]-positions[r.forest,r.a],atol=1e-7)
for s in scores.itertuples():
    eligible=ranks[(ranks.forest==s.forest)&(ranks.min_count>=s.minimum)]
    assert eligible.rank_score.count()==s.untied and np.isclose(eligible.rank_score.mean(),s.rank_accuracy)
for _,g in tests.dropna(subset=["p_holm"]).groupby(["minimum","test"]):
    v=g.sort_values("p")
    expected=np.minimum(1,np.maximum.accumulate(np.arange(len(v),0,-1)*v.p))
    assert np.allclose(v.p_holm,expected)
windows=pd.read_csv(HERE/"external_time_windows.csv")
temporal=pd.read_csv(HERE/"external_time_pairs.csv")
for row in temporal.itertuples():
    sub=windows[(windows.a==row.a)&(windows.b==row.b)&(windows.minimum_detections>=row.minimum)]
    nights=sub.groupby("night").temporal_overlap.mean()
    assert len(nights)==row.nights and np.isclose(nights.mean(),row.time_overlap)
for path in [HERE/"RESULTS_JA.md",HERE/"DESIGN_JA.md"]:
    for target in re.findall(r"\]\(([^)]+)\)",path.read_text(encoding="utf8")):
        if "://" not in target:
            assert (path.parent/target).is_file(),target
print(f"Verified {len(pairs)} height-map pairs, {len(ranks)} forest-pair observations, "
      f"{len(tests)} test and sensitivity rows, and {len(temporal)} external-time summaries.")
