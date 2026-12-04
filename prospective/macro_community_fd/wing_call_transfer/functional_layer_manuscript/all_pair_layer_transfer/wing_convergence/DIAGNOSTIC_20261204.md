# Wing convergence versus vertical rank — exploratory support diagnostic (2026-12-04 JST)

**Decision: INSUFFICIENT_NEAR_DISCORDANT_SUPPORT.** This is an outcome-aware extension to existing results, not a preregistered confirmatory test, independent validation, a demonstration of convergence, or a new SDM. No missing wing trait is imputed using taxonomy or phylogeny. No thresholds are relaxed after inspecting results.

## Inputs and exact calculation
Source base: `2b4848a1883c64d6aa52f9159fbd93e38947546c`.
- `outputs/macro_foraging_wings/species.csv` (relative to wing_call_transfer), Git blob `5799ff9d0e37a71eeccc932526c839be2c890889`: existing physical AR and WL roster, restricted to published foraging strata.
- `functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv`, Git blob `e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d`: counts by species, forest, method and condition.
- `functional_layer_manuscript/all_pair_layer_transfer/node_ages.npz`, Git blob `f94a6f2547711512d8191e69861d331936bfc12a`: 20 PHYLACINE dated-tree draws, 126 tips.
All three blobs read through GitHub. NPZ ZIP and little-endian NPY arrays were decoded in the analysis runtime. No new field data.

Require exact species match, tree match and at least five records per species-condition. Define standardization by the population SD of log AR and log WL over the 45 matched species (0.1391379451 and 0.3716408730). Exclude PedrasGrandes from pair construction as in the original primary inventory. Construct pairs only within the same forest, method and condition. Dwing = Euclidean distance of the two standardized log-trait differences. Define similar/dissimilar as <=25th / >=75th percentile over 240 unique eligible pairs, respectively (0.9253067498 and 2.4484630732). A near/far pair must have MRCA age <=10 / >=25 Ma in at least 16 of the 20 trees. The 20 draws are not independent samples. Primary descriptive endpoint is absolute difference in log((upper+0.5)/(lower+0.5)); effort ratio cancels from unshrunk log odds contrasts within condition, but finite-count correction and detectability remain. Compare high-minus-low wing-distance mean within each forest, then forest-equal mean. Forests lacking either category are not scored. Secondary endpoint is difference in absolute smoothed recorded proportions, not effort-adjusted true use. No independent-dyad significance test.

## Executed results (JS analysis runtime)
45 matched species; 240 unique pairs and 382 pair-by-condition observations. Strict near category: capture 5 records of 1 unique pair, acoustic 3 of 1 unique pair; all in similar category, none dissimilar. This is a support limitation, not evidence of no wing effect.

| Subset | Method | Far similar records | Far dissimilar records | Comparable forests | Positive forests | Mean difference in absolute log-odds gap |
|---|---|---:|---:|---:|---:|---:|
| All | capture | 12 | 62 | 4 | 2 | 0.212078 |
| All | acoustic | 20 | 7 | 2 | 0 | -0.129741 |
| Same published foraging stratum | capture | 4 | 8 | 2 | 2 | 2.154935 |
| Same published foraging stratum | acoustic | 9 | 5 | 2 | 1 | 1.058568 |
| >=10 records each | capture | 3 | 29 | 1 | 1 | 0.966972 |
| >=10 records each | acoustic | 12 | 2 | 0 | 0 | NA |
| Same invertebrate-diet class (>=50% vs <50%) | capture | 7 | 14 | 3 | 1 | -0.335041 |
| Same invertebrate-diet class | acoustic | 20 | 7 | 2 | 0 | -0.129741 |

All capture far forest contrasts: Amana -0.710258; Makiling +1.012696; Paracou +0.671890; RioDoce -0.126016. Acoustic: Amana -0.155103; Thayatal -0.104379. Same-stratum capture: Paracou +0.366876, RioDoce +3.942994 (one pair per category at RioDoce). Same-stratum acoustic: Amana -0.155103, Thayatal +2.272238.

In all capture comparisons, mean between-category MRCA-age difference is +18.2177 Ma and log-mass-gap difference +1.19785. Same-stratum capture: +13.8556 Ma and +1.05474. Neither matching nor independence is adequate. Same-diet and ten-record restrictions remove or reverse support. No causal or confirmatory conclusion.

## Next admissible step
Rebuild the unrestricted physical-wing measurement roster (the earlier `analyze.py` filters foraging strata before writing `species.csv`; source physical-wing artifact 15069663941) and audit exact-name, mass and compatible wing-area definitions before any ecological outcome. Assess near/far × wing-similarity common support within forest, detection method and guild; report species-disjoint units and age/mass caliper support. Treat Conenna or additional measurement sources separately until units, wing-area definition and taxonomic concepts are verified. Do not substitute phylogenetically imputed wings or relax the near-age threshold merely to obtain a result. A valid future test must distinguish actual wing similarity from evolutionary convergence (ancestral-state changes or independent contrasts) and test held-out forests/species or clades. Keep flight-space clutter and absolute/relative height separate. No changes to main.

## Compact reproduction recipe
The numerical diagnostic above was executed in JS, not with the Python below. The following equivalent recipe is provided for an independent replay; it has not been executed here.

```python
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
base = Path("prospective/macro_community_fd/wing_call_transfer")
p = base / "functional_layer_manuscript/all_pair_layer_transfer"
w = pd.read_csv(base / "outputs/macro_foraging_wings/species.csv").set_index("id")
f = pd.read_csv(p / "field_inventory.csv")
with np.load(p / "node_ages.npz") as z:
    names = list(z["names"])
    ages = z["ages_ma"]
idx = {s:i for i,s in enumerate(names)}
f = f[(f.records >= 5) & f.tree_match & f.species.isin(w.index) & f.species.isin(names)]
scale = np.log(w.loc[f.species.unique(), ["AR","WL_N_m2"]].astype(float)).std(ddof=0)
assert f.species.nunique() == 45
rows = []
for (method,forest,condition), g in f[f.forest.ne("PedrasGrandes")].groupby(["method","forest","condition"]):
    for a,b in combinations(g.itertuples(), 2):
        x,y = w.loc[a.species],w.loc[b.species]
        age = ages[:,idx[a.species],idx[b.species]]
        dist = np.linalg.norm(np.log(x[["AR","WL_N_m2"]].astype(float).to_numpy()/y[["AR","WL_N_m2"]].astype(float).to_numpy())/scale.to_numpy())
        gap = abs(np.log((a.high+.5)/(a.low+.5))-np.log((b.high+.5)/(b.low+.5)))
        rows.append(dict(method=method,forest=forest,condition=condition,
                         pair="|".join(sorted([a.species,b.species])),d=dist,gap=gap,
                         age=age.mean(),near=(age<=10).sum()>=16,far=(age>=25).sum()>=16,
                         same_stratum=x.foraging_stratum==y.foraging_stratum,
                         same_diet=(x.dphy_invertebrate>=50)==(y.dphy_invertebrate>=50),
                         minimum=min(a.records,b.records),
                         mass=abs(np.log(x.mass_g_physical/y.mass_g_physical))))
r=pd.DataFrame(rows)
assert len(r)==382 and r.pair.nunique()==240
lo,hi=r.drop_duplicates("pair").d.quantile([.25,.75])
print(scale,lo,hi)
for label,g in [("all",r),("same_stratum",r[r.same_stratum]),
                ("strict10",r[r.minimum>=10]),("same_diet",r[r.same_diet])]:
    for method,h in g.groupby("method"):
        for cat in ("near","far"):
            h1=h[h[cat]]
            a=h1[h1.d<=lo]; b=h1[h1.d>=hi]
            dif=b.groupby("forest").gap.mean()-a.groupby("forest").gap.mean()
            dif=dif.dropna()
            print(label,method,cat,len(h1),h1.pair.nunique(),len(a),len(b),
                  len(dif),int((dif>0).sum()),dif.mean())
```
