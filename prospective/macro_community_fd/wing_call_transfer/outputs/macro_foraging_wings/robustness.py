from pathlib import Path

import numpy as np
import pandas as pd


out = Path(__file__).resolve().parent
species = pd.read_csv(out / "species.csv")
assert species.id.is_unique
strict = species.loc[species.dphy_invertebrate.eq(100)]
controls = strict[strict.aerial.eq(0)]
rows = []


def fit(data, check, excluded):
    informative = data.groupby("family").aerial.transform("nunique").eq(2)
    sample = data[informative]
    family = pd.get_dummies(sample.family, drop_first=True, dtype=float)
    design = np.column_stack([np.ones(len(sample)), sample.aerial,
                              np.log(sample.mass_g_physical), family])
    assert np.linalg.matrix_rank(design) == design.shape[1]
    for trait in ["AR", "WL_N_m2"]:
        beta = np.linalg.lstsq(design, np.log(sample[trait]), rcond=None)[0][1]
        rows.append((check, excluded, trait, len(sample), sample.aerial.eq(0).sum(),
                     sample.family.nunique(), 100 * np.expm1(beta)))


fit(strict, "reference", "none")
for species_id in controls.id:
    fit(strict[strict.id.ne(species_id)], "drop_species", species_id)
for genus in sorted(controls.genus.unique()):
    fit(strict[strict.genus.ne(genus)], "drop_genus", genus)
wing = pd.DataFrame(rows, columns=["check", "excluded", "trait", "species",
                                   "controls", "families", "percent"])
wing.to_csv(out / "wing_influence.csv", index=False)
print(wing.groupby(["check", "trait"]).percent.agg(["min", "max"]).round(2))

scores = pd.read_csv(out.parent / "macro_vertical_pairs" / "regional_scores.csv")
primary = scores.query("design == 'primary24' and cohort == 'full'")
rows = []
for endpoint, group in primary.groupby("endpoint"):
    assert group.region.is_unique and len(group) == 6
    for region in group.region:
        for kind, selected in [("region", group[group.region.eq(region)]),
                               ("omit", group[group.region.ne(region)])]:
            mean = selected[["B", "W", "AW"]].mean()
            rows.append((endpoint, kind, region, 100 * (1 - mean.AW / mean.B),
                         100 * (1 - mean.AW / mean.W)))
forest = pd.DataFrame(rows, columns=["endpoint", "check", "region",
                                     "joint_over_base", "joint_over_wing"])
forest.to_csv(out / "region_influence.csv", index=False)
print(forest.round(2).to_string(index=False))
