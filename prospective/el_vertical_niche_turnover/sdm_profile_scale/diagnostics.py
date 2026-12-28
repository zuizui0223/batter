"""Post-fit diagnostics: interchange two forests' foliage profiles with the other environment fixed."""

import numpy as np
import pandas as pd

from inputs import save
from profile_model import Fold, transitions


def decompose(obs, dyads, mapped, traits, cov, profiles):
    rows = []
    tests = transitions(dyads, mapped).query("method=='capture' and mapped")
    records = obs[obs.method == "capture"]
    species = pd.Index(sorted(records.species.unique()))
    values = traits.loc[species].to_numpy()
    K = cov.loc[species, species].to_numpy()
    fractions = profiles["p12"] ** 2
    centroid = fractions.to_numpy() @ (fractions.columns.to_numpy() + 2.5)
    center = pd.Series(centroid, index=fractions.index)
    lower = fractions.loc[:, fractions.columns < 10].sum(axis=1)
    for (f1, f2), g in tests.groupby(["f1", "f2"]):
        fold = Fold(records, g, species, K, profiles)
        p1, p2 = fold.predict(values, "local_full")
        swapped = dict(profiles)
        temp = profiles["p12"].copy()
        temp.loc[[f1, f2]] = temp.loc[[f2, f1]].to_numpy()
        swapped["p12"] = temp
        mixed = Fold(records, g, species, K, swapped)
        c1p2, c2p1 = mixed.predict(values, "local_full")
        for label, fun in [("gap", np.abs), ("signed", np.asarray)]:
            v1, v2, x1, x2 = map(fun, (p1, p2, c1p2, c2p1))
            foliage = ((x1 - v1) + (v2 - x2)) / 2
            canopy = ((x2 - v1) + (v2 - x1)) / 2
            np.testing.assert_allclose(foliage + canopy, v2 - v1, atol=1e-10)
            rows.append(
                g.assign(
                    outcome=label,
                    p1=p1,
                    p2=p2,
                    pred_change=v2 - v1,
                    profile_contribution=foliage,
                    canopy_contribution=canopy,
                    centroid1_m=center[f1],
                    centroid2_m=center[f2],
                    lower_fraction1=lower[f1],
                    lower_fraction2=lower[f2],
                )
            )
    save(pd.concat(rows, ignore_index=True), "environment_decomposition")
