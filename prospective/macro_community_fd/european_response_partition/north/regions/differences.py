"""Contrast northern with southern R50 slopes on the harmonized species network.

Empirical independent-cluster resampling uses the product of the two disjoint
regions' draw distributions. This avoids pairing arbitrary bootstrap row IDs.
Run after ../fit/network.py. Inference is conditional on scales and roster,
and the discovery-based target selection is not corrected for.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIT = HERE.parent / "fit/result"


def compare(labels, domain, drawfiles, mode, family):
    north = np.array([domain["north"]["contrasts"][t]["estimate"] for t in labels])
    europe = np.array([domain["europe"]["contrasts"][t]["estimate"] for t in labels])
    point = north - europe
    eu, no = [pd.read_csv(f)[labels].dropna().to_numpy() for f in drawfiles]
    difference = (no[:, None, :] - eu[None, :, :]).reshape(-1, len(labels))
    # Product-distribution SD corrected for the original number of independent
    # draws in each empirical distribution, not for number of Cartesian pairs.
    se = np.sqrt(eu.var(axis=0, ddof=1) + no.var(axis=0, ddof=1))
    critical = np.quantile(np.max(np.abs((difference - point)/se), axis=1), .95)
    quantiles = np.quantile(difference, [.025,.975], axis=0)
    return [{"species": t, "family": family, "scheme": mode, "n_europe": len(eu), "n_north": len(no),
             "europe": europe[i], "north": north[i], "north_minus_europe": point[i], "standard_error": se[i],
             "sim_lower": point[i] - critical*se[i], "sim_upper": point[i] + critical*se[i],
             "pointwise_percentile_lower": quantiles[0,i], "pointwise_percentile_upper": quantiles[1,i]}
            for i,t in enumerate(labels)]


if __name__ == "__main__":
    report = json.loads((FIT / "report.json").read_text())
    names = report["eligible_targets"]
    rows = []
    for scheme in ["block", "provider"]:
        files = [FIT / f"{region}_{scheme}_draws.csv" for region in ("europe","north")]
        rows.extend(compare(names, report, files, scheme, "3 contrasts, complete common roster"))
    myotis = [i for i in names if i.startswith("Myotis ")]
    for scheme in ["block", "provider"]:
        files = [FIT / f"{region}_{scheme}_available_draws.csv" for region in ("europe","north")]
        if all(f.exists() for f in files):
            rows.extend(compare(myotis, report, files, scheme, "2 contrasts, connected Myotis and Plecotus"))
    frame = pd.DataFrame(rows)
    frame.to_csv(HERE / "between_regions.csv", index=False)
    print(frame[["species", "scheme", "n_north", "north_minus_europe", "sim_lower", "sim_upper"]].to_string(index=False))
