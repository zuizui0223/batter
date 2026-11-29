"""Descriptive species shares of the observed squared change of centered slopes."""
import numpy as np
import pandas as pd

from moments import INPUT, HERE, centered


if __name__ == "__main__":
    points = pd.read_csv(INPUT / "points.csv")
    eu, north = [centered(points[domain].to_numpy()) for domain in ("europe", "north")]
    change = north-eu
    shares = change**2/(change@change)
    assert np.isclose(sum(shares),1)
    result=pd.DataFrame({"species":points.species, "europe":eu, "north":north, "change":change,
                         "share_of_observed_species_by_domain_SS":shares})
    result.sort_values("share_of_observed_species_by_domain_SS", ascending=False).to_csv(
        HERE/"species_influence.csv", index=False)
