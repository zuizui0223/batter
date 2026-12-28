"""Cross-check the published aggregates and complete four-dimensional output without external files."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset

from movement import timing
from spacing import spacing

HERE = Path(__file__).resolve().parent


def verify():
    times = pd.Series(pd.to_datetime(["2020-03-20T12:00Z", "2020-03-20T21:00Z", "2020-03-21T03:00Z"]))
    after, night, night_date = timing(times, np.zeros(3), np.zeros(3))
    assert night.tolist() == [False, True, True]
    assert 2.5 < after[1] < 3.5 and 8.5 < after[2] < 9.5
    assert night_date[1] == night_date[2]

    # For .1, .2, .6 the individual nearest separations are .1, .1 and .4.
    nearest, scaled = spacing(np.array([[.1], [.2], [.6]]))
    assert np.allclose(nearest, .2) and np.allclose(scaled, .8)
    macro = pd.read_csv(HERE/"spacing_summary.csv")
    sites = pd.read_csv(HERE/"spacing_forests.csv")
    for row in macro.itertuples():
        selection = sites[(sites.minimum == row.minimum) & (sites.method == row.method)]
        assert len(selection) == row.forests
        values = selection.nearest if row.metric == "nearest" else selection.scaled
        assert abs(values.mean() - row.observed) < 1e-8
    for _, pair in macro.groupby(["minimum", "metric"]):
        pair = pair.sort_values("p")
        adjusted = np.minimum(1, np.maximum.accumulate(pair.p.to_numpy() * [2, 1]))
        assert np.allclose(pair.p_holm, adjusted)

    catalog = json.loads((HERE/"archive_summary.json").read_text())
    taxa = pd.read_csv(HERE/"archive_species.csv")
    for cohort, counts in catalog["cohorts"].items():
        subset = taxa[taxa[cohort]]
        assert subset.species.nunique() == counts["archive_species"]
        assert subset.uuid.nunique() == counts["packages"]
    inspected = pd.read_csv(HERE/"archive_file_check.csv")
    assert set(inspected.doi) == set(taxa[taxa.field89].doi)
    assert inspected[inspected.n_height > 0].species.nunique() == 2

    vol = pd.read_csv(HERE/"volume_coverage.csv").set_index("panel")
    held = pd.read_csv(HERE/"night_scores.csv").query("setting == 'all_cells_100m' and offset_m == 0").set_index("panel")
    phases = pd.read_csv(HERE/"phase_coverage.csv")
    totals = phases.query("setting == 'all_cells_100m'").groupby("panel").fixes.sum()
    assert totals.sort_index().equals(vol.training_fixes.sort_index())
    source = pd.read_csv(HERE/"tracking_coverage.csv")
    assert source.loc[source.setting.ne("time_all"), "gedi_parquet_sha256"].str.len().eq(64).all()
    transfer = pd.read_csv(HERE/"cross_campaign_scores.csv").set_index("setting").loc["all_cells_100m"]
    assert transfer.training_fixes == vol.loc["hypsignathus", "training_fixes"]
    assert transfer.test_fixes == vol.loc["phyllostomus_2023", "training_fixes"]
    total = 0
    with Dataset(HERE/"conditional_height_time.nc") as nc:
        assert set(nc.groups) == set(vol.index) == set(held.index)
        for key, group in nc.groups.items():
            pred = group["height_probability"][:]
            covered = group["gedi_shots"][:] >= 3
            assert group.horizontal_crs == "EPSG:6933" and group.species
            assert np.all(np.diff(group["x"][:]) == 1000) and np.all(np.diff(group["y"][:]) == 1000)
            assert np.array_equal(group["height"][:], np.arange(5, 60, 10))
            assert np.array_equal(group["phase"][:], [0, 4, 8])
            assert np.array_equal(~np.ma.getmaskarray(pred), np.broadcast_to(covered, pred.shape))
            assert np.allclose(pred.sum(axis=1).compressed(), 1, atol=1e-6)
            assert np.all((pred.compressed() >= 0) & (pred.compressed() <= 1))
            assert covered.sum() == vol.loc[key, "cells"]
            assert 0 < held.loc[key, "scored_fixes"] <= held.loc[key, "usable"] == vol.loc[key, "training_fixes"]
            total += pred.count()
    assert total == 18 * vol.cells.sum()
    print(f"Verified {len(sites)} method/threshold/forest rows, {len(vol)} campaigns, "
          f"{vol.cells.sum()} cells, {total} conditional probabilities.")


if __name__ == "__main__":
    verify()
