"""Build same-strategy field contrasts directly from SQLite v2."""

import sqlite3
from contextlib import closing
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATABASE = ROOT / "prospective/batter_vertical_db/batter_vertical_db_v2.sqlite"
PREVIOUS = HERE.parent / "same_strategy_forest"
SDM = ROOT / "prospective/age_vertical_separation"
KEY = ["method", "a", "b", "forest"]
STRATEGY = ["foraging_stratum", "dphy_plant", "dphy_vertebrate", "dphy_invertebrate"]
FLAGS = {("capture", "PedrasGrandes"), ("capture", "Makiling"), ("capture", "BDFFP"), ("acoustic", "Amana")}


def read():
    with closing(sqlite3.connect(DATABASE.as_uri() + "?mode=ro", uri=True)) as db:
        assert db.execute("pragma user_version").fetchone() == (2,)
        field = pd.read_sql_query("select * from layer_ecology", db)
        cov = pd.read_sql_query("select * from phylo_bm_covariance where tree_set='tree126'", db)
        sites = pd.read_sql_query("select forest,lon,lat,coord_grain from sites", db).set_index("forest")
        bands = pd.read_sql_query(
            "select * from capture_strata where representation='native_three_layer'", db
        )
    traits = (
        field[["species", "body_mass", "aspect_ratio", "peak_frequency"]]
        .drop_duplicates()
        .set_index("species")
    )
    assert traits.index.is_unique
    cov = cov.pivot(index="species_a", columns="species_b", values="covariance")
    cov = cov.fillna(cov.T)
    return field, np.log(traits.where(traits > 0)).dropna(), cov, sites, bands


def contrasts(field, cut=5, clean=False):
    f = field.loc[field.records.ge(cut) & field.effort_ratio.gt(0)].dropna(subset=STRATEGY).copy()
    if clean:
        f = f[[key not in FLAGS for key in zip(f.method, f.forest)]]
    multiplier = np.minimum(f.records, 30) / f.records
    hi, lo = f.high * multiplier + 0.5, f.low * multiplier + 0.5
    f["q"] = 100 * hi / (hi + f.effort_ratio * lo)
    f["strategy"] = f[STRATEGY].astype(str).agg("|".join, axis=1)
    rows = []
    for (m, forest, condition, strategy), g in f.sort_values("species").groupby(
        ["method", "forest", "condition", "strategy"]
    ):
        for a, b in combinations(g.itertuples(), 2):
            rows.append(
                (
                    m,
                    a.species,
                    b.species,
                    forest,
                    condition,
                    strategy,
                    b.q - a.q,
                    a.gedi12km_profile,
                    a.gedi12km_alternative,
                )
            )
    panels = pd.DataFrame(rows, columns=KEY + ["condition", "strategy", "delta", "structure", "alternative"])
    return panels.groupby(KEY, as_index=False).agg(
        delta=("delta", "mean"),
        strategy=("strategy", "first"),
        structure=("structure", "first"),
        alternative=("alternative", "first"),
        conditions=("condition", "size"),
    ), panels


def recurring(frame):
    return frame[frame.groupby(KEY[:3]).forest.transform("size") >= 3].reset_index(drop=True)


def patterns(frame):
    rows = []
    for key, g in frame.groupby(KEY[:3]):
        y = g.delta.to_numpy()
        row = dict(
            zip(KEY[:3], key),
            forests=len(g),
            low=y.min(),
            high=y.max(),
            median_gap=np.median(abs(y)),
            span=np.ptp(y),
        )
        for band in [5, 10]:
            positive, negative = (y > band + 1e-9).sum(), (y < -band - 1e-9).sum()
            row[f"pattern_{band}"] = (
                "reverse"
                if positive and negative
                else "consistent"
                if max(positive, negative) == len(y)
                else "near"
                if not positive + negative
                else "direction_and_near"
            )
        rows.append(row)
    return pd.DataFrame(rows)


def write(frame, name):
    frame.to_csv(HERE / (name + ".csv"), index=False, float_format="%.10g", lineterminator="\n")
