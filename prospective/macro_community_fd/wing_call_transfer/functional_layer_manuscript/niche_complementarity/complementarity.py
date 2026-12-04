"""Test horizontal versus observed vertical overlap on the fixed expanded BM roster."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
BASE = PAPER.parent
sys.path.insert(0, str(PAPER / "acoustic_resource_validation"))
from evolution import inputs
from vertical_evolution import kernels

N_SIM = 4999
AXES = ["range_d", "climate_d10"]
ALIAS = {"perimyotis_subflavus": "pipistrellus_subflavus"}


def field_roster():
    with np.load(PAPER / "acoustic_resource_validation/expanded_node_ages.npz") as archive:
        names = archive["names"].tolist()
        ages = archive["ages_ma"]
    field = inputs()
    field["tip"] = field.species.map({s: j for j, s in enumerate(names)})
    field = field[(field.low + field.high >= 5) & field.tip.notna()].copy()
    field["tip"] = field.tip.astype(int)
    field.loc[field.forest == "Catuaba", "effort_ratio"] = .25
    assert not field.duplicated(["forest", "species", "method"]).any()
    assert (len(field), field.species.nunique(), field.forest.nunique()) == (159, 89, 13)
    return field.sort_values(["method", "forest", "species"]), ages


def pair_keys(field):
    return sorted({pair for _, panel in field.groupby(["method", "forest"])
                   for pair in combinations(sorted(panel.species), 2)})


def prepare_horizontal(path, field):
    from rasterio.io import MemoryFile
    from affine import Affine

    climate_path = BASE / "resource_climate_layers/climate_grid.npz"
    assert sha256(climate_path.read_bytes()).hexdigest() == "1a13003726d9d1529d2ccd3513750d969b8620eadf6cab1ad76a21d57a374234"
    assert sha256(path.read_bytes()).hexdigest() == "6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
    with np.load(climate_path) as data:
        temp, rain = data["temp"], np.log1p(data["rain"])
        transform = Affine(*data["transform"])
    valid = np.isfinite(temp) & np.isfinite(rain)
    bins = {}
    for k in (5, 10, 20):
        edges = [np.quantile(values[valid], np.arange(1, k) / k) for values in [temp, rain]]
        bins[k] = np.searchsorted(edges[0], temp, side="right") * k + np.searchsorted(edges[1], rain, side="right")
    masks, frequencies, support = {}, {}, []
    with ZipFile(path) as source:
        lookup = {Path(p).stem.lower(): p for p in source.namelist() if p.startswith("Data/Ranges/Current/") and p.endswith(".tif")}
        for species in sorted(field.species.unique()):
            key = ALIAS.get(species, species)
            with MemoryFile(source.read(lookup[key])) as mem, mem.open() as raster:
                assert raster.crs.to_epsg() == 6933 and raster.transform == transform and raster.shape == valid.shape
                mask = raster.read(1, masked=True).filled(0) == 1
            usable = mask & valid
            assert mask.any() and usable.any(), species
            masks[species] = mask
            frequencies[species] = {k: np.bincount(grid[usable], minlength=k*k) / usable.sum() for k, grid in bins.items()}
            support.append(dict(species=species, range_name=key, range_cells=mask.sum(), climate_cells=usable.sum()))
    counts = pd.DataFrame(support).set_index("species")
    records = []
    for a, b in pair_keys(field):
        n, m = counts.loc[[a, b], "range_cells"]
        joint = np.count_nonzero(masks[a] & masks[b])
        climate = {f"climate_d{k}": np.minimum(frequencies[a][k], frequencies[b][k]).sum() for k in bins}
        records.append(dict(a=a, b=b, **climate, range_d=joint/max(n, m), range_jaccard=joint/(n+m-joint),
                            shared_cells=joint, log_range_ratio=abs(np.log(n/m))))
    counts.to_csv(HERE / "horizontal_support.csv")
    pd.DataFrame(records).to_csv(HERE / "horizontal_pairs.csv", index=False, float_format="%.12g")


def measurements(panel, cap):
    n = panel.low.to_numpy() + panel.high.to_numpy()
    eff = np.minimum(n, cap)
    high = eff * panel.high.to_numpy() / n + .5
    low = eff * panel.low.to_numpy() / n + .5
    return np.log(high/low) - np.log(panel.effort_ratio.to_numpy()), 1/high + 1/low


def make_pairs(panel, ages, horizontal, cap):
    rows = []
    q = expit(measurements(panel, cap)[0])
    tip = panel.tip.to_numpy()
    for forest, group in panel.groupby("forest"):
        for i, j in combinations(group.index, 2):
            a, b = panel.species.iat[i], panel.species.iat[j]
            assert a < b
            rows.append(dict(forest=forest, a=a, b=b, i=i, j=j, age_ma=ages[tip[i], tip[j]],
                             upper_a=q[i], upper_b=q[j], vertical_d=1-abs(q[i]-q[j])))
    pairs = pd.DataFrame(rows).merge(horizontal, on=["a", "b"], validate="many_to_one", how="left")
    assert not pairs[AXES].isna().any().any()
    return pairs


def correlation_function(pairs, axes, adjust_area=False):
    # Orthogonal projection in forest-balanced weighted coordinates.
    groups = pd.get_dummies(pairs.forest, dtype=float).to_numpy()
    weights = np.sqrt(1 / pairs.groupby("forest").forest.transform("size").to_numpy())
    controls = [groups, np.log1p(pairs.age_ma)]
    if adjust_area:
        controls.append(pairs.log_range_ratio)
    control = np.column_stack(controls) * weights[:, None]
    u, s, _ = np.linalg.svd(control, full_matrices=False)
    basis = u[:, s > s[0]*1e-10]
    def residual(x):
        y = x * weights[:, None]
        return y - basis @ (basis.T @ y)
    x = residual(pairs[axes].to_numpy())
    x_norm = np.linalg.norm(x, axis=0)
    assert (x_norm > 1e-8).all()
    def evaluate(y):
        v = residual(y)
        return (x / x_norm).T @ (v / np.linalg.norm(v, axis=0))
    return evaluate


def bm_draws(panel, bm, method):
    # Historical REML BM limit at the same cap and exact species/forest roster.
    fits = pd.read_csv(PAPER / "acoustic_resource_validation/expanded_half_life.csv")
    row = fits[(fits.method == method) & (fits.roster == "expanded") & (fits.cutoff == 5) &
               fits.omitted.isna() & np.isinf(fits.half_life_ma) &
               (fits.catuaba_ratio.isna() | fits.catuaba_ratio.eq(.25))]
    assert len(row) == 1
    tau, frac = row.iloc[0][["variance_grid", "species_fraction"]]
    eta, variance = measurements(panel, 30)
    ids = panel.tip.to_numpy()
    cov = tau * frac * bm[np.ix_(ids, ids)] + np.diag(variance + tau * (1-frac))
    factor = cho_factor(cov, lower=True)
    x = pd.get_dummies(panel.forest, dtype=float).to_numpy()
    ix = cho_solve(factor, x)
    mean = x @ np.linalg.solve(x.T @ ix, ix.T @ eta)
    rng = np.random.default_rng(12029 if method == "capture" else 12028)
    # A single draw supplies each species-by-forest value to every pair containing that row.
    return expit(mean[:, None] + np.tril(factor[0]) @ rng.standard_normal((len(panel), N_SIM)))


def null_simulations(panel, pairs, bm, method):
    y = bm_draws(panel, bm, method)
    evaluate = correlation_function(pairs, AXES)
    i, j = pairs.i.to_numpy(), pairs.j.to_numpy()
    return np.hstack([evaluate(1 - abs(batch[i] - batch[j])) for batch in np.array_split(y, 25, axis=1)])


def holm(values):
    p = np.asarray(values)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.maximum.accumulate((len(p) - np.arange(len(p))) * p[order]))
    return adjusted


def analyze(field, ages):
    horizontal = pd.read_csv(HERE / "horizontal_pairs.csv")
    mean_age, bm = ages.mean(axis=0), kernels(ages)[0]
    summary, checks, retained = [], [], []
    for method, original in field.groupby("method"):
        panel = original.reset_index(drop=True)
        pairs = make_pairs(panel, mean_age, horizontal, 30)
        retained.append(pairs.assign(method=method).drop(columns=["i", "j"]))
        score = correlation_function(pairs, AXES)(pairs[["vertical_d"]].to_numpy()).ravel()
        null = null_simulations(panel, pairs, bm, method)
        for k, axis in enumerate(AXES):
            v = null[k]
            lo, hi = np.quantile(v, [.025, .975])
            summary.append(dict(method=method, axis=axis, species=panel.species.nunique(), forests=pairs.forest.nunique(),
                                pairs=len(pairs), distinct_pairs=len(pairs[["a","b"]].drop_duplicates()), r=score[k],
                                null_mean=v.mean(), null_lo=lo, null_hi=hi,
                                p_lower=(1+np.count_nonzero(v <= score[k])) / (1+N_SIM)))
        omitted = sorted(pairs.forest.unique())
        for setting in ["primary", "minimum10", "uncapped", "alternative_effort", "area_adjusted", *["omit_"+f for f in omitted]]:
            if setting == "minimum10":
                selected = panel[panel.low + panel.high >= 10].reset_index(drop=True)
                sub = make_pairs(selected, mean_age, horizontal, 30)
            elif setting == "uncapped":
                sub = make_pairs(panel, mean_age, horizontal, np.inf)
            elif setting == "alternative_effort":
                selected = panel.copy()
                selected.loc[selected.forest == "Catuaba", "effort_ratio"] = .625
                sub = make_pairs(selected, mean_age, horizontal, 30)
            elif setting.startswith("omit_"):
                sub = pairs[pairs.forest != setting[5:]]
            else:
                sub = pairs
            axes = AXES + ["range_jaccard", "climate_d5", "climate_d20"] if setting == "primary" else AXES
            values = correlation_function(sub, axes, setting == "area_adjusted")(sub[["vertical_d"]].to_numpy()).ravel()
            for axis, value in zip(axes, values):
                checks.append(dict(method=method, setting=setting, axis=axis, pairs=len(sub),
                                   forests=sub.forest.nunique(), r=value))
    result = pd.DataFrame(summary)
    result["p_holm"] = holm(result.p_lower)
    result.to_csv(HERE / "primary.csv", index=False, float_format="%.10g")
    pd.concat(retained).to_csv(HERE / "forest_pairs.csv", index=False, float_format="%.12g")
    pd.DataFrame(checks).to_csv(HERE / "sensitivity.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ranges", type=Path, help="Rebuild horizontal inputs from the pinned PHYLACINE ZIP.")
    args = parser.parse_args()
    field, ages = field_roster()
    if args.ranges:
        prepare_horizontal(args.ranges, field)
    with threadpool_limits(limits=1):
        analyze(field, ages)
