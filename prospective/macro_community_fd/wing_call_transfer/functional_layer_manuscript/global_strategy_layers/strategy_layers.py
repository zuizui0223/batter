"""Project the published continental strategy coordinates onto matched field assemblages."""
from argparse import ArgumentParser
from hashlib import sha1, sha256
from io import BytesIO
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
BASE = PAPER.parent
sys.path.insert(0, str(PAPER / "acoustic_resource_validation"))
sys.path.insert(0, str(BASE / "resource_climate_layers"))
from evolution import inputs as field_counts
from layers import CLIMATE, equal_effort_obs, fitted
from vertical_evolution import kernels

FOOD = ["dphy_plant", "dphy_vertebrate", "dphy_invertebrate"]
STRATA = ["A", "Ar", "G", "S"]
COLUMNS = [f"{food}_{layer}" for food in FOOD for layer in STRATA]
DRAWS = 4999


def observations():
    field = field_counts()[["forest", "method", "species", "low", "high", "effort_ratio"]]
    paracou = pd.read_csv(PAPER / "guianas_layer_forecast/paracou_t69.csv")
    paracou = paracou.assign(forest="Paracou", method="capture", effort_ratio=2722 / 24957)
    result = pd.concat([field, paracou], ignore_index=True)
    assert not result.duplicated(["forest", "method", "species"]).any()
    assert result[["low", "high"]].ge(0).all().all() and result.effort_ratio.gt(0).all()
    return result


def make_traits(work, source_flags):
    files = [(work / "combine_reported_v4.csv", "14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"),
             (source_flags, "f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200")]
    keys = ["iucn2020_binomial", "phylacine_binomial", "order"]
    tables = []
    for path, expected in files:
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == expected
        tables.append(pd.read_csv(BytesIO(raw), dtype=str, keep_default_na=False).set_index(keys, verify_integrity=True).sort_index())
    values, flags = tables
    assert values.index.equals(flags.index)
    with ZipFile(work / "phylacine_release.zip") as archive:
        meta = archive.read("Data/Ranges/Spatial_metadata.csv").replace(b"\r\n", b"\n")
    assert sha1(b"blob " + str(len(meta)).encode() + b"\0" + meta).hexdigest() == "f2538374945f602f7c148d1a534be491895cd6e1"
    maps = pd.read_csv(BytesIO(meta))
    mapped_bats = maps["Order.1.2"].eq("Chiroptera") & maps["Number.Cells.Current.Range"].gt(0)
    names = maps.loc[mapped_bats, "Binomial.1.2"].str.lower()
    assert len(names) == 1141
    values = values.reset_index()
    flags = flags.reset_index()
    species = values.phylacine_binomial.str.strip().str.lower().str.replace(r"\s+", "_", regex=True)
    valid = values.order.eq("Chiroptera") & species.isin(names)
    valid &= ~species.isin(species[valid].loc[lambda x: x.duplicated(keep=False)])
    assert valid.sum() == 1069
    split = pd.Series(False, index=values.index)
    missing = {"", "na", "n/a", "nan", "none", "null", "unknown", "not recognised", "not recognized", "not available", "-"}
    for col in ["adult_mass_g", *FOOD, "foraging_stratum"]:
        flag = flags[col].str.strip().str.lower()
        valid &= ~flag.isin(missing) & ~flag.str.contains("imput", regex=False)
        split |= flag.str.contains("split from", regex=False)
    numeric = values[["adult_mass_g", *FOOD]].apply(pd.to_numeric, errors="coerce")
    valid &= numeric.adult_mass_g.gt(0) & values.foraging_stratum.isin(STRATA)
    valid &= numeric[FOOD].ge(0).all(axis=1) & numeric[FOOD].le(100).all(axis=1) & np.isclose(numeric[FOOD].sum(axis=1), 100)
    assert valid.sum() == 1034 and (valid & ~split).sum() == 998
    out = values[["family", "foraging_stratum"]].join(numeric).assign(species=species, split_source=split)
    out = out[valid & species.isin(observations().species)].sort_values("species")
    out.to_csv(HERE / "observed_species_strategy.csv", index=False)


def shares(frame):
    food = frame[FOOD].to_numpy() / 100
    strata = np.column_stack([frame.foraging_stratum.eq(layer) for layer in STRATA])
    joint = (food[:, :, None] * strata[:, None, :]).reshape(len(frame), 12)
    assert np.allclose(joint.sum(axis=1), 1)
    return joint


def distances(group, seed):
    q = equal_effort_obs(group).to_numpy()
    contrast = q / q.sum() - (1 - q) / (1 - q).sum()
    d_species = np.abs(contrast).sum() / 2
    strategy = group[COLUMNS].to_numpy()
    d_strategy = np.abs(contrast @ strategy).sum() / 2
    assert d_strategy <= d_species + 1e-12
    score = dict(species_tv=d_species, strategy_tv=d_strategy, retained=d_strategy / d_species if d_species > 1e-12 else np.nan,
                 distinct_vectors=len(np.unique(strategy, axis=0)), families=group.family.nunique())
    rng = np.random.default_rng(seed)
    for name, blocks in [("unrestricted", [np.arange(len(group))]), ("within_family", group.groupby("family").indices.values())]:
        permutation = np.tile(np.arange(len(group)), (DRAWS, 1))
        for ids in blocks:
            if len(ids) > 1:
                permutation[:, ids] = rng.permuted(permutation[:, ids], axis=1)
        null = np.abs(np.einsum("n,bnc->bc", contrast, strategy[permutation])).sum(axis=1) / 2
        score[name + "_null_tv"] = null.mean()
        score[name + "_excess_tv"] = d_strategy - null.mean()
        score[name + "_varies"] = np.ptp(null) > 1e-12
        score[name + "_tail"] = ((null >= d_strategy - 1e-12).sum() + 1) / (len(null) + 1) if score[name + "_varies"] else np.nan
    return score


def gap_error(q, prediction):
    i, j = np.triu_indices(len(q), 1)
    return np.mean(np.abs((q[i] - q[j]) - (prediction[i] - prediction[j])))


def run():
    field = observations()
    traits = pd.read_csv(HERE / "observed_species_strategy.csv")
    traits[COLUMNS] = shares(traits)
    audited = pd.read_csv(PAPER / "traits.csv").set_index("species")
    # Preserve missing audited masses, and use the reported COMBINE value for new taxa only.
    traits["log_adult_mass_g"] = np.log(traits.adult_mass_g.where(~traits.species.isin(audited.index), traits.species.map(audited.analysis_mass_g)))
    with np.load(PAPER / "acoustic_resource_validation/expanded_node_ages.npz") as tree:
        cov = kernels(tree["ages_ma"])[0]
        traits["tip"] = traits.species.map(dict(zip(tree["names"], range(len(cov)))))
    data = field.merge(traits, how="left", on="species", validate="many_to_one")
    data[CLIMATE] = 0.  # The two fitted models omit these columns; required by the shared fitter.
    inventory = data[["forest", "method", "species", "low", "high", "effort_ratio", "family", "foraging_stratum", *FOOD, "split_source"]].copy()
    inventory["in_bm_mass"] = data.tip.notna() & data.log_adult_mass_g.notna()
    inventory.to_csv(HERE / "field_match.csv", index=False)
    records, forecasts, predictions = [], [], []
    for setting, cutoff in [("primary", 5), ("minimum10", 10), ("no_split", 5), ("alternative_effort", 5)]:
        valid = data.low.add(data.high).ge(cutoff) & data.family.notna()
        if setting == "no_split":
            valid &= data.split_source.eq(False)
        selected = data[valid].copy()
        if setting == "alternative_effort":
            selected.loc[selected.forest.eq("Catuaba"), "effort_ratio"] = .625
        for index, ((method, forest), group) in enumerate(selected.groupby(["method", "forest"])):
            group = group.sort_values("species").reset_index(drop=True)
            key = dict(setting=setting, method=method, forest=forest)
            record = dict(**key, species=len(group))
            if len(group) >= 3:
                record.update(distances(group, 1202 + index))
            records.append(record)
            test = group.dropna(subset=["tip", "log_adult_mass_g"])
            train = selected[(selected.method == method) & (selected.forest != forest) & ~selected.species.isin(group.species)].dropna(subset=["tip", "log_adult_mass_g"])
            stats = dict(**key, species=len(test), training_species=train.species.nunique(), training_forests=train.forest.nunique())
            if len(test) >= 3 and train.species.nunique() >= 3 and train.forest.nunique() >= 2:
                assert set(test.species).isdisjoint(train.species) and forest not in set(train.forest)
                q = equal_effort_obs(test).to_numpy()
                strategy = expit(fitted(train, "ecology", COLUMNS, cov)(test))
                baseline = expit(fitted(train, "phylogeny_mass", COLUMNS, cov)(test))
                stats.update(shared_gap_mae=gap_error(q, np.zeros_like(q)), bm_mass_gap_mae=gap_error(q, baseline),
                             strategy_gap_mae=gap_error(q, strategy))
                for species, obs, bm, st in zip(test.species, q, baseline, strategy):
                    predictions.append(dict(**key, species=species, observed=obs, bm_mass=bm, strategy=st))
            forecasts.append(stats)
    for name, rows in [("layer_composition", records), ("forest_forecasts", forecasts), ("species_forecasts", predictions)]:
        pd.DataFrame(rows).to_csv(HERE / (name + ".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild-traits", nargs=2, type=Path, metavar=("SOURCE_DIRECTORY", "COMBINE_SOURCE_FLAGS_CSV"))
    args = parser.parse_args()
    if args.rebuild_traits:
        make_traits(*args.rebuild_traits)
    with threadpool_limits(limits=1):
        run()
