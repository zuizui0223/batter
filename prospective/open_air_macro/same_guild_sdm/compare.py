"""Refit the existing two-layer SDM and score only pairs sharing a foraging type."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from analyze import FIELD, GUILDS, guild_table
from analysis import counted, table_gains
from layer_sdm import BASE, CANOPY, EXTERNAL, make_predictor

PAPER = FIELD.parent
MODEL_FEATURES = {"BM": [], "canopy_BM": [], "wing": ["log_AR"],
                  "call": ["log_call"], "both": ["log_AR", "log_call"]}
KEY = ["definition", "setting", "minimum", "holdout", "method"]


def save(frame, name):
    frame.to_csv(HERE / name, index=False, float_format="%.12g", lineterminator="\n")


def trait_sources(names, cache):
    profiles = pd.read_csv(PAPER / "global_strategy_layers/observed_species_strategy.csv")
    profiles = profiles[~profiles.split_source].set_index("species", verify_integrity=True)
    food = ["dphy_plant", "dphy_vertebrate", "dphy_invertebrate"]
    profile = profiles.foraging_stratum + ":" + profiles[food].astype(int).astype(str).agg("/".join, axis=1)
    assert np.allclose(profiles[food], profiles[food].astype(int))
    conenna = pd.read_csv(BASE / "sister_vertical_contact/macro_traits/conenna_species.csv").set_index("species", verify_integrity=True)
    archived = pd.read_csv(PAPER / "traits.csv").set_index("species", verify_integrity=True)
    strict = pd.DataFrame(index=names)
    strict["guild"] = profile
    for out, source, supplement in [("AR", "aspect.ratio", "AR"), ("call", "peak.f", "PF")]:
        direct = conenna[source].reindex(names).where(lambda v: v.gt(0))
        other = archived[supplement].reindex(names).where(lambda v: v.gt(0))
        strict[out] = direct.combine_first(other)
        strict[out + "_source"] = pd.Series("Conenna", index=names).where(direct.notna(), "archived_" + supplement).where(strict[out].notna())
    jung = guild_table(cache).set_index("name", verify_integrity=True).reindex(names)
    aerial = pd.DataFrame({"guild": jung.Guild.where(jung.Guild.isin(GUILDS)),
                           "AR": pd.to_numeric(jung.AR.replace("NA", np.nan)),
                           "call": pd.to_numeric(jung.EO.replace("NA", np.nan))})
    for col in ["AR", "call"]:
        aerial[col + "_source"] = pd.Series("Jung_Table_S2", index=names).where(aerial[col].notna())
    return {"strategy": strict, "Jung": aerial}


def read_field():
    with np.load(FIELD / "node_ages.npz") as trees:
        ages = trees["ages_ma"]
        K = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
        tips = dict(zip(trees["names"], range(len(K))))
    field = pd.read_csv(FIELD / "field_inventory.csv")
    field = field[field.tree_match & field.forest.ne("PedrasGrandes")].dropna(subset=["low", "high", "records"]).copy()
    field["tip"] = field.species.map(tips).astype(int)
    assert not field.duplicated(["forest", "condition", "method", "species"]).any()
    assert field.effort_ratio.gt(0).all() and (field.records == field.high + field.low).all()
    sites = pd.read_csv(FIELD / "sdm_forest_inputs.csv").set_index("forest", verify_integrity=True)
    field["canopy"] = field.forest.map(sites.canopy)
    field["horizontal"] = np.nan
    # Read only horizontal suitability; the archive's all-data vertical fits cannot enter a fold.
    with Dataset(FIELD / "bat_layer_sdm.nc") as cube:
        lookup = {name: i for i, name in enumerate(cube["species"][:])}
        for forest, group in field[field.method.eq("capture") & field.canopy.notna()].groupby("forest"):
            cell = sites.loc[forest]
            h = cube["horizontal_suitability"][:, int(cell.row), int(cell.column)].filled(np.nan)
            canopy = cube["woody_canopy_height"][int(cell.row), int(cell.column)]
            assert np.isclose(canopy, cell.canopy)
            field.loc[group.index, "horizontal"] = [h[lookup[s]] if s in lookup else np.nan for s in group.species]
    return field, K


def multi_species(frame):
    n = frame.groupby(["forest", "condition"]).species.transform("size")
    return frame[n.ge(2)]


def fit_models(train, K, structural):
    models = {}
    for name, features in MODEL_FEATURES.items():
        if name == "canopy_BM" and not structural:
            continue
        kind = name if not features else ("canopy_traits" if structural else "traits")
        models[name] = make_predictor(train, K, kind, features)
    return models


def score_group(group, K, key, pair_rows, stops, projections):
    structural = key["setting"] == "mapped_canopy"
    parent = key["definition"] == "parent_reference"
    holdout = key["holdout"]
    group = counted(group)

    @lru_cache(maxsize=None)
    def donors(forest, novel):
        excluded = EXTERNAL if holdout == "five_forests" else {forest}
        train = multi_species(group[~group.forest.isin(excluded) & ~group.species.isin(novel)])
        forest_count, species_count = train.forest.nunique(), train.species.nunique()
        if forest_count < (3 if parent else 2) or species_count < 3:
            return {}, forest_count, species_count
        return fit_models(train, K, structural), forest_count, species_count

    for (forest, condition), test in group.groupby(["forest", "condition"]):
        if holdout == "five_forests" and forest not in EXTERNAL:
            continue
        for guild, candidates in test.groupby("guild"):
            if len(candidates) < 2:
                continue
            for a, b in combinations(candidates.itertuples(), 2):
                assert a.species < b.species
                pair = dict(**key, guild=guild, forest=forest, condition=condition, a=a.species, b=b.species)
                upper = int(a.high + b.high)
                margins = SimpleNamespace(upper=upper, upper_b=int(b.high), n_a=int(a.records), n_b=int(b.records))
                if max(0, upper-margins.n_a) >= min(upper, margins.n_b):
                    stops.append(dict(**pair, reason="fixed upper margins"))
                    continue
                novel = (a.species, b.species) if holdout == "forest_and_pair" else ()
                models, nf, ns = donors(forest, novel)
                if not models:
                    stops.append(dict(**pair, reason="insufficient same-type training support", train_forests=nf, train_species=ns))
                    continue
                qa = a.high / (a.high + a.effort_ratio*a.low)
                qb = b.high / (b.high + b.effort_ratio*b.low)
                observed = np.sign(qb-qa) if not np.isclose(qa, qb, rtol=0, atol=1e-12) else 0
                targets = group.loc[[a.Index, b.Index]]
                result = dict(**pair, train_forests=nf, train_species=ns, qa_observed=qa, qb_observed=qb,
                              na=a.records, nb=b.records, upper=upper, upper_b=b.high)
                for name, predict in models.items():
                    eta = predict(targets)
                    delta = eta[1] - eta[0]
                    direction = np.sign(delta) if abs(delta) > 1e-10 else 0
                    result["delta_"+name] = delta
                    result["rank_"+name] = (1 + observed*direction)/2 if observed else np.nan
                    result["gain_"+name] = table_gains(margins, [delta])[0] / (a.records+b.records)
                    if structural and holdout == "forest" and key["minimum"] == 5:
                        for bat, q in zip((a, b), expit(eta)):
                            h = bat.horizontal
                            projections.append(dict(**key, forest=forest, condition=condition, species=bat.species,
                                                    guild=guild, model=name, canopy=bat.canopy, q=q, horizontal=h,
                                                    upper=h*q, lower=h*(1-q)))
                pair_rows.append(result)


def summarize(scores):
    metrics = [c for c in scores if c.startswith(("gain_", "rank_"))]
    outputs = []
    for by_type in (False, True):
        ids = KEY + (["guild"] if by_type else [])
        # GroupBy.mean omits tied observed ranks, including forests with no rank information.
        pairs = scores.groupby(ids+["forest", "a", "b"], as_index=False)[metrics].mean()
        forests = pairs.groupby(ids+["forest"], as_index=False)[metrics].mean()
        counts = pairs.groupby(ids+["forest"]).agg(pairs=("a","size"), ranked=("rank_BM","count")).reset_index()
        forests = forests.merge(counts, on=ids+["forest"], validate="one_to_one")
        summary = []
        for keys, f in forests.groupby(ids):
            obs = scores.merge(f[ids+["forest"]], on=ids+["forest"], validate="many_to_one")
            row = dict(zip(ids, keys))
            row.update(forests=len(f), rank_forests=f.rank_BM.count(), species=len(set(obs.a)|set(obs.b)),
                       unique_pairs=len(obs[["a","b"]].drop_duplicates()), pair_forests=int(f.pairs.sum()),
                       informative_panels=len(obs), ranked_pair_forests=int(f.ranked.sum()))
            row.update(f[metrics].mean().to_dict())
            control = "canopy_BM" if row["setting"] == "mapped_canopy" else "BM"
            for metric in ["rank", "gain"]:
                change = (f[metric+"_both"] - f[metric+"_"+control]).dropna()
                row[metric+"_increment"] = change.mean()
                row[metric+"_improved"] = change.gt(1e-10).sum()
                row[metric+"_worse"] = change.lt(-1e-10).sum()
                omissions = (change.sum()-change)/(len(change)-1) if len(change)>1 else pd.Series(dtype=float)
                row[metric+"_omit_min"] = omissions.min()
                row[metric+"_omit_max"] = omissions.max()
            summary.append(row)
        if not by_type:
            save(forests, "forest_scores.csv")
        outputs.append(pd.DataFrame(summary))
    save(outputs[0], "summary.csv")
    save(outputs[1], "guild_scores.csv")


def run(cache):
    field, K = read_field()
    tables = trait_sources(sorted(field.species.unique()), cache)
    ledger = pd.concat(tables, names=["definition", "species"]).reset_index()
    save(ledger, "trait_sources.csv")
    pair_rows, stops, projections = [], [], []
    for definition in ["strategy", "Jung", "parent_reference"]:
        table = tables["strategy" if definition == "parent_reference" else definition].copy()
        if definition == "parent_reference":
            table["AR"] = table.AR.where(table.AR_source.eq("Conenna"))
            table["call"] = table.call.where(table.call_source.eq("Conenna"))
        data = field.join(table, on="species", validate="many_to_one").dropna(subset=["AR", "call"])
        data["log_AR"], data["log_call"] = np.log(data.AR), np.log(data.call)
        for minimum in (5, 10):
            eligible = data[data.records.ge(minimum)]
            for method, frame in eligible.groupby("method"):
                settings = ["species_component"] if definition != "parent_reference" else []
                if definition != "Jung" and method == "capture":
                    settings.append("mapped_canopy")
                for setting in settings:
                    sub = frame[frame.canopy.notna()] if setting == "mapped_canopy" else frame
                    groups = [sub] if definition == "parent_reference" else [g for _,g in sub.groupby("guild")]
                    holds = ["forest"] if definition == "parent_reference" else ["forest", "forest_and_pair"]
                    if setting == "mapped_canopy":
                        holds.append("five_forests")
                    for group in groups:
                        for holdout in holds:
                            key = dict(definition=definition, setting=setting, minimum=minimum, holdout=holdout, method=method)
                            score_group(group, K, key, pair_rows, stops, projections)
    scores = pd.DataFrame(pair_rows)
    assert not scores.duplicated(KEY + ["forest", "condition", "a", "b"]).any()
    save(scores, "pair_predictions.csv")
    proj = pd.DataFrame(projections).drop_duplicates()
    assert not proj.duplicated(KEY+["forest","condition","species","model"]).any()
    assert np.allclose(proj.upper+proj.lower, proj.horizontal, equal_nan=True)
    save(proj, "held_map_cells.csv")
    save(pd.DataFrame(stops), "excluded_comparisons.csv")
    summarize(scores)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source_cache", type=Path, help="Directory for the public Jung & Threlfall supplement")
    with threadpool_limits(limits=1):
        run(parser.parse_args().source_cache)
