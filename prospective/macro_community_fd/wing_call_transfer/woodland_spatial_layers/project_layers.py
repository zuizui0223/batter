"""Build a conditional two-layer projection on the publisher's generalized English woodland tiles."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
TRAIT_DIR = HERE.parent / "structure_height_transfer"
sys.path.insert(0, str(TRAIT_DIR))
import analyze as transfer

SPECIES = ["Pipistrellus pipistrellus", "Pipistrellus pygmaeus"]
BOX = ["west", "south", "east", "north"]
SOURCE_HASH = "8556647d60d288a3e98a872afd9a5623f5c6a0d09fae84388e81b2fb47b61bd7"
# Each entry is the source authors' reported direction, not a count or an independent species replicate.
ENGLISH_CHECKS = ["Leighton Hanging", "Swanton Novers"]


def prepare(source):
    if sha256(source.read_bytes()).hexdigest() != SOURCE_HASH:
        raise ValueError("Expected the October 2026 release of the 2021–24 activity file")
    data = pd.read_csv(source)
    assert data.SRS.eq("EPSG:27700").all() and data.occurrenceID.is_unique
    assert not data.duplicated(["siteNumber", "scientificName"]).any()
    assert data.organismQuantity.ge(0).all() and data.monitoringPointNights.gt(0).all()
    census = data.groupby("scientificName").agg(sites=("siteNumber","nunique"), tiles=("locationID","nunique"))
    census.to_csv(HERE / "coverage.csv")
    fields = ["boundingBox_" + suffix + "_coordinate" for suffix in ("SW_x","SW_y","NE_x","NE_y")]
    core = data.loc[data.scientificName.isin(SPECIES),
                    ["siteNumber","locationID","scientificName","monitoringPointNights","organismQuantity",*fields]]
    core = core.rename(columns=dict(zip(fields,BOX)))
    assert len(core[["locationID", *BOX]].drop_duplicates()) == core.locationID.nunique()
    assert core.east.gt(core.west).all() and core.north.gt(core.south).all()
    core.to_csv(HERE / "ground_inputs.csv.gz", index=False, compression={"method":"gzip","mtime":0})


def aggregate(data, effort_weight):
    f = data.copy()
    f["weight"] = f.monitoringPointNights if effort_weight else 1.0
    f["weighted_log"] = np.log1p(f.organismQuantity) * f.weight
    tiles = f.groupby(["locationID","scientificName",*BOX],as_index=False).agg(
        weighted_log=("weighted_log","sum"), weight=("weight","sum"), sites=("siteNumber","nunique"),
        point_nights=("monitoringPointNights","sum"))
    tiles["log_index"] = tiles.weighted_log / tiles.weight
    tiles["x"] = (tiles.west + tiles.east) / 2
    tiles["y"] = (tiles.south + tiles.north) / 2
    # The centroid identifies a spatial block, never the original detector location.
    tiles["block"] = (tiles.x // 100000).astype(int).astype(str) + "_" + (tiles.y // 100000).astype(int).astype(str)
    return tiles


def horizontal(tiles, bandwidth):
    held = []
    for (species, block), test in tiles.groupby(["scientificName","block"]):
        train = tiles[(tiles.scientificName == species) & (tiles.block != block)]
        # Remove even adjacent-block tiles whose rectangles overlap or lie within 15 km of the test tiles.
        dx = np.maximum(0, np.maximum(train.west.to_numpy()[:,None] - test.east.to_numpy(),
                                      test.west.to_numpy() - train.east.to_numpy()[:,None]))
        dy = np.maximum(0, np.maximum(train.south.to_numpy()[:,None] - test.north.to_numpy(),
                                      test.south.to_numpy() - train.north.to_numpy()[:,None]))
        train = train[np.hypot(dx,dy).min(axis=1) > 15000]
        assert not train.empty and not set(test.locationID).intersection(train.locationID)
        d = cdist(test[["x","y"]], train[["x","y"]])
        # Equal tile influence after estimating each tile mean; no information from held-out sites.
        weights = np.exp(-0.5 * (d / bandwidth)**2)
        prediction = weights @ train.log_index / weights.sum(axis=1)
        held.append(test.assign(pred_log=prediction, baseline_log=train.log_index.mean(),
                                training_tiles=len(train), nearest_train_km=d.min(axis=1)/1000))
    return pd.concat(held, ignore_index=True)


def vertical():
    observed = []
    swiss = pd.read_csv(TRAIT_DIR / "swiss.csv")
    profiles = pd.read_csv(transfer.PREVIOUS / "profiles.csv")
    nights = pd.read_csv(transfer.PREVIOUS / "belarus_matched_nights.csv").query("structure=='closed canopy'")
    assert nights.date.nunique() == 7 and len(nights) == 21
    for name, code in zip(SPECIES, ["Ppip","Ppyg"]):
        row = swiss[swiss.taxon.eq(name) & swiss.exact].iloc[0]
        observed.append((name,"Aargau",row.closed_low,row.closed_high))
        de = profiles[profiles.species.eq(name.lower().replace(" ","_")) & profiles.forest.eq("Bavarian")]
        for r in de.itertuples():
            observed.append((name,"Bavarian",r.ground,r.canopy))
        summed = nights.groupby("height")[code].sum()
        observed.append((name,"Belarus E1",summed["low"],summed["high"]))
    obs = pd.DataFrame(observed, columns=["species","source","lower","upper"])
    obs["admitted"] = (obs.lower + obs.upper >= 5) & obs.upper.gt(0) & obs.lower.gt(0)
    obs.to_csv(HERE / "height_counts.csv",index=False)
    ratios = []
    for name, group in obs[obs.admitted].groupby("species"):
        local = group.upper / group.lower
        assert len(local) >= 2
        for idx, ratio in local.items():
            ratios.append((name, group.loc[idx,"source"], "direct_ratio", ratio, 1))
        # Equal source weights; published response units differ across surveys.
        ratios.append((name, "continental pooled", "direct_geometric_mean", np.exp(np.log(local).mean()), len(local)))
    eu, kernel = transfer.with_traits(False)
    br, _ = transfer.with_traits(True)
    amana = profiles.query("forest=='Amana'").set_index("species").join(br, how="inner")
    for cutoff in [5,10]:
        train = amana[amana[transfer.score.LAYERS].sum(axis=1) >= cutoff]
        target_names = [s.lower().replace(" ","_") for s in SPECIES]
        test = eu.loc[eu.index.intersection(target_names)]
        assert set(train.index).isdisjoint(test.index)
        for tag, features in [("phylogeny_mass",transfer.MASS),("traits",transfer.FEATURES)]:
            probs = transfer.height_prob(train, test, features, kernel)
            for sp, ratio in zip(test.index, probs[:,2]/probs[:,0]):
                ratios.append((sp.replace("_"," ").capitalize(),"Amana",f"{tag}_{cutoff}",ratio,len(train)))
    r = pd.DataFrame(ratios,columns=["species","source","model","canopy_to_lower","source_units"])
    r.to_csv(HERE / "height_predictions.csv",index=False,float_format="%.10g")
    checks = r[r.model.ne("direct_ratio")].merge(pd.DataFrame({"held_forest":ENGLISH_CHECKS}),how="cross")
    checks["reported_direction"] = "canopy_higher"
    checks["matches_direction"] = checks.canopy_to_lower.gt(1)
    checks.to_csv(HERE / "uk_direction_checks.csv",index=False,float_format="%.10g")
    return r


def export_layers(pred, ratios):
    table = pred.copy()
    table["lower_cv_index"] = np.expm1(table.pred_log)
    wide = ratios[~ratios.model.eq("direct_ratio")].pivot(index="species",columns="model",values="canopy_to_lower")
    table = table.merge(wide, left_on="scientificName",right_index=True,how="left",validate="many_to_one")
    table["upper_europe_scenario"] = table.lower_cv_index * table.direct_geometric_mean
    table["upper_amana_traits_scenario"] = table.lower_cv_index * table.traits_5
    table["upper_amana_phylo_mass_scenario"] = table.lower_cv_index * table.phylogeny_mass_5
    fields = ["locationID","scientificName",*BOX,"sites","point_nights","lower_cv_index","upper_europe_scenario",
              "upper_amana_traits_scenario","upper_amana_phylo_mass_scenario"]
    table[fields].to_csv(HERE / "tile_predictions.csv",index=False,float_format="%.9g")
    transformer = Transformer.from_crs(27700,4326,always_xy=True)
    features = []
    for row in table[fields].to_dict("records"):
        w,s,e,n = [row[k] for k in BOX]
        ring = [transformer.transform(x,y) for x,y in [(w,s),(e,s),(e,n),(w,n),(w,s)]]
        props = {k:v for k,v in row.items() if k not in BOX}
        # The two vertical categories have no common absolute canopy height.
        features.append(dict(type="Feature",geometry=dict(type="Polygon",coordinates=[ring]),
                             properties={k:None if pd.isna(v) else v for k,v in props.items()}))
    with (HERE / "woodland_layers.geojson").open("w",encoding="utf-8") as f:
        json.dump(dict(type="FeatureCollection",features=features),f,allow_nan=False,separators=(",",":"))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Original Forestry Commission CSV to rebuild the input extract")
    args = parser.parse_args()
    if args.source:
        prepare(args.source)
    source = pd.read_csv(HERE / "ground_inputs.csv.gz")
    ratios = vertical()
    scores = []
    for effort in [True,False]:
        tiles = aggregate(source, effort)
        for km in [50,75,100]:
            pred = horizontal(tiles, km*1000)
            for name, frame in pred.groupby("scientificName"):
                spatial = np.mean((frame.pred_log - frame.log_index)**2)**.5
                base = np.mean((frame.baseline_log - frame.log_index)**2)**.5
                scores.append(dict(species=name, effort_weight=effort, bandwidth_km=km, tiles=len(frame),
                                   sites=frame.sites.sum(), blocks=frame.block.nunique(),
                                   baseline_rmse=base, spatial_rmse=spatial, rmse_gain=base-spatial))
            if effort and km == 75:
                export_layers(pred, ratios)
    pd.DataFrame(scores).to_csv(HERE / "spatial_scores.csv",index=False,float_format="%.10g")


if __name__ == "__main__":
    main()
