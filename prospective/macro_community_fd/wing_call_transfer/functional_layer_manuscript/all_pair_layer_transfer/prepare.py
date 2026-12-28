"""Assemble unique field panels and rebuild their dated-tree and climate metadata."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from rasterio.io import MemoryFile

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
BASE = PAPER.parent
SISTERS = BASE / "sister_vertical_contact"
sys.path.insert(0, str(SISTERS))
from predict import captures
sys.path.insert(0, str(SISTERS / "field"))
from extract_pairs import species_id
sys.path.insert(0, str(BASE / "sister_species_layers"))
from dated_layers import extract

# Additional literal spellings/genus combinations from the three Latin American primary tables.
# No changes between modern populations historically lumped under a single name.
ALIASES = {"artibeus_anderseni":"dermanura_anderseni", "artibeus_gnomus":"dermanura_gnoma",
           "artibeus_cinereus":"dermanura_cinerea", "mesophylla_macconelli":"mesophylla_macconnelli",
           "vampiressa_bidens":"vampyriscus_bidens", "vampyressa_bidens":"vampyriscus_bidens",
           "vampiressa_pusilla":"vampyressa_pusilla", "tonatia_silvicola":"lophostoma_silvicolum",
           "tonatia_brasiliense":"lophostoma_brasiliense", "tonatia_schulzi":"lophostoma_schulzi",
           "desmalopex_leucopterus":"pteropus_leucopterus"}
COLUMNS = ["forest", "method", "condition", "species", "low", "high", "effort_ratio", "source"]


def field():
    base = captures().assign(method="capture", condition="pooled", source="archived_exact_capture")
    sound = pd.read_csv(PAPER / "field.csv").query("method=='acoustic'").assign(condition="pooled")
    italy = pd.read_csv(PAPER / "acoustic_resource_validation/italy_passes.csv").query("exact_species").copy()
    italy["species"] = italy.taxon.str.lower().str.replace(" ", "_")
    italy = italy.groupby(["species", "layer"]).passes.sum().unstack().rename(
        columns={"ground":"low", "canopy":"high"}).reset_index()
    italy = italy.assign(forest="Apennines", method="acoustic", condition="pooled",
                        effort_ratio=1., source="italy_passes")
    parts = [base[COLUMNS], sound[COLUMNS], italy[COLUMNS]]
    for name, file, conditions in [
        ("Rio_Itaya", "itaya_table2.csv", {"pooled":1.}),
        ("Madre_Selva", "madre_selva_table4.csv", {"pooled":1.}),
        ("Pinkaiti", "pinkaiti_table1.csv", {"logged":222/792, "unlogged":309/994.5})]:
        tab = pd.read_csv(SISTERS / "field" / file)
        for condition, effort in conditions.items():
            part = tab.rename(columns={condition+"_low":"low", condition+"_high":"high"})
            parts.append(part.assign(method="capture", forest=name, condition=condition,
                                     effort_ratio=effort, source=file)[COLUMNS])
    extra = pd.read_csv(HERE / "new_forests/captures.csv")
    assert not set(extra.forest) & set(pd.concat(parts).forest)
    parts.append(extra.assign(condition="pooled", method="capture")[COLUMNS])
    data = pd.concat(parts, ignore_index=True)
    data["source_species"] = data.species
    data["species"] = data.species.map(species_id).replace(ALIASES)
    assert not data.duplicated(["method","forest","condition","species"]).any()
    present = data[["low","high"]].dropna().to_numpy()
    assert np.all((present >= 0) & (present == present.astype(int)))
    assert (data.groupby(["method","forest","condition"]).effort_ratio.nunique() == 1).all()
    data["records"] = data.low + data.high
    return data.sort_values(["method","forest","condition","species"]).reset_index(drop=True)


def horizontal(work, data, names):
    # Same global decile grid as the manuscript. Climate distributions use occupied
    # range-map cells. No inference of local occupancy from these range summaries.
    with np.load(BASE / "resource_climate_layers/climate_grid.npz") as g:
        temp, rain = g["temp"], np.log1p(g["rain"])
        transform = g["transform"]
    valid = np.isfinite(temp) & np.isfinite(rain)
    classes = [np.searchsorted(np.quantile(v[valid], np.arange(1,10)/10), v, side="right")
               for v in (temp, rain)]
    grid = classes[0]*10 + classes[1]
    masks, hist = {}, {}
    with ZipFile(work / "phylacine_release.zip") as z:
        paths = {Path(p).stem.lower():p for p in z.namelist()
                 if p.startswith("Data/Ranges/Current/") and p.endswith(".tif")}
        for name in names:
            key = "pipistrellus_subflavus" if name == "perimyotis_subflavus" else name
            if key not in paths:
                continue
            with MemoryFile(z.read(paths[key])) as mem, mem.open() as ds:
                assert ds.crs.to_epsg()==6933 and ds.shape==grid.shape and np.allclose(tuple(ds.transform)[:6], transform[:6])
                m = ds.read(1, masked=True).filled(0)==1
            if not (valid & m).any():
                continue
            masks[name] = m
            freq = np.bincount(grid[m & valid], minlength=100)
            hist[name] = freq / freq.sum()
    keys = sorted({pair for _,g in data[data.records.ge(5)].groupby(["method","forest","condition"])
                   for pair in combinations(sorted(set(g.species) & set(hist)),2)})
    rows = [(a,b,np.minimum(hist[a],hist[b]).sum(),np.logical_and(masks[a],masks[b]).sum()
             / np.logical_or(masks[a],masks[b]).sum()) for a,b in keys]
    pd.DataFrame(rows, columns=["a","b","climate_D","range_Jaccard"]).to_csv(
        HERE / "horizontal.csv",index=False,float_format="%.10g")


def run(work):
    data = field()
    target = HERE / "node_ages.npz"
    extract(work, data.loc[data.records >= 5,"species"], target)
    with np.load(target) as archive:
        names = archive["names"].tolist()
    data["tree_match"] = data.species.isin(names)
    data.to_csv(HERE/"field_inventory.csv",index=False,float_format="%.11g")
    horizontal(work, data, names)
    print(data[data.records.ge(5)].groupby(["method","tree_match"]).size())


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("work", type=Path, help="directory containing the original phylacine_release.zip")
    run(p.parse_args().work)
