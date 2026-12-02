"""Recover terminal sister relationships from unpruned PHYLACINE trees and join current distributions."""
import argparse
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
import pandas as pd
from rasterio.io import MemoryFile

HERE = Path(__file__).resolve().parent
NUMBER = rb"([0-9.eE+-]+)"
CHERRY = re.compile(rb"\((\d+):" + NUMBER + rb",(\d+):" + NUMBER + rb"\)")
TREE_FILE = "Data/Phylogenies/Complete_phylogeny.nex"


def dated_pairs(z, living):
    raw = z.read(TREE_FILE)
    assert sha256(raw).hexdigest() == "85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
    trans = raw.split(b"TRANSLATE", 1)[1].split(b";", 1)[0]
    tips = {i: name.decode().lower() for i, name in re.findall(rb"^\s*(\d+)\s+([A-Za-z_]+),?\s*$", trans, re.M)}
    assert len(tips) == 5831 and living <= set(tips.values())
    bat = {i: name for i, name in tips.items() if name in living}
    ages = defaultdict(list)
    ntrees = 0
    for line in raw.splitlines():
        if not line.lstrip().upper().startswith(b"TREE "):
            continue
        ntrees += 1
        for i, ti, j, tj in CHERRY.findall(line):
            if i in bat and j in bat:
                a, b = sorted((bat[i], bat[j]))
                x, y = float(ti), float(tj)
                assert abs(x - y) < .01
                ages[a, b].append((x + y) / 2)
    assert ntrees == 1000
    return ages


def read_ranges(z, names):
    paths = {Path(k).stem.lower(): k for k in z.namelist() if k.startswith("Data/Ranges/Current/") and k.endswith(".tif")}
    rasters = {}
    reference = None
    for sp in sorted(names):
        with MemoryFile(z.read(paths[sp])) as m, m.open() as src:
            grid = (src.crs, src.shape, src.transform)
            if reference is None:
                reference = grid
            assert grid == reference and src.crs.to_epsg() == 6933
            raster = src.read(1) == 1
        rasters[sp] = raster
    return rasters


def main(work):
    with ZipFile(work / "phylacine_release.zip") as z:
        m = pd.read_csv(z.open("Data/Traits/Trait_data.csv"))
        m.index = m["Binomial.1.2"].str.lower()
        m = m[(m["Order.1.2"] == "Chiroptera") & ~m["IUCN.Status.1.2"].isin(["EX", "EP", "EW"])]
        tax = pd.read_csv(z.open("Data/Taxonomy/Synonymy_table_valid_species_only.csv"))
        tax.index = tax["Binomial.1.2"].str.lower()
        ages = dated_pairs(z, set(m.index))
        keep = {pair: t for pair, t in ages.items() if len(t) >= 800}
        species = {s for pair in keep for s in pair}
        assert len(species) == 2 * len(keep)
        rasters = read_ranges(z, species)
    wing = pd.read_csv(work / "optimal_wing/primary_LSA_physical.csv")
    wing.index = wing["scientificName.iucn"].str.lower().str.replace(" ", "_")
    call = pd.read_csv(work / "strata_macro_screen/candidate_table.csv")
    call.index = call.Species.str.strip().str.lower().str.replace(r"\s+", "_", regex=True)
    assert wing.index.is_unique and call.index.is_unique
    rows = []
    for (a, b), t in sorted(keep.items()):
        assert m.loc[a, "Family.1.2"] == m.loc[b, "Family.1.2"]
        ra, rb = rasters[a], rasters[b]
        na, nb, shared = int(ra.sum()), int(rb.sum()), int((ra & rb).sum())
        age05, median, age95 = np.quantile(t, [.05, .5, .95])
        row = dict(a=a, b=b, family=m.loc[a, "Family.1.2"], sister_trees=len(t), age_ma=median,
                   age05_ma=age05, age95_ma=age95, cells_a=na, cells_b=nb, shared=shared,
                   overlap=shared/min(na,nb) if min(na,nb) else np.nan,
                   jaccard=shared/(na+nb-shared) if min(na,nb) else np.nan)
        for label, sp in (("a", a), ("b", b)):
            row["markers_"+label] = tax.loc[sp, "Markers"]
            row["mass_"+label] = m.loc[sp, "Mass.g"]
            for var in ["AR", "WL_N_m2"]:
                row[var+"_"+label] = wing.loc[sp,var] if sp in wing.index else np.nan
            for var, old in [("PF","PF"),("duration","Call  Dur"),("Band","Band")]:
                row[var+"_"+label] = call.loc[sp,old] if sp in call.index else np.nan
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(HERE / "sisters.csv", index=False, float_format="%.10g")
    print(len(m), "living bat tips;", len(table), "non-overlapping pairs retained")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work", type=Path)
    main(ap.parse_args().work)
