"""Extract paired forest profiles from the frozen GEDI V95B artifact."""
from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from affine import Affine
from pyproj import Transformer

OUT = Path(__file__).resolve().parent
BASE = OUT.parent.parent
PROFILE_HASH = "1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"
RECEIPT_HASH = "d04d0dafbadc6fb526bef11c4cc31852b41fa1bf125bb783a5cd2c6c2b827b7c"


def write(table, name):
    compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
    table.to_csv(OUT/name, index=False, float_format="%.12g", lineterminator="\n", compression=compression)


def relative(profile, lower, upper):
    lo, hi = np.mean(profile[lower]), np.mean(profile[upper])
    return (hi-lo)/(hi+lo) if hi+lo > 0 else np.nan


def extract(archive):
    with ZipFile(archive) as z:
        raw = z.read("gedi_absolute_profiles.npz")
        assert sha256(raw).hexdigest() == PROFILE_HASH
        assert sha256(z.read("receipt.json")).hexdigest() == RECEIPT_HASH
    survey = pd.read_csv(BASE/"sdm_forest_inputs.csv")
    cells, sites = [], []
    with np.load(BytesIO(raw)) as d:
        trans = Affine(*d["transform"])
        assert int(d["epsg"]) == 6933 and np.array_equal(d["height_edges_m"], np.arange(0,81,5))
        rc = list(zip(d["row"], d["col"]))
        lookup = {key: i for i, key in enumerate(rc)}
        assert len(rc) == len(lookup)
        density, count = d["mean_PAVD"], d["count"]
        ok = d["complete"] & d["valid"].all(axis=1) & (count >= 10).all(axis=1)
        assert np.isfinite(density[ok]).all() and (density[ok] >= 0).all()
        proj = Transformer.from_crs(4326, 6933, always_xy=True)
        for s in survey.itertuples():
            x, y = proj.transform(s.lon, s.lat)
            c, r = map(int, np.floor((~trans)*(x,y)))
            xc, yc = trans*(c+.5,r+.5)
            members = []
            for dr in range(-1,2):
                for dc in range(-1,2):
                    key = (r+dr,c+dc)
                    i = lookup.get(key)
                    if i is not None and ok[i]:
                        members.append(i)
                        for h, (v, n) in enumerate(zip(density[i], count[i])):
                            cells.append((s.forest,*key,dr,dc,h*5,h*5+5,v,n))
            core = lookup.get((r,c))
            supported = core is not None and ok[core]
            near = density[members].mean(axis=0) if len(members) >= 3 else None
            main, alt, local = np.nan, np.nan, np.nan
            if supported:
                main = relative(density[core], [0,1], [3,4])
                alt = relative(density[core], [0], [2])
            if near is not None:
                local = relative(near, [0,1], [3,4])
            sites.append((s.forest,s.lat,s.lon,r,c,np.hypot(x-xc,y-yc)/1000,
                          bool(supported),len(members),main,alt,local))
    write(pd.DataFrame(cells, columns="forest row col dr dc lower_m upper_m pavd count".split()),
          "source_cells.csv.gz")
    write(pd.DataFrame(sites, columns=("forest lat lon row col center_projected_km containing_complete "
                                      "complete_in_3x3 profile alternative neighborhood").split()), "sites.csv")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("archive", type=Path)
    extract(parser.parse_args().archive)
