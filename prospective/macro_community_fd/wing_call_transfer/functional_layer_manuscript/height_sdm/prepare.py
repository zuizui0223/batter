"""Build the model roster and geographic inputs from pinned public maps."""
import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from pyproj import Transformer
from rasterio.io import MemoryFile
from rasterio.windows import Window

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
CLIMATE = BASE / "resource_climate_layers/climate_grid.npz"
RANGE_HASH = "6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
TILE_HASH = ["481d86359131fc2f2b424c418e4b0aac6712de087c03cea38ca3eaf130f63e54",
             "0891c3d88adbe36b0bf1c99164a24363b2aff84b75a9afacb8948d08592f06d3",
             "6a7aea6ff9703b401b94b9c8d464b7a254a92a36a5e0684f9a27008da798719d",
             "a9d7eb6c569575d8bf96eaa388a4215a36d5e87079834de81b5b057afa6b954d"]
REGIONS = {"Europe": (-12, 40, 35, 72), "South_America": (-90, -30, -60, 15)}
CRS = "EPSG:6933"


def field():
    profiles = pd.read_csv(BASE / "multicontinent_strata_profiles/profiles.csv")
    german = pd.read_csv(BASE / "multicontinent_strata_profiles/germany_instrument_heights_m.csv")
    records = []

    def add(forest, species, counts, heights, effort):
        # Publish all components of each quadrature/empirical design, not fictitious point heights.
        for level, (n, z, e) in enumerate(zip(counts, heights, effort, strict=True)):
            records.append(dict(forest=forest, species=species, level=level, count=int(n), effort=e,
                                heights_m="|".join(f"{x:g}" for x in np.atleast_1d(z))))

    for row in profiles.itertuples():
        brazil = row.forest == "Amana"
        heights = [2, 17, 24] if brazil else [german[x].tolist() for x in german]
        add(row.forest, row.species, [row.ground, row.subcanopy, row.canopy], heights,
            [4175, 4506, 4649] if brazil else [1, 1, 1])
    bd = pd.read_csv(BASE / "structure_height_transfer/bdffp.csv")
    for row in bd.itertuples():
        add("BDFFP", row.taxon.lower().replace(" ", "_"), [row.primary_low, row.primary_high],
            [np.arange(.5, 10), 30], [1, 1])
    for row in pd.read_csv(BASE / "structure_height_transfer/swiss.csv").query("exact").itertuples():
        add("Aargau", row.taxon.lower().replace(" ", "_"), [row.closed_low, row.closed_high],
            [1.35, 18.9], [1, 1])
    plank = pd.read_csv(BASE / "multicontinent_observed_strata/records.csv").query("study=='Plank'")
    for row in plank.itertuples():
        add("Thayatal", row.species, [row.lower, row.upper], [2.3, 13.9], [1, 1])
    be = pd.read_csv(BASE / "multicontinent_strata_profiles/belarus_matched_nights.csv")
    be = be[be.structure == "closed canopy"]
    assert len(be) == 21 and not be.duplicated(["date", "height"]).any()
    # Explicit single-species codes defined in original receipt/multicontinent_strata_profiles/belarus.py.
    codes = dict(Pnat="pipistrellus_nathusii", Ppyg="pipistrellus_pygmaeus", Vmur="vespertilio_murinus",
                 Mnat="myotis_nattereri", Mdas="myotis_dasycneme", Bbar="barbastella_barbastellus",
                 Mdau="myotis_daubentonii", Ppip="pipistrellus_pipistrellus", Enil="eptesicus_nilssonii",
                 Nlei="nyctalus_leisleri", Nnoc="nyctalus_noctula", Eser="eptesicus_serotinus",
                 Malc="myotis_alcathoe")
    assert be.groupby("height").size().eq(7).all() and be[list(codes)].notna().all().all()
    for code, species in codes.items():
        add("Belarus_E1", species, be.groupby("height")[code].sum().loc[["low","mid","high"]],
            [3, 11, 19], [7, 7, 7])
    f = pd.DataFrame(records)
    sizes = f.groupby(["species","forest"])["count"].agg(["sum","size"]).query("sum>=5").reset_index()
    eligible = sizes.groupby("species").agg(forests=("forest","size"), levels=("size","max"))
    eligible = eligible.query("forests>=2 and levels>=3")
    return f.merge(sizes[["species","forest"]], validate="many_to_one").query("species in @eligible.index").copy()


def canopy(tiles, transform, shape):
    """Area-weight native pixel centres on the equal-area grid, partitioning the tile seams."""
    xy = Transformer.from_crs(4326, CRS, always_xy=True)
    total, woody, heights = np.zeros((3, np.prod(shape)))
    for tile, digest in enumerate(TILE_HASH, 1):
        path = tiles / f"{tile}.tif"
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected canopy tile {tile}")
        with rasterio.open(path) as src:
            lon = src.transform.c + (np.arange(src.width) + .5) * src.transform.a
            lat = src.transform.f + (np.arange(src.height) + .5) * src.transform.e
            east = tile in (2, 3)
            north = tile in (1, 2)
            cols = np.floor((xy.transform(lon, np.zeros_like(lon))[0] - transform.c)/transform.a).astype(int)
            rows = np.floor((xy.transform(np.zeros_like(lat), lat)[1] - transform.f)/transform.e).astype(int)
            # Read a small halo beyond each geographic domain so edge cells have complete denominators.
            for left, right, bottom, top in REGIONS.values():
                ci = np.flatnonzero((lon >= left-2) & (lon <= right+2) & ((lon>=0)==east))
                ri = np.flatnonzero((lat >= bottom-3) & (lat <= top+3) & ((lat>=0)==north)
                                   & (rows >= 0) & (rows < shape[0]))
                if not len(ci) or not len(ri):
                    continue
                for start in range(0, len(ri), 128):
                    rr = ri[start:start+128]
                    arr = src.read(1, window=Window(ci[0],rr[0],len(ci),len(rr)))
                    cell = (rows[rr,None]*shape[1]+cols[ci]).ravel()
                    weight = np.broadcast_to(np.cos(np.deg2rad(lat[rr,None])),arr.shape).ravel()
                    valid = (np.isfinite(arr) & (arr >= 5)).ravel()
                    total += np.bincount(cell,weight,minlength=len(total))
                    woody += np.bincount(cell[valid],weight[valid],minlength=len(total))
                    heights += np.bincount(cell[valid],weight[valid]*arr.ravel()[valid],minlength=len(total))
    def ratio(a,b):
        return np.divide(a,b,out=np.full_like(a,np.nan),where=b>0).reshape(shape)
    return ratio(heights,woody),ratio(woody,total)


def main(ranges, tiles):
    if sha256(ranges.read_bytes()).hexdigest()!=RANGE_HASH:
        raise ValueError("Unexpected PHYLACINE archive")
    assert sha256(CLIMATE.read_bytes()).hexdigest()=="1a13003726d9d1529d2ccd3513750d969b8620eadf6cab1ad76a21d57a374234"
    with np.load(CLIMATE) as z:
        transform, shape = Affine(*z["transform"]), z["temp"].shape
    height, fraction = canopy(tiles, transform, shape)
    f = field()
    names = sorted(f.species.unique())
    masks = []
    with ZipFile(ranges) as archive:
        available = {Path(k).stem.lower():k for k in archive.namelist()
                     if k.startswith("Data/Ranges/Current/") and k.endswith(".tif")}
        for name in names:
            with MemoryFile(archive.read(available[name])) as mem, mem.open() as src:
                assert src.crs.to_epsg()==6933 and src.shape==shape and src.transform==transform
                masks.append(src.read(1,masked=True).filled(0)==1)
    sites = pd.read_csv(BASE / "resource_climate_layers/field.csv").query("method=='acoustic'")
    loc = sites[["forest","lon","lat"]].drop_duplicates()
    f = f.merge(loc,validate="many_to_one")
    xy = Transformer.from_crs(4326,CRS,always_xy=True)
    rows, cols = rasterio.transform.rowcol(transform,*xy.transform(f.lon.to_numpy(),f.lat.to_numpy()))
    f["canopy_m"] = height[rows,cols]
    f["woody_fraction"] = fraction[rows,cols]
    f["region"] = np.where(f.forest.isin(["Amana","BDFFP"]),"South_America","Europe")
    assert np.isfinite(f.canopy_m).all() and f.effort.gt(0).all()
    f.sort_values(["forest","species","level"]).to_csv(HERE/"observations.csv",index=False,float_format="%.10g")
    np.savez_compressed(HERE/"map_inputs.npz",height=height.astype("f4"),fraction=fraction.astype("f4"),
                        names=np.array(names),ranges=np.array(masks))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("ranges",type=Path)
    parser.add_argument("tiles",type=Path)
    args=parser.parse_args()
    main(args.ranges,args.tiles)
