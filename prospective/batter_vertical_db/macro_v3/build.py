"""Build the expanded SQLite from pinned source bytes. Run from any directory."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
import pandas as pd
import requests

from phylogeny import integrate


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = HERE.parent / "batter_vertical_db_v2.sqlite"
BASE_HASH = "74a0462ab0bc8b79ea3ba26ed77d02fa0c0aa63de26f14174bdd9e51e8be117f"
ARCHIVES = {
    "ranges": ("15909063358", "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f"),
    "strategy": ("15911455028", "320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a"),
    "atlas": ("15977111477", "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1"),
    "native": ("15686265288", "c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3"),
    "positions": ("16023637105", "3e2476e5be60cde7370da6094067ad52792e49d9bb2a6ff7c0b76a8c010e9636"),
}
INTAKE = "e2ad5ddc0f671bf18ce5808e83c07a4174252d3d"
CONENNA = ("https://datadryad.org/api/v2/versions/101745/download",
           "5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023")


def digest(data):
    return sha256(data).hexdigest()


def checked(data, expected):
    if digest(data) != expected:
        raise ValueError(f"Source hash differs from {expected}")
    return data


class Inputs:
    def __init__(self, cache):
        self.cache = cache
        self.manifest = []

    def record(self, name, locator, data, container_hash=None):
        self.manifest.append((name, locator, digest(data), len(data), container_hash))
        return data

    def member(self, key, name):
        aid, expected = ARCHIVES[key]
        path = self.cache / ("gedi_absolute_profiles.zip" if key == "native" else f"{aid}.zip")
        if not path.exists():
            raw = subprocess.check_output(["gh", "api", f"repos/zuizui0223/batter/actions/artifacts/{aid}/zip"])
            path.write_bytes(checked(raw, expected))
        with ZipFile(BytesIO(checked(path.read_bytes(), expected))) as archive:
            return self.record(name, f"github:zuizui0223/batter:artifact/{aid}/{name}", archive.read(name), expected)

    def csv(self, key, name, **opts):
        return pd.read_csv(BytesIO(self.member(key, name)), compression="gzip" if name.endswith(".gz") else None, **opts)

    def git_csv(self, name):
        ref = INTAKE + ":prospective/integrated_3d_sdm/" + name
        raw = subprocess.check_output(["git", "-C", str(ROOT), "show", ref])
        return pd.read_csv(BytesIO(self.record(name, ref, raw)))

    def conenna(self):
        url, expected = CONENNA
        path = self.cache / "conenna.csv"
        if not path.exists():
            response = requests.get(url, timeout=90)
            response.raise_for_status()
            with ZipFile(BytesIO(response.content)) as archive:
                path.write_bytes(checked(archive.read("conenna_et_al_2021_trait_data_csv.csv"), expected))
        raw = checked(path.read_bytes(), expected)
        return pd.read_csv(BytesIO(self.record(path.name, url, raw)), encoding="cp1252")


def write_frame(db, name, frame, key=None):
    frame.to_sql(name, db, index=False, if_exists="fail", chunksize=5000)
    if key:
        db.execute(f"CREATE UNIQUE INDEX {name}_key ON {name} ({key})")


def grids(db, src):
    cat = src.csv("atlas", "source_taxon_catalogue.csv")
    atlas = src.csv("atlas", "global_native_parent_atlas.csv.gz")
    parent = src.csv("atlas", "forest_foliage_profiles.csv.gz")
    with np.load(BytesIO(src.member("ranges", "all_bat_range_cache.npz"))) as r:
        cat = cat.set_index("species").loc[r["names"]].reset_index()
        assert np.array_equal(cat.family, r["family"]) and np.array_equal(cat.genus, r["genus"])
        shape = tuple(map(int, r["shape"]))
        transform = r["transform"]
        mapped = np.unpackbits(r["packed"], axis=1, count=int(np.prod(shape)))
        assert np.array_equal(mapped.sum(axis=1), cat.positive_range_cell_count)
        cat.insert(0, "taxon_id", np.arange(len(cat)))
        write_frame(db, "map_species", cat, "taxon_id")
        db.execute("CREATE UNIQUE INDEX species_map_name ON map_species(species)")
        write_frame(db, "map_grid", atlas, "parent_id")
        db.execute("""CREATE TABLE map_membership(taxon_id INTEGER REFERENCES map_species(taxon_id),
                      parent_id INTEGER REFERENCES map_grid(parent_id),PRIMARY KEY(taxon_id,parent_id)) WITHOUT ROWID""")
        db.executemany("INSERT INTO map_membership VALUES(?,?)", zip(*(a.tolist() for a in np.nonzero(mapped))))
        db.execute("CREATE INDEX membership_grid ON map_membership(parent_id,taxon_id)")
        db.execute("CREATE TABLE grid_geometry(grid TEXT PRIMARY KEY,epsg INT,shape_json TEXT,affine_json TEXT)")
        db.execute("INSERT INTO grid_geometry VALUES(?,?,?,?)", ("range", int(r["epsg"]), json.dumps(shape), json.dumps(transform.tolist())))
    strategy = pd.DataFrame(json.loads(src.member("strategy", "strategy_source_mapping.json")))
    strategy[["plant", "vertebrate", "invertebrate"]] = pd.DataFrame(strategy.pop("diet").tolist())
    strategy["flags"] = strategy["flags"].map(lambda x: json.dumps(x, sort_keys=True))
    assert strategy.species.is_unique and set(strategy.species) <= set(cat.species)
    write_frame(db, "map_strategy", strategy, "species")
    write_frame(db, "foliage_parent", parent, "parent_id")
    with np.load(BytesIO(src.member("native", "gedi_absolute_profiles.npz"))) as n:
        a, _, x0, _, e, y0 = n["transform"]
        ga, _, gx0, _, ge, gy0 = transform
        cols = np.floor((x0 + (n["col"] + .5) * a - gx0) / ga).astype(int)
        rows = np.floor((y0 + (n["row"] + .5) * e - gy0) / ge).astype(int)
        assert int(n["epsg"]) == 6933 and n["valid"].all() and n["complete"].all()
        assert ((rows >= 0) & (rows < shape[0]) & (cols >= 0) & (cols < shape[1])).all()
        assert np.array_equal(n["height_edges_m"], np.arange(0,81,5))
        assert np.equal(n["count"], n["count"].astype(int)).all()
        profile = pd.DataFrame({"row":n["row"], "col":n["col"], "region":n["regions"][n["region"]],
                                "parent_id":rows * shape[1] + cols, "foliage_center_m":n["foliage_center_m"],
                                "integrated_density_index":n["integrated_density_index"], "effective_bins":n["effective_bins"]})
        bands = []
        for k in range(16):
            profile[f"p{k}"] = n["mean_PAVD"][:, k]
            profile[f"n{k}"] = n["count"][:, k].astype(int)
            bands.append(f"SELECT row,col,region,parent_id,{5*k} height_lo_m,{5*k+5} height_hi_m,p{k} pavd,n{k} shots FROM foliage_native")
        write_frame(db, "foliage_native", profile, "row,col")
        db.execute("CREATE INDEX native_parent ON foliage_native(parent_id)")
        db.execute("CREATE VIEW foliage_native_band AS " + " UNION ALL ".join(bands))
        db.execute("INSERT INTO grid_geometry VALUES(?,?,?,?)", ("gedi",int(n["epsg"]),json.dumps(n["shape"].tolist()),json.dumps(n["transform"].tolist())))


def observations(db, src):
    ledger = src.git_csv("observation_rows.csv")
    write_frame(db, "height_source_ledger", ledger)
    san = src.git_csv("U4A_san_rafael_counts.csv")
    layers = list("ABCD")
    assert san.source_label.is_unique and (san[layers].sum(axis=1) == san.table3_total).all()
    assert san[layers].sum().tolist() == [100,153,111,84]
    rows = san.melt(id_vars="source_label", value_vars=layers, var_name="stratum", value_name="count")
    lower = rows.stratum.map(dict(zip(layers, [0.5,3,5.5,8])))
    rows = rows.assign(methods_lo_m=lower, methods_hi_m=lower+2.5, table_lo_m=lower-0.5, table_hi_m=lower+2)
    write_frame(db, "san_rafael_capture", rows, "source_label,stratum")
    db.execute("""CREATE VIEW capture_strata_v3 AS SELECT * FROM capture_strata UNION ALL
        SELECT 'SanRafael|capture|pooled','SanRafael','pooled',lower(replace(source_label,' ','_')),
        stratum,count,methods_lo_m,methods_hi_m,1,NULL,'four_low_net_bands_nominal',
        'U4A_san_rafael_counts.csv','U4A_PROTOCOL.md' FROM san_rafael_capture""")
    pos = src.csv("positions", "barre_source.csv", sep=";", decimal=",")
    keep = ["id_site","typeSite","date","time","Trajectory_identifier","Species_corrected","guild",
            "x (m)","y (m)","z (m)","-dz (m)","+dz (m)"]
    points = pos[keep].copy()
    points.columns = ["site","site_type","date","time","track","taxon_code","guild","x_m","y_m","z_m","z_lo_m","z_hi_m"]
    for c in ["x_m","y_m","z_m","z_lo_m","z_hi_m"]:
        points[c] = pd.to_numeric(points[c].astype(str).str.replace(",","."),errors="raise")
    buzz = pd.to_numeric(pos.buzz_proba.astype(str).str.replace(",","."),errors="coerce")
    points["buzz_score"] = buzz.where(buzz.between(0,1))
    points.insert(0,"source_row",np.arange(2,len(points)+2))
    write_frame(db, "array_positions", points, "source_row")
    traits = src.conenna()
    traits["species"] = traits.Binomial2019.str.strip().str.lower().str.replace(" ","_",regex=False)
    write_frame(db, "conenna_traits", traits, "species")
    db.execute("""CREATE VIEW macro_species_support AS SELECT m.*,s.stratum,s.plant,s.vertebrate,s.invertebrate,
          s.exact_iucn,s.no_split,t.in_layer_inventory,t.has_positive_layer_record,
          c."peak.f" conenna_peak_f,c.duration conenna_duration,c."aspect.ratio" conenna_ar
          FROM map_species m LEFT JOIN map_strategy s USING(species)
          LEFT JOIN taxon_scope t USING(species) LEFT JOIN conenna_traits c USING(species)""")


def build(cache, bundle, tree_archive=None):
    cache.mkdir(parents=True,exist_ok=True)
    checked(BASE.read_bytes(), BASE_HASH)
    output = cache / "batter_vertical_db_v3.sqlite"
    tmp = output.with_suffix(".building")
    shutil.copyfile(BASE,tmp)
    src = Inputs(cache)
    with sqlite3.connect(tmp) as db:
        db.execute("PRAGMA foreign_keys=ON")
        grids(db,src)
        observations(db,src)
        integrate(db,src,tree_archive)
        db.execute("CREATE TABLE macro_sources(name TEXT PRIMARY KEY, locator TEXT,sha256 TEXT,bytes INTEGER,container_sha256 TEXT)")
        db.executemany("INSERT INTO macro_sources VALUES(?,?,?,?,?)",src.manifest + [(BASE.name,"../"+BASE.name,BASE_HASH,BASE.stat().st_size,None)])
        db.execute("PRAGMA user_version=3")
        assert db.execute("PRAGMA integrity_check").fetchone() == ("ok",)
        assert not db.execute("PRAGMA foreign_key_check").fetchall()
    db.close()
    tmp.replace(output)
    member = ZipInfo(output.name, (2026,12,7,0,0,0))
    member.compress_type = ZIP_DEFLATED
    bundle.parent.mkdir(parents=True,exist_ok=True)
    packing = bundle.with_suffix(".packing")
    with ZipFile(packing,"w") as archive:
        archive.writestr(member,output.read_bytes())
    packing.replace(bundle)
    print(output, output.stat().st_size, digest(output.read_bytes()))
    print(bundle, bundle.stat().st_size, digest(bundle.read_bytes()))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache",type=Path)
    p.add_argument("--bundle",type=Path,default=HERE / "batter_vertical_db_v3.sqlite.zip")
    p.add_argument('--tree-archive',type=Path)
    args = p.parse_args()
    build(args.cache, args.bundle, args.tree_archive)
