"""Build the v2 SQLite release from immutable Git inputs with Python and NumPy."""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import sqlite3
import subprocess
import tempfile
import zipfile
from contextlib import closing
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEFAULT = HERE / "batter_vertical_db_v2.sqlite"
PR104 = "68d0018429e639c0874f9a6812b8eeab12104ad1"
SDM = "e2ad5ddc0f671bf18ce5808e83c07a4174252d3d"
VOICE = "prospective/voice_vegetation_validation/"
SAME = "prospective/el_vertical_niche_turnover/same_strategy_forest/"
PLANT = "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/"
# source_id: commit, path, SHA-256, description
INPUTS = {
    "v1_archive": (
        "298377978b880bc19ebdc5b19aa80eb09d5fea6d",
        VOICE + "database_replay/inputs/batter_vertical_db_v1.zip",
        "3b3fa6acf702a7445ba1e6297ae200a192f3200b9a45b1fc711716d5380a81d8",
        "Frozen v1 SQLite and table exports",
    ),
    "reported_strategy": (
        PR104,
        SAME + "reported_strategy.csv",
        "5b4c156a5bd7a93878ef2501b3567e1fb7c09c041e97db948b7233e95fc1f9bc",
        "COMBINE reported strategy and split-source flag used by PR 104",
    ),
    "sdm_rows": (
        SDM,
        "prospective/integrated_3d_sdm/observation_rows.csv",
        "36a4d5e9b72ee210464af647794f4178e8694f43f8ce1c3d3bf0c7836980d83a",
        "Campaign and sampling geometry ledger",
    ),
    "southern_counts": (
        SDM,
        PLANT + "southern_tables.csv",
        "9d56c3959eb7ccd7b812622bb6023155cfd1d18b93bbcd5293fe4932101105ed",
        "Transcribed capture counts, BJAER 22981 Table 2",
    ),
    "salto_counts": (
        SDM,
        PLANT + "resource_reversal/salto_captures.csv",
        "45039af2f2b1a9356232d4b1b52141e1f69c25e76a14d472262ab94e884ef358",
        "Transcribed capture counts and net effort, Salto Morato",
    ),
    "acoustic_gedi": (
        "2dd5a11e03237d704bb1c1cc8e951b5351794640",
        VOICE + "outputs/acoustic_site_profiles.csv",
        "d5cf4762a60478807878fb11e5e37bd27f897a6c8a5fc7e0f12a5b5198cf5892",
        "GEDI grid profiles at archived acoustic forest coordinates",
    ),
    "gedi_audit": (
        "4045d2be86632b0337dcb0ce140bfafec40fe64f",
        VOICE + "database_replay/audits/acoustic_profile_join_candidates.csv",
        "d6bbed18847844818822a7be976cd263398b5a8cd0cfde121e877dc0e7f194ef",
        "Independent archived index and overlap check",
    ),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def git_bytes(ref):
    return subprocess.check_output(["git", "-C", str(REPO), "cat-file", "blob", ref])


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read_sources():
    data, ledger = {}, []
    for sid, (rev, path, expected, description) in INPUTS.items():
        raw = git_bytes(rev + ":" + path)
        require(digest(raw) == expected, f"Source checksum mismatch: {sid}")
        blob = subprocess.check_output(
            ["git", "-C", str(REPO), "rev-parse", rev + ":" + path], text=True
        ).strip()
        data[sid] = raw
        ledger.append((sid, "zuizui0223/batter", rev, path, blob, expected, len(raw), description))
    return data, ledger


def rows(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))


# V1 column names/types are inherited; identifiers from SQLite are always quoted.
KEYS = {
    "sources": ("source_id",),
    "sites": ("forest",),
    "species": ("species",),
    "panels": ("panel_id",),
    "layer_counts": ("row_id",),
    "multistratum_counts": ("forest", "condition", "species"),
    "traits_long": ("species", "trait", "source_id"),
    "traits_primary": ("species", "trait"),
    "trait_conflicts": ("species", "trait"),
    "taxon_crosswalk": ("species",),
    "phylo_pairs": ("tree_set", "species_a", "species_b"),
    "qa": ("check",),
    "todo": ("table", "missing"),
}
RULES = {
    "species": ["FOREIGN KEY(species) REFERENCES taxa"],
    "panels": [
        "FOREIGN KEY(forest) REFERENCES sites",
        "UNIQUE(forest,method,condition)",
        "UNIQUE(panel_id,forest,method,condition,effort_ratio)",
        "CHECK(effort_ratio>0)",
    ],
    "layer_counts": [
        "FOREIGN KEY(panel_id,forest,method,condition,effort_ratio) REFERENCES panels(panel_id,forest,method,condition,effort_ratio)",
        "FOREIGN KEY(species) REFERENCES species",
        "FOREIGN KEY(source_id) REFERENCES sources",
        "UNIQUE(panel_id,species)",
        (
            "CHECK((counts_missing=1 AND low IS NULL AND high IS NULL AND records IS NULL) OR "
            "(counts_missing=0 AND low IS NOT NULL AND high IS NOT NULL AND records IS NOT NULL AND low>=0 AND high>=0 AND records=low+high))"
        ),
    ],
    "multistratum_counts": [
        "FOREIGN KEY(forest) REFERENCES sites",
        "FOREIGN KEY(species) REFERENCES species",
        "FOREIGN KEY(source_id) REFERENCES sources",
    ],
    "traits_long": ["FOREIGN KEY(species) REFERENCES taxa", "FOREIGN KEY(source_id) REFERENCES sources"],
    "traits_primary": ["FOREIGN KEY(species,trait,source_id) REFERENCES traits_long"],
    "trait_conflicts": [
        "FOREIGN KEY(species,trait) REFERENCES traits_primary",
        "FOREIGN KEY(source_id) REFERENCES sources",
    ],
    "taxon_crosswalk": ["FOREIGN KEY(species) REFERENCES species"],
    "phylo_pairs": [
        "FOREIGN KEY(species_a) REFERENCES species",
        "FOREIGN KEY(species_b) REFERENCES species",
        "CHECK(species_a<species_b AND age_q025_ma<=age_median_ma AND age_median_ma<=age_q975_ma)",
    ],
}
REQUIRED = {
    "panels": {"forest", "method", "condition", "effort_ratio"},
    "layer_counts": {
        "panel_id",
        "forest",
        "method",
        "condition",
        "effort_ratio",
        "species",
        "source_id",
        "counts_missing",
    },
    "traits_primary": {"source_id"},
    "multistratum_counts": {"source_id"},
    "trait_conflicts": {"source_id"},
}


def quoted(name):
    return '"' + name.replace('"', '""') + '"'


def import_legacy(db):
    db.execute("CREATE TABLE taxa (species TEXT PRIMARY KEY NOT NULL)")
    db.execute("INSERT INTO taxa SELECT species FROM v1.species UNION SELECT species FROM v1.traits_long")
    for table, key in KEYS.items():
        columns = []
        for _, name, dtype, *_ in db.execute(f"PRAGMA v1.table_info({table})"):
            required = name in key or name in REQUIRED.get(table, set())
            columns.append(quoted(name) + " " + dtype + (" NOT NULL" if required else ""))
        primary = "PRIMARY KEY (" + ",".join(map(quoted, key)) + ")"
        definitions = columns + [primary] + RULES.get(table, [])
        db.execute(f"CREATE TABLE {table} (" + ",".join(definitions) + ")")
        db.execute(f"INSERT INTO {table} SELECT * FROM v1.{table} ORDER BY rowid")


def import_captures(db, data, ledger):
    native = {
        "southern_three_layers": ("southern_counts", "Paranapiacaba"),
        "salto_three_layers": ("salto_counts", "SaltoMorato"),
    }
    raw_tables = {sid: rows(data[sid]) for sid, _ in native.values()}
    blobs = {entry[0]: entry[4] for entry in ledger}
    col = {"lower": "low", "middle": "middle", "upper": "high"}
    for r in rows(data["sdm_rows"]):
        if r["representation"] not in native or r["status"] != "capture_candidate_nominal_geometry":
            continue
        sid, forest = native[r["representation"]]
        require(
            (r["landscape"], r["method"], r["absolute_effort_unit"], r["source_path"], r["source_blob"])
            == (forest, "capture", "m2_hour", INPUTS[sid][1], blobs[sid]),
            "Campaign or source mismatch",
        )
        line = int(r["source_line"])
        raw = raw_tables[sid][line - 2]
        require(
            raw["species"] == r["source_species"]
            and raw.get("forest", forest) == forest
            and int(raw[col[r["stratum"]]]) == int(r["count"]),
            f"Capture count mismatch at {sid}:{line}",
        )
        if "effort_m2h_per_layer" in raw:
            require(
                float(raw["effort_m2h_per_layer"]) == float(r["reported_absolute_effort"]),
                "Net effort mismatch",
            )
        panel = db.execute(
            "SELECT panel_id FROM panels WHERE forest=? AND method=? AND condition=?",
            (forest, r["method"], r["condition"]),
        ).fetchone()[0]
        db.execute(
            "INSERT INTO native_capture_strata VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
            (
                panel,
                r["species_key"],
                r["stratum"],
                int(r["count"]),
                float(r["height_lo_m"]),
                float(r["height_hi_m"]) if r["height_hi_m"] else None,
                float(r["reported_absolute_effort"]),
                r["source_species"],
                sid,
                line,
                "sdm_rows",
                r["citation"],
            ),
        )


def import_profiles(db, data):
    checks = {r["forest"]: r for r in rows(data["gedi_audit"])}
    for r in rows(data["acoustic_gedi"]):
        forest = r["forest"]
        audit = checks[forest]
        require(audit["profile_status"] == r["profile_status"], forest + " profile status differs")
        bands = []
        for lo in range(0, 80, 5):
            label = f"{lo}_{lo + 5}_m"
            pavd, shots = r["pavd_" + label], r["shots_" + label]
            require(bool(pavd) == bool(shots), forest + " incomplete band")
            if pavd:
                bands.append((forest, lo, lo + 5, float(pavd), int(shots)))
        main = alternative = None
        if bands:
            require(len(bands) == 16, forest + " incomplete profile")
            a, b, c, d, e = (row[3] for row in bands[:5])
            main = (d + e - a - b) / (d + e + a + b)
            alternative = (c - a) / (c + a)
            for index, field, legacy in [
                (main, "candidate_gedi12km_profile", "gedi12km_profile"),
                (alternative, "candidate_gedi12km_alternative", "gedi12km_alternative"),
            ]:
                require(
                    math.isclose(index, float(audit[field]), abs_tol=1e-10),
                    forest + " archived index differs",
                )
                old = db.execute(f"SELECT {legacy} FROM sites WHERE forest=?", (forest,)).fetchone()[0]
                require(
                    old is None or math.isclose(old, index, abs_tol=1e-10), forest + " conflicting v1 index"
                )
        db.execute(
            "INSERT INTO acoustic_gedi_profile VALUES (?,?,?,?,?,?,?,?,?,?,?)",
            (
                forest,
                r["profile_status"],
                r["grid_row"] or None,
                r["grid_col"] or None,
                r["gedi_min_count"] or None,
                r["latitude"] or None,
                r["longitude"] or None,
                r["coordinate_grain"] or None,
                main,
                alternative,
                "acoustic_gedi",
            ),
        )
        db.executemany("INSERT INTO gedi_profile_band VALUES (?,?,?,?,?)", bands)


def import_phylogeny(db):
    import numpy as np

    trees = [("tree126", "node_ages", 126), ("tree123_expanded", "node_ages_expanded", 123)]
    for tree, sid, tips in trees:
        rev, path, checksum = db.execute(
            'SELECT "commit",path,sha256 FROM sources WHERE source_id=?', (sid,)
        ).fetchone()
        raw = git_bytes(rev + ":" + path)
        require(digest(raw) == checksum, tree + " posterior archive checksum differs")
        with np.load(io.BytesIO(raw), allow_pickle=False) as archive:
            names = archive["names"].tolist()
            ages = archive["ages_ma"]
            draw_ids = archive["draw_indices"]
        require(
            ages.shape == (20, tips, tips)
            and len(set(names)) == len(names) == tips
            and len(set(draw_ids)) == 20
            and np.isfinite(ages).all()
            and (ages >= 0).all()
            and np.allclose(ages, ages.transpose(0, 2, 1))
            and (ages.diagonal(axis1=1, axis2=2) == 0).all(),
            tree + " invalid age matrix",
        )
        kernel = np.mean([1 - a / a.max() for a in ages], axis=0)
        np.linalg.cholesky(kernel)
        db.execute("INSERT INTO phylo_draw_archive VALUES (?,?,?,?,?)", (tree, sid, tips, len(draw_ids), raw))
        pairs = (
            (tree, a, b, float(kernel[i, j]))
            for i, a in enumerate(names)
            for j, b in enumerate(names)
            if a <= b
        )
        db.executemany("INSERT INTO phylo_bm_covariance VALUES (?,?,?,?)", pairs)


def build(output):
    from verify_db import verify

    data, ledger = read_sources()
    with zipfile.ZipFile(io.BytesIO(data["v1_archive"])) as archive:
        old_bytes = archive.read("batter_vertical_db_v1.sqlite")
    require(
        digest(old_bytes) == "70d8e8b321972761ba10e319888b4c0272fcb4bf6484b9dc0772a00e5b9273fb",
        "V1 SQLite checksum mismatch",
    )
    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        temp = Path(tmp)
        old = temp / "v1.sqlite"
        old.write_bytes(old_bytes)
        new = temp / "v2.sqlite"
        with closing(sqlite3.connect(new)) as db:
            db.execute("PRAGMA foreign_keys=ON")
            db.execute("PRAGMA user_version=2")
            db.execute("ATTACH ? AS v1", (str(old),))
            import_legacy(db)
            db.executemany("INSERT INTO sources VALUES (?,?,?,?,?,?,?,?)", ledger)
            db.executescript((HERE / "schema.sql").read_text(encoding="utf-8"))
            for r in rows(data["reported_strategy"]):
                flag = {"True": 1, "False": 0}[r["split_source"]]
                db.execute(
                    "INSERT INTO foraging_strategy VALUES (?,?,?,?,?,?,?)",
                    (
                        r["species"],
                        r["foraging_stratum"],
                        r["dphy_plant"],
                        r["dphy_vertebrate"],
                        r["dphy_invertebrate"],
                        flag,
                        "reported_strategy",
                    ),
                )
            import_captures(db, data, ledger)
            import_profiles(db, data)
            import_phylogeny(db)
            for table in KEYS:
                v2 = "SELECT * FROM main." + table
                if table == "sources":
                    v2 += " WHERE source_id IN (SELECT source_id FROM v1.sources)"
                v1 = "SELECT * FROM v1." + table
                for first, second in [(v1, v2), (v2, v1)]:
                    require(
                        db.execute(first + " EXCEPT " + second + " LIMIT 1").fetchone() is None,
                        table + " differs from v1",
                    )
            db.commit()
        result = verify(new)
        os.replace(new, output)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2))
