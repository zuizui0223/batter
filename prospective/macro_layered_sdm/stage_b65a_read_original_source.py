#!/usr/bin/env python3
"""Read Fricke RData as inert data and export source-only inventories.

Install rdata==1.1.0 and xarray==2025.6.1 in ./vendor (or the environment).
No R interpreter, R functions, stored bytecode, or original analysis is run.
The 1,917-row S1 cohort and the whole-original exact-bat census stay separate.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import platform
import sys
import warnings
import zipfile

HERE = Path(__file__).resolve().parent
if (HERE / "vendor").is_dir():
    sys.path.insert(0, str(HERE / "vendor"))

import numpy as np
import pandas as pd
import rdata

EXPECTED = {
    "prospective/macro_layered_sdm/sources/b65a/fricke_homogenization.RData": "d550c11c7c869e33e897af1f03b5dc01b274acb8b6cbc86ef3ed8c3a469a95ed",
    "prospective/macro_layered_sdm/sources/b65a/fricke_network_references.csv": "f760ba9d7d9f5111e9e4e77f2b8ce1d0b04b6ee329d3e0b9107d869a2ed1882d",
    "recovered/b54.zip": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "prospective/macro_layered_sdm/sources/b64c/ELE-28-0-s001.xlsx": "b3af55811f77e43e3c40fd79daa534733cced4c269c86de840fca34d03dbf6b1",
    "prospective/macro_layered_sdm/sources/b64c/ELE-28-0-s003.xlsx": "20865ca4cd93f9535d9861571562fd66be96d12860b84cb020c978f4edf6becc",
    "prospective/macro_layered_sdm/sources/b64c/ELE-28-0-s005.xlsx": "2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e",
}
RANGE_SHA = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def norm(value):
    return " ".join(str(value).replace("_", " ").casefold().split())


def dump(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, default=str) + "\n")


def census(frame):
    out = {"rows": len(frame)}
    for column in ["net.id", "study.id", "animal.accepted.species", "plant.accepted.species", "bat"]:
        if column in frame:
            out[column + "_unique"] = int(frame[column].nunique())
    return out


def safe_frame(obj, encoding):
    """Only atomic data-frame columns; no stored functions/environments convert."""
    require(obj.info.type.name == "VEC", "whitelisted source table must be VEC")
    atomic = {"STR", "INT", "REAL", "LGL", "CPLX", "RAW"}
    require(all(x.info.type.name in atomic for x in obj.value),
            "source table contains a non-atomic column; stop before conversion")
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        frame = rdata.conversion.convert(obj, default_encoding=encoding)
    require(isinstance(frame, pd.DataFrame), "expected data.frame")
    require(not any("decod" in str(w.message).lower() or "encoding" in str(w.message).lower()
                    for w in seen), "source string decoding warning")
    require(not any(isinstance(v, bytes) for c in frame for v in frame[c].dropna().unique()),
            "source string bytes left undecoded")
    frame.columns = [str(c) for c in frame.columns]
    frame.insert(0, "source_r_rowname", frame.index.map(str))
    frame.insert(0, "source_r_position", np.arange(1, len(frame) + 1))
    return frame


def frame_schema(frame):
    return {"rows": len(frame), "columns": [
        {"name": c, "dtype": str(frame[c].dtype), "missing": int(frame[c].isna().sum()),
         "unique_nonmissing": int(frame[c].nunique()),
         "examples": [str(v) for v in frame[c].dropna().unique()[:5]]}
        for c in frame]}


def run(root, out):
    out.mkdir(parents=True, exist_ok=True)
    require(rdata.__version__ == "1.1.0", "frozen data-only parser version")
    inputs = {}
    for relative, expected in EXPECTED.items():
        path = root / relative
        digest = sha(path)
        require(digest == expected, relative + " hash mismatch")
        inputs[relative] = {"bytes": path.stat().st_size, "sha256": digest}
    source_path = root / "prospective/macro_layered_sdm/sources/b65a/fricke_homogenization.RData"
    chain_path = root / "prospective/macro_layered_sdm/sources/b65a/source_receipt.json"
    chain = json.loads(chain_path.read_text())
    require(chain["inner"]["sha256"] == "9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033"
            and chain["inner"]["catalogue_hash_matched"] and chain["inner"]["crc_passed"],
            "committed source chain receipt mismatch")
    inputs[str(chain_path.relative_to(root))] = {"bytes": chain_path.stat().st_size, "sha256": sha(chain_path)}
    s1 = pd.read_excel(root / "prospective/macro_layered_sdm/sources/b64c/ELE-28-0-s001.xlsx",
                       sheet_name="Network_Plant_Frugivore_Complet", dtype=str, keep_default_na=False)
    with zipfile.ZipFile(root / "recovered/b54.zip") as archive:
        names = [x for x in archive.namelist() if x.endswith("all_bat_range_cache.npz")]
        require(len(names) == 1, "one frozen roster member")
        raw = archive.read(names[0])
        require(hashlib.sha256(raw).hexdigest() == RANGE_SHA, "roster member hash mismatch")
    with np.load(io.BytesIO(raw), allow_pickle=False) as cache:
        roster = {norm(n): str(f) for n, f in zip(cache["names"], cache["family"])}
    require(len(roster) == 1141, "fixed exact 1141-bat roster")
    s1["bat"] = s1["animal.accepted.species"].map(norm)
    s1["source_excel_row"] = np.arange(2, len(s1) + 2)
    focal = s1[s1.bat.isin(roster)].copy()
    require(len(focal) == 1917 and focal["net.id"].nunique() == 100
            and focal["study.id"].nunique() == 62, "fixed B64C census mismatch")
    focal.to_csv(out / "fixed_s1_1917_links.csv", index=False)
    focal_nets, focal_studies = set(focal["net.id"]), set(focal["study.id"])
    references = pd.read_csv(root / "prospective/macro_layered_sdm/sources/b65a/fricke_network_references.csv",
                             encoding="mac_roman", dtype=str, keep_default_na=False)
    require(len(references) == 247 and references["Study ID"].is_unique, "reference table uniqueness")
    require(focal_studies <= set(references["Study ID"]), "focal citation coverage")
    references.to_csv(out / "all_original_study_references_utf8.csv", index=False)
    references[references["Study ID"].isin(focal_studies)].to_csv(
        out / "fixed_62_study_references.csv", index=False)
    print("Verified pinned inputs; parsing RData as data only.", flush=True)
    parsed = rdata.parser.parse_file(source_path)
    require(parsed.extra.encoding == "UTF-8", "expected original RData encoding")
    objects, inventory = {}, []
    node = parsed.object
    while node.info.type.name not in {"NIL", "NILVALUE"}:
        name = rdata.conversion.convert(node.tag, default_encoding=parsed.extra.encoding)
        obj = node.value[0]
        objects[name] = obj
        record = {"name": name, "serialized_type": obj.info.type.name,
                  "length": len(obj.value) if hasattr(obj.value, "__len__") else None,
                  "converted": False}
        if obj.info.type.name == "VEC":
            attrs = rdata.conversion.convert(obj.attributes, default_encoding=parsed.extra.encoding) if obj.attributes else {}
            record["class"] = [str(v) for v in attrs.get("class", [])]
            record["names"] = [str(v) for v in attrs.get("names", [])]
            record["element_serialized_types"] = dict(Counter(x.info.type.name for x in obj.value))
            record["column_lengths"] = [len(x.value) if hasattr(x.value, "__len__") else None for x in obj.value]
        inventory.append(record)
        node = node.value[1]
    dump(out / "object_inventory.json", inventory)
    schemas, counts = {}, {}
    meta = safe_frame(objects["metanet"], parsed.extra.encoding)
    schemas["metanet"] = frame_schema(meta)
    require(meta["net.id"].is_unique, "original metanet net.id uniqueness")
    require(focal_nets <= set(meta["net.id"]), "focal network metadata coverage")
    meta.to_csv(out / "all_original_network_metadata.csv", index=False)
    meta[meta["net.id"].isin(focal_nets)].to_csv(out / "fixed_100_network_metadata.csv", index=False)
    print("Metadata exported:", meta.shape, list(meta), flush=True)
    genera = {x.split()[0] for x in roster}
    for name in ["net.long0", "net.long"]:
        frame = safe_frame(objects[name], parsed.extra.encoding)
        prefix = name.replace(".", "_")
        schemas[name] = frame_schema(frame)
        values = pd.to_numeric(frame["value"], errors="raise")
        positive = values > 0
        frame["source_positive_value_gt_zero"] = positive
        frame["bat"] = frame["animal.accepted.species"].map(norm)
        frame["exact_roster_bat"] = frame.bat.isin(roster)
        frame["range_family"] = frame.bat.map(roster)
        focal_frame = frame[frame["net.id"].isin(focal_nets)].copy()
        focal_frame.to_csv(out / (prefix + "_fixed_100_all_cells.csv.gz"), index=False,
                           compression={"method": "gzip", "mtime": 0})
        focal_frame[focal_frame.source_positive_value_gt_zero].to_csv(
            out / (prefix + "_fixed_100_positive_cells.csv"), index=False)
        bats = frame[positive & frame.exact_roster_bat].copy()
        bats.to_csv(out / (prefix + "_whole_original_exact_bat_positive.csv"), index=False)
        candidates = frame[positive & ~frame.exact_roster_bat
                           & frame.bat.str.split().str[0].isin(genera)].copy()
        candidates.to_csv(out / (prefix + "_whole_original_unmatched_bat_genus_positive.csv"), index=False)
        bats.groupby(["study.id", "net.id"], dropna=False).agg(
            positive_source_rows=("bat", "size"), exact_bats=("bat", "nunique"),
            original_plant_names=("plant.accepted.species", "nunique")).reset_index().to_csv(
                out / (prefix + "_whole_original_exact_bat_network_census.csv"), index=False)
        counts[name] = {
            "all_cells": census(frame),
            "original_value_counts": {str(k): int(v) for k, v in frame.value.value_counts(dropna=False).items()},
            "positive_cells": census(frame[positive]), "fixed_100_all_cells": census(focal_frame),
            "fixed_100_positive_cells": census(focal_frame[focal_frame.source_positive_value_gt_zero]),
            "whole_original_exact_bat_positive": census(bats),
            "whole_original_exact_bat_unique_original_id_pairs": len(bats.drop_duplicates(["net.id", "animal.id", "plant.id"])),
            "whole_original_exact_bat_duplicate_original_id_pair_rows": int(bats.duplicated(["net.id", "animal.id", "plant.id"]).sum()),
            "whole_original_exact_bat_missing_accepted_plant_rows": int(bats["plant.accepted.species"].isna().sum()),
            "whole_original_unmatched_bat_genus_positive": census(candidates),
            "new_original_networks_outside_fixed_s1": sorted(set(bats["net.id"]) - focal_nets),
            "new_original_studies_outside_fixed_s1": sorted(set(bats["study.id"]) - focal_studies),
        }
        print(name, counts[name], flush=True)
        del frame, focal_frame, bats, candidates
    for record in inventory:
        record["converted"] = record["name"] in {"metanet", "net.long", "net.long0"}
    dump(out / "object_inventory.json", inventory)
    dump(out / "table_schemas.json", schemas)
    dump(out / "source_census.json", counts)
    produced = {"fixed_s1_1917_links.csv", "all_original_study_references_utf8.csv", "fixed_62_study_references.csv",
                "object_inventory.json", "table_schemas.json", "source_census.json", "all_original_network_metadata.csv",
                "fixed_100_network_metadata.csv"}
    for prefix in ["net_long0", "net_long"]:
        for suffix in ["_fixed_100_all_cells.csv.gz", "_fixed_100_positive_cells.csv",
                       "_whole_original_exact_bat_positive.csv", "_whole_original_unmatched_bat_genus_positive.csv",
                       "_whole_original_exact_bat_network_census.csv"]:
            produced.add(prefix + suffix)
    receipt = {
        "status": "SOURCE_DATA_EXTRACTION_COMPLETE_NO_EFFECTS",
        "script_sha256": sha(__file__), "inputs": inputs,
        "parser": {"package": "rdata", "version": rdata.__version__, "python": platform.python_version(),
                   "r_serialization": {"format": parsed.versions.format, "serialized": parsed.versions.serialized,
                                       "minimum": parsed.versions.minimum, "encoding": parsed.extra.encoding}},
        "safety": {"R_interpreter_used": False, "original_analysis_executed": False,
                   "stored_functions_executed": False, "stored_functions_converted": False,
                   "function_objects_inventory_only": sum(r["serialized_type"] == "CLO" for r in inventory)},
        "semantics": {"positive": "original numeric value > 0 only; zero/missing not interactions",
                      "reference_csv_encoding": "mac_roman (original bytes remain unchanged)",
                      "original_bat_census": "exact normalized original animal.accepted.species in frozen 1141 roster; no synonym substitution",
                      "fixed_cohort": "S1 1917 links / 100 networks / 62 studies; not expanded by original census"},
        "outputs": {name: {"bytes": (out / name).stat().st_size, "sha256": sha(out / name)} for name in sorted(produced)},
    }
    dump(out / "extraction_receipt.json", receipt)
    print("SOURCE_DATA_EXTRACTION_COMPLETE_NO_EFFECTS", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    run(args.root.resolve(), args.out.resolve())
