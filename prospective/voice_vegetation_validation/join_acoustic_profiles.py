"""Attach archived GEDI profiles to acoustic records; no outcome model is fitted.

Run from any directory:
  python join_acoustic_profiles.py --archive /path/to/gedi_absolute_profiles.zip

The source table, metadata and hashes are retained for reproducibility. Missing
coordinates, profiles and traits remain explicit in the output.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import platform
import zipfile

import numpy as np
import pandas as pd
import pyproj


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WING = REPO / "prospective/macro_community_fd/wing_call_transfer"
PAIR = WING / "functional_layer_manuscript/all_pair_layer_transfer"
ARCHIVE_SHA = "c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3"
MEMBER_SHA = "1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"
BASE_COMMIT = "d2c5cd72950225e32e5fd27b936d37399b3d9524"


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def git_blob(data: bytes) -> str:
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def containing_cell(lon: float, lat: float, transformer, transform) -> tuple[int, int]:
    a, b, c, d, e, f = transform
    require(b == 0 and d == 0 and a > 0 and e < 0, "Unexpected native grid geometry")
    x, y = transformer.transform(lon, lat)
    require(np.isfinite([x, y]).all(), "Non-finite projected coordinate")
    return int(np.floor((y - f) / e)), int(np.floor((x - c) / a))


def main(archive: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    paths = {
        "field_inventory": PAIR / "field_inventory.csv",
        "source_coordinates": WING / "resource_climate_layers/field.csv",
        "resource_traits": WING / "resource_climate_layers/traits.csv",
        "acoustic_traits": WING / "functional_layer_manuscript/traits.csv",
        "reported_traits": HERE / "inputs/conenna_reported_traits.csv",
        "metadata": HERE / "acoustic_site_metadata.csv",
        "previous_profile_result": PAIR / "wing_convergence/gedi_profile_results.json",
        "previous_coordinates": PAIR / "sdm_forest_inputs.csv",
        "reported_capture_result": HERE / "reported_capture_result.json",
        "protocol": HERE / "PROTOCOL.md",
        "source_lock": HERE / "inputs/source_lock.json",
    }
    raw = {key: path.read_bytes() for key, path in paths.items()}
    lock = json.loads(raw["source_lock"])
    for key, expected in lock["inputs"].items():
        require(sha(raw[key]) == expected["sha256"], f"Changed pinned input: {key}")
    require(git_blob(raw["field_inventory"]) == "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d",
            "Unexpected field inventory blob")
    require(git_blob(raw["reported_traits"]) == "8a3a615e08a42f15df6baf319bd5393d13d801fa",
            "Unexpected reported trait blob")
    archived_bytes = archive.read_bytes()
    require(sha(archived_bytes) == ARCHIVE_SHA, "GEDI archive hash mismatch")
    with zipfile.ZipFile(io.BytesIO(archived_bytes)) as z:
        require(z.testzip() is None, "GEDI archive CRC failure")
        cube_bytes = z.read("gedi_absolute_profiles.npz")
        receipt = json.loads(z.read("receipt.json"))
    require(sha(cube_bytes) == MEMBER_SHA, "GEDI member hash mismatch")
    with np.load(io.BytesIO(cube_bytes), allow_pickle=False) as z:
        cube = {key: z[key].copy() for key in z.files}
    require(int(cube["epsg"]) == 6933, "Unexpected CRS")
    require(np.array_equal(cube["height_edges_m"], np.arange(0, 81, 5)), "Unexpected height bins")
    require(cube["mean_PAVD"].shape == (167361, 16), "Unexpected profile dimensions")
    lookup = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(cube["row"], cube["col"]))}
    require(len(lookup) == len(cube["row"]), "Duplicated native cells")
    transformer = pyproj.Transformer.from_crs(4326, 6933, always_xy=True)

    # An independent coordinate lookup, not a rerun of the saved capture model.
    previous = json.loads(raw["previous_profile_result"])["sites"]
    previous_coords = pd.read_csv(io.BytesIO(raw["previous_coordinates"])).set_index("forest")
    verification = []
    for site in previous:
        forest = site["forest"]
        coord = previous_coords.loc[forest]
        key = containing_cell(float(coord.lon), float(coord.lat), transformer, cube["transform"])
        require(key == (site["row"], site["col"]), f"Historical coordinate mismatch: {forest}")
        require(key in lookup, f"Historical cell missing: {forest}")
        i = lookup[key]
        require(np.array_equal(cube["mean_PAVD"][i], site["profile"]), f"Historical profile mismatch: {forest}")
        require(cube["count"][i].min() == site["min_count"], f"Historical support mismatch: {forest}")
        verification.append({"forest": forest, "row": key[0], "col": key[1], "all_16_bins_exact": True})
    require(len(verification) == 11, "Unexpected historical profile count")

    inventory = pd.read_csv(io.BytesIO(raw["field_inventory"]))
    data = inventory.loc[inventory.method.eq("acoustic")].copy()
    keys = ["forest", "method", "condition", "species"]
    require(not data.duplicated(keys).any(), "Duplicate acoustic row")
    require(data[["low", "high"]].notna().all().all() and data[["low", "high"]].ge(0).all().all(),
            "Invalid acoustic count")
    require(np.array_equal(data.low + data.high, data.records), "Archived count mismatch")
    require(data.effort_ratio.gt(0).all(), "Invalid nominal effort ratio")
    metadata = pd.read_csv(io.BytesIO(raw["metadata"]))
    require(metadata.forest.is_unique, "Duplicate metadata forest")
    require(set(metadata.forest) == set(data.forest), "Metadata must cover exactly the archived acoustic forests")
    source_coordinates = pd.read_csv(io.BytesIO(raw["source_coordinates"]))
    source_coordinates = source_coordinates.loc[source_coordinates.method.eq("acoustic"),
                                                ["forest", "lon", "lat", "coord_grain"]].drop_duplicates()
    require(source_coordinates.forest.is_unique, "Conflicting archived acoustic coordinates")
    for row in source_coordinates.itertuples():
        current = metadata.set_index("forest").loc[row.forest]
        require(np.allclose([current.longitude, current.latitude], [row.lon, row.lat], atol=1e-9, rtol=0),
                f"Archived coordinate changed: {row.forest}")
        require(current.coordinate_grain == row.coord_grain, f"Coordinate grain changed: {row.forest}")

    site_rows = []
    for record in metadata.sort_values("forest").to_dict("records"):
        item = {**record, "profile_status": "MISSING_COORDINATE", "grid_row": None, "grid_col": None}
        lon, lat = record["longitude"], record["latitude"]
        if np.isfinite([lon, lat]).all():
            require(-180 <= lon <= 180 and -90 <= lat <= 90, "Invalid WGS84 coordinate")
            key = containing_cell(lon, lat, transformer, cube["transform"])
            item.update(grid_row=key[0], grid_col=key[1])
            if abs(lat) > 51.6:
                item["profile_status"] = "OUTSIDE_GEDI_LATITUDE_DOMAIN"
            elif key not in lookup:
                item["profile_status"] = "NOT_IN_ARCHIVED_FOREST_DOMAIN"
            else:
                i = lookup[key]
                p, count = cube["mean_PAVD"][i], cube["count"][i]
                require(bool(cube["complete"][i]) and cube["valid"][i].all(), "Incomplete archived profile")
                require(np.isfinite(p).all() and (p >= 0).all() and p.sum() > 0 and (count > 0).all(),
                        "Invalid archived profile values")
                item.update(profile_status="EXACT_CONTAINING_CELL_AT_DOCUMENTED_COORDINATE",
                            gedi_min_count=float(count.min()),
                            profile_integral_0_80=float(p.sum() * 5),
                            foliage_centroid_m=float(p @ (np.arange(16) * 5 + 2.5) / p.sum()))
                require(np.isclose(item["profile_integral_0_80"], cube["integrated_density_index"][i]),
                        "Integrated profile readback mismatch")
                require(np.isclose(item["foliage_centroid_m"], cube["foliage_center_m"][i]),
                        "Profile centroid readback mismatch")
                for j, lower in enumerate(range(0, 80, 5)):
                    item[f"pavd_{lower}_{lower+5}_m"] = float(p[j])
                    item[f"shots_{lower}_{lower+5}_m"] = float(count[j])
        site_rows.append(item)
    sites = pd.DataFrame(site_rows)
    traits = pd.read_csv(io.BytesIO(raw["reported_traits"]))
    require(traits.species.is_unique, "Duplicate reported trait species")
    traits = traits.rename(columns={"peak.f": "peak_frequency_khz", "aspect.ratio": "reported_aspect_ratio",
                                    "peak.f_ref": "peak_frequency_reference", "aspect.ratio_ref": "aspect_ratio_reference"})
    resource = pd.read_csv(io.BytesIO(raw["resource_traits"]))
    require(resource.species.is_unique, "Duplicate resource trait species")
    resource = resource[["species", "adult_mass_g", "AR", "WL_N_m2"]].rename(columns={"AR": "physical_aspect_ratio"})
    acoustic_traits = pd.read_csv(io.BytesIO(raw["acoustic_traits"]))
    require(acoustic_traits.species.is_unique, "Duplicate archived acoustic trait species")
    acoustic_traits = acoustic_traits[["species", "PF", "AR", "WL_N_m2", "analysis_mass_g", "flag"]].rename(
        columns={"PF": "archived_acoustic_peak_frequency_khz", "AR": "archived_acoustic_physical_aspect_ratio",
                 "WL_N_m2": "archived_acoustic_wing_loading_N_m2", "analysis_mass_g": "archived_acoustic_analysis_mass_g",
                 "flag": "archived_mass_discrepancy_flag"})
    joined = data.merge(sites, on="forest", how="left", validate="many_to_one")
    joined = joined.merge(traits, on="species", how="left", validate="many_to_one")
    joined = joined.merge(resource, on="species", how="left", validate="many_to_one")
    joined = joined.merge(acoustic_traits, on="species", how="left", validate="many_to_one")
    require(len(joined) == len(data), "Join duplicated/dropped acoustic rows")
    require(np.array_equal(joined[["low", "high"]].to_numpy(), data[["low", "high"]].to_numpy()),
            "Join changed acoustic counts")
    joined["reported_frequency_available"] = joined.peak_frequency_khz.gt(0)
    joined["reported_wing_available"] = joined.reported_aspect_ratio.gt(0)
    joined["records_at_least_five"] = joined.records.ge(5)
    joined["profile_available"] = joined.profile_status.eq("EXACT_CONTAINING_CELL_AT_DOCUMENTED_COORDINATE")
    joined["frequency_profile_available"] = joined.reported_frequency_available & joined.profile_available
    joined["archived_acoustic_frequency_available"] = joined.archived_acoustic_peak_frequency_khz.gt(0)
    joined["archived_acoustic_frequency_profile_available"] = joined.archived_acoustic_frequency_available & joined.profile_available
    support = []
    for forest, group in joined.groupby("forest", sort=True):
        first = group.iloc[0]
        support.append({"forest": forest, "rows": len(group), "species": group.species.nunique(),
                        "records": int(group.records.sum()), "positive_rows": int(group.records.gt(0).sum()),
                        "records_at_least_five": int(group.records_at_least_five.sum()),
                        "capture_reported_frequency_rows": int(group.reported_frequency_available.sum()),
                        "capture_reported_frequency_profile_rows": int(group.frequency_profile_available.sum()),
                        "archived_acoustic_frequency_rows": int(group.archived_acoustic_frequency_available.sum()),
                        "archived_acoustic_frequency_profile_rows": int(group.archived_acoustic_frequency_profile_available.sum()),
                        "archived_acoustic_frequency_profile_rows_at_least_five": int((group.archived_acoustic_frequency_profile_available & group.records_at_least_five).sum()),
                        "profile_status": first.profile_status, "coordinate_grain": first.coordinate_grain,
                        "upper_canopy_position": first.upper_canopy_position, "horizontal_pairing": first.horizontal_pairing})
    summary = pd.DataFrame(support)
    tables = {"acoustic_site_profiles.csv": sites, "acoustic_records_with_profiles.csv": joined,
              "acoustic_support.csv": summary}
    for name, table in tables.items():
        table.to_csv(out / name, index=False, float_format="%.17g")

    available = joined.loc[joined.profile_available]
    decision = {
        "status": "ACOUSTIC_JOIN_COMPLETE_CAPTURE_ORIGINAL_NOT_RECOVERED",
        "input_acoustic_rows": len(data), "output_acoustic_rows": len(joined),
        "acoustic_forests": data.forest.nunique(), "acoustic_species": data.species.nunique(),
        "forests_with_profile": available.forest.nunique(),
        "unique_profile_cells": len(available[["grid_row", "grid_col"]].drop_duplicates()),
        "rows_with_profile": len(available),
        "rows_with_frequency_and_profile": int(joined.frequency_profile_available.sum()),
        "rows_with_archived_acoustic_frequency_and_profile": int(joined.archived_acoustic_frequency_profile_available.sum()),
        "profile_status_counts_by_forest": sites.profile_status.value_counts().to_dict(),
        "historical_capture_input_verification": verification,
        "capture_model_refitted": False, "acoustic_outcome_model_fitted": False,
        "original_capture_predictor_definition_verified": False,
        "new_p_values_generated": False,
        "interpretation": "Documented-coordinate landscape profile join and support audit; no validation coefficient or ecological mechanism identified.",
        "next_required_artifact": "Original 11-forest, 39-species capture analysis bundle: code, inputs, outputs and permutation specification.",
        "important_limits": [
            "12 km static profiles are not vegetation at individual nets or microphones.",
            "Station/study/park/regional coordinates retain their original precision.",
            "Missing archived cell does not mean absence of vegetation.",
            "Height, horizontal pairing, historical survey dates and device detection differ across sources.",
            "Frequency-by-vegetation recording bias remains a competing observation-process explanation."
        ]
    }
    (out / "decision.json").write_text(json.dumps(decision, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    manifest = {
        "base_commit": BASE_COMMIT, "source_lock": lock,
        "script_sha256": sha(Path(__file__).read_bytes()),
        "archive_sha256": ARCHIVE_SHA, "member_sha256": MEMBER_SHA,
        "gedi_doi": receipt["doi"], "gedi_scope": receipt["scope"],
        "inputs": {key: {"path": str(path.relative_to(REPO)), "sha256": sha(raw[key]), "git_blob": git_blob(raw[key])}
                   for key, path in paths.items()},
        "outputs": {name: sha((out / name).read_bytes()) for name in [*tables, "decision.json"]},
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                    "pyproj": pyproj.__version__, "proj": pyproj.proj_version_str}
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(json.dumps({key: decision[key] for key in ["status", "input_acoustic_rows", "output_acoustic_rows",
                         "acoustic_forests", "acoustic_species", "forests_with_profile", "rows_with_frequency_and_profile",
                         "rows_with_archived_acoustic_frequency_and_profile",
                         "profile_status_counts_by_forest"]}, ensure_ascii=False))
    print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=HERE / "outputs")
    args = parser.parse_args()
    main(args.archive, args.out)
