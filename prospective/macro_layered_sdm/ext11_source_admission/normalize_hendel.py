#!/usr/bin/env python3
"""Source admission only: preserve Hendel plot aggregates and their measurement grain.

Usage: python normalize_hendel.py --xlsx ORIGINAL.xlsx --out OUTPUT_DIRECTORY
No ecological model is fit. No row is selected to reproduce the paper's 64 plots.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

SHA256 = "b550d9b2ed1448191dfee85caaa5f27321c6a78c65c8925816a340695513b5a3"
DOI = "10.5061/dryad.xksn02vr1"
PAPER = "https://doi.org/10.1111/1365-2664.14822"
EXPECTED = [
    "plotID", "DOY", "DOY_carabidae", "temp_min", "elevation", "ForMI",
    "SR_trees", "cf_share", "ndsm_sd", "Opn_mean", "DBHMean", "ndead",
    "TreMs_bat_A", "understory_cover", "SR_understory", "mothcount_total",
    "moth_richness", "carabidae", "carabidae_SR", "SRE", "MRE", "LRE", "Ppip",
]
RESPONSES = {
    "SRE": "source short-range echolocator guild",
    "MRE": "source mid-range echolocator guild excluding P. pipistrellus",
    "LRE": "source long-range echolocator guild",
    "Ppip": "source Pipistrellus pipistrellus label",
}


def dump(path: Path, obj: object) -> None:
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def run(xlsx: Path, out: Path) -> dict:
    raw = xlsx.read_bytes()
    assert len(raw) == 15919
    assert hashlib.sha256(raw).hexdigest() == SHA256, "Source checksum mismatch"
    out.mkdir(parents=True, exist_ok=True)
    book = pd.ExcelFile(xlsx, engine="openpyxl")
    assert book.sheet_names == ["Sheet1"]
    d = book.parse("Sheet1")
    assert list(d.columns) == EXPECTED and d.shape == (65, 23)
    assert d.plotID.nunique() == 65 and not d.isna().any().any()
    assert d.plotID.str.fullmatch(r"CFB[0-9]{3}").all()
    assert np.isfinite(d[EXPECTED[1:]].to_numpy(dtype=float)).all()
    for col in ["DOY", "DOY_carabidae"]:
        assert d[col].between(1, 366).all()
        assert (d[col] % 1 == 0).all()
    assert (d[list(RESPONSES) + ["mothcount_total", "moth_richness", "carabidae", "carabidae_SR"]] >= 0).all().all()
    # Do not turn per-night averages or pitfall averages into individual counts.
    d = d.sort_values("plotID").reset_index(drop=True)
    d.to_csv(out / "hendel_original_values.csv", index=False, lineterminator="\n")
    events = pd.DataFrame({
        "source_id": "HENDEL_BLACK_FOREST_2020",
        "site_id": d.plotID,
        "source_excel_row": d.plotID.map({v: i + 2 for i, v in enumerate(book.parse("Sheet1").plotID)}),
        "bat_moth_campaign_start": (pd.Timestamp("2020-01-01") + pd.to_timedelta(d.DOY - 1, unit="D")).dt.strftime("%Y-%m-%d"),
        "ground_beetle_campaign_start": (pd.Timestamp("2020-01-01") + pd.to_timedelta(d.DOY_carabidae - 1, unit="D")).dt.strftime("%Y-%m-%d"),
        "campaign_start_gap_days": d.DOY - d.DOY_carabidae,
        "bat_detector_height_m_protocol": 1.8,
        "moth_trap_height_m_protocol": 1.4,
        "bat_nights_scheduled_protocol": 3,
        "bat_nights_used_protocol": 2,
        "bat_nights_used_indices": "1;3",
        "moth_night_index_protocol": 2,
        "moth_trap_hours_protocol": 6,
        "bat_actual_uptime_hours": np.nan,
        "bat_moth_same_night": False,
        "ground_beetle_traps_nominal_protocol": 3,
        "ground_beetle_sampling_days_approx_protocol": 36,
        "ground_beetle_actual_effort": np.nan,
        "understory_imputation_status": "unknown_by_row_paper_reports_12_imputed_plots",
        "published_analysis_roster_member": "unresolved_65_archived_vs_64_published",
        "latitude": np.nan,
        "longitude": np.nan,
        "paired_bat_height_strata": False,
    })
    events.to_csv(out / "hendel_sampling_support.csv", index=False, lineterminator="\n")
    rows = []
    for r in d.to_dict("records"):
        for label, description in RESPONSES.items():
            rows.append({
                "source_id": "HENDEL_BLACK_FOREST_2020", "site_id": r["plotID"],
                "response_label": label, "response_description": description,
                "response_value": r[label], "response_unit": "mean_active_one_minute_intervals_per_night",
                "response_aggregation": "source_average_over_selected_nights_1_and_3",
                "moth_count_lighttrap": r["mothcount_total"], "moth_richness_metabarcoding": r["moth_richness"],
                "beetle_mean_abundance_per_pitfall": r["carabidae"], "beetle_mean_richness_per_pitfall": r["carabidae_SR"],
                "response_level": "species_label" if label == "Ppip" else "guild",
                "strict_vertical_validation_eligible": False,
                "confirmatory_published_roster_eligible": False,
            })
    long = pd.DataFrame(rows)
    assert len(long) == 260 and not long.duplicated(["site_id", "response_label"]).any()
    # This is a relational long table, not 260 independent sampling events.
    long.to_csv(out / "hendel_resource_response_long.csv", index=False, lineterminator="\n")
    restored = pd.read_csv(out / "hendel_original_values.csv")
    pd.testing.assert_frame_equal(restored, d, check_dtype=False, atol=1e-12, rtol=0)
    pivot = long.pivot(index="site_id", columns="response_label", values="response_value")
    for col in RESPONSES:
        assert np.array_equal(pivot.loc[d.plotID, col].to_numpy(), d[col].to_numpy())
    gap = events.campaign_start_gap_days
    audit = {
        "stage": "B59-EXT11", "source_id": "HENDEL_BLACK_FOREST_2020",
        "doi": DOI, "article_url": PAPER, "source_sha256": SHA256,
        "raw_rows": 65, "raw_columns": 23, "unique_sites": 65,
        "published_analysis_sites": 64, "published_roster_resolved": False,
        "null_numeric_cells": 0, "response_long_rows": 260,
        "independent_observation_unit": "one archived plot aggregate; four response rows are not independent sites",
        "bat_activity_units": "mean number of active 1-minute intervals per night; not captures or individual counts",
        "campaign_start_gap_days": {"min": int(gap.min()), "median": float(gap.median()), "max": int(gap.max())},
        "ground_beetle_equal_start_dates": int(gap.eq(0).sum()),
        "simultaneous_bat_moth_nights": False,
        "understory_regression_imputation_disclosed_in_paper": 12,
        "understory_imputed_row_identifiers_available": False,
        "paired_vertical_bat_events": 0,
        "admission": "SOURCE_VERIFIED_PLOT_RESOURCE_ARCHIVE_ONLY",
        "strict_vertical_validation": "STOP_NO_PAIRED_BAT_HEIGHTS",
        "model_fitting": "NONE",
        "checks": {
            "official_source_digest_expected": True, "source_shape_and_key_unique": True,
            "raw_csv_numeric_readback": True, "long_response_pivot_exact": True,
            "no_unknown_roster_row_dropped": True, "no_unknown_imputation_status_filled": True,
            "no_missing_effort_or_coordinates_imputed": True,
        },
        "open_issues": [
            "65 archived unique plot rows versus 64 published analysis plots; exclusion membership unresolved",
            "12 plot understory values are regression estimates per paper; individual row flags absent",
            "Bat activity averages nights 1 and 3, moth collection occurs night 2; adjacent-night resource association only",
            "Ground beetle trap counts/richness are averaged across available traps; nominal three traps and ~36 days are not row-level observed effort",
            "No within-plot paired bat height, complete original per-night table, coordinates, or actual uptime",
            "Do not sum guild and species active-minute averages as independent community activity minutes",
        ],
    }
    dump(out / "source_audit.json", audit)
    manifest = {p.name: {"bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
                for p in sorted(out.glob("*.csv"))}
    dump(out / "output_manifest.json", manifest)
    return audit


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xlsx", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    print(json.dumps(run(args.xlsx, args.out), ensure_ascii=False, allow_nan=False))
