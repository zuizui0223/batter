#!/usr/bin/env python3
"""Independent stdlib readback for the EXT11 source-admission release."""
import argparse
import csv
import gzip
import hashlib
import json
from decimal import Decimal
from pathlib import Path

COUNT_COLS = ["accepted_clip_count", "label_token_count", "SRE", "MRE", "LRE", "NoID",
              "feeding_tokens", "social_tokens", "commuting_tokens"]


def read_csv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def number(x):
    return Decimal(x) if x != "" else None


def truth(x):
    assert x in ("True", "False"), repr(x)
    return x == "True"


def verify(root, hendel_xlsx=None, norway_source=None):
    root = Path(root)
    manifest = json.loads((root / "release_manifest.json").read_text())
    for rel, info in manifest.items():
        b = (root / rel).read_bytes()
        assert len(b) == info["bytes"]
        assert hashlib.sha256(b).hexdigest() == info["sha256"], rel
    h = read_csv(root / "hendel/hendel_original_values.csv")
    hs = read_csv(root / "hendel/hendel_sampling_support.csv")
    hl = read_csv(root / "hendel/hendel_resource_response_long.csv")
    assert len(h) == len(hs) == 65 and len(hl) == 260
    hv = {r["plotID"]: r for r in h}
    assert len(hv) == 65 and {r["site_id"] for r in hs} == set(hv)
    assert len({(r["site_id"], r["response_label"]) for r in hl}) == 260
    for r in hl:
        assert number(r["response_value"]) == number(hv[r["site_id"]][r["response_label"]])
        assert not truth(r["strict_vertical_validation_eligible"])
        assert not truth(r["confirmatory_published_roster_eligible"])
    for r in hs:
        assert r["bat_actual_uptime_hours"] == "" and r["latitude"] == "" and r["longitude"] == ""
        assert not truth(r["bat_moth_same_night"]) and not truth(r["paired_bat_height_strata"])
    clips = read_csv(root / "norway/normalized_clip_keys.csv.gz")
    assert len(clips) == 26742 and len({(r["site"], r["canonical_file"]) for r in clips}) == len(clips)
    assert sum(number(r["raw_rows"]) for r in clips) == 27516
    ambiguous = [r for r in clips if number(r["ambiguous_clip"]) > 0]
    assert len(ambiguous) == 109
    for r in ambiguous:
        # accepted_clip_count is an inclusion decision (0), not an observed absence.
        # Only the unknown biological-label counts must remain NA.
        assert number(r["accepted_clip_count"]) == 0
        assert all(r[k] == "" for k in COUNT_COLS[1:]), "Ambiguous label promoted to a zero count"
    for r in clips:
        if number(r["ambiguous_clip"]) == 0:
            assert number(r["label_token_count"]) == sum(number(r[k]) for k in ["SRE", "MRE", "LRE", "NoID"])
    dup = read_csv(root / "norway/duplicate_clip_ledger.csv")
    assert len(dup) == 774 and sum(number(r["raw_rows"]) - 1 for r in dup) == 774
    nights = read_csv(root / "norway/active_night_counts.csv")
    active = [r for r in nights if truth(r["active_night_documented"])]
    assert len(active) == 951 and len(nights) == 954
    assert sum(truth(r["count_ready"]) for r in active) == 929
    for r in nights:
        if number(r["ambiguous_clip"]) > 0 or not truth(r["active_night_documented"]):
            assert not truth(r["count_ready"])
        assert r["actual_recording_duration_minutes"] == ""
    tower = read_csv(root / "norway/tower_night_counts.csv")
    pairs = read_csv(root / "norway/paired_tower_nights.csv")
    assert len(tower) == 140 and len(pairs) == 70
    ti = {(r["night"], r["site"]): r for r in tower}
    assert len(ti) == 140
    assert sum(truth(r["fully_resolved_count_pair"]) for r in pairs) == 69
    for r in pairs:
        assert truth(r["both_active_nights"]) and not truth(r["actual_paired_uptime_known"])
        for site in ["MetA", "MetB"]:
            t = ti[r["night"], site]
            assert truth(r[f"{site}_count_ready"]) == truth(t["count_ready"])
            for k in COUNT_COLS:
                assert number(r[f"{site}_{k}"]) == number(t[k])
    camera = read_csv(root / "norway/camera_bat_hour_join.csv")
    assert len(camera) == 2045
    assert sum(number(r["image_rows"]) for r in camera) == 11420
    assert sum(number(r["valid_images"]) for r in camera) == 10644
    assert sum(number(r["invalid_images"]) for r in camera) == 776
    assert sum(number(r["valid_images"]) == 0 for r in camera) == 67
    assert sum(truth(r["event_join_ready"]) for r in camera) == 845
    for r in camera:
        assert not truth(r["hourly_recording_uptime_known"]) and not truth(r["full_hour_rate_ready"])
        if number(r["valid_images"]) == 0:
            assert r["insect_count_observed"] == "" and r["insects_per_valid_image"] == ""
        if not truth(r["archived_clip_present"]):
            assert all(r[k] == "" for k in COUNT_COLS), "Missing bat-hour silently zero-filled"
        if truth(r["ambiguous_clip_present"]):
            assert not truth(r["event_join_ready"])
    sources = json.loads((root / "verified_source_manifest.json").read_text())["verified_files"]
    assert len(sources) == 6 and all(s["match"] for s in sources)
    actual_source_checks = 0
    for s in sources:
        p = (Path(hendel_xlsx) if hendel_xlsx else None) if s["dataset"] == "hendel" else (
            Path(norway_source) / s["filename"] if norway_source else None)
        if p is not None:
            b = p.read_bytes()
            assert len(b) == s["bytes"] and hashlib.sha256(b).hexdigest() == s["sha256"]
            actual_source_checks += 1
    result = {
        "stage": "B59-EXT11", "status": "PASS", "manifest_files_verified": len(manifest),
        "original_source_files_rehashed": actual_source_checks,
        "hendel_unique_plots": 65, "hendel_response_rows_not_independent_sites": 260,
        "norway_unique_clip_keys": 26742, "norway_ambiguous_clip_keys": 109,
        "norway_active_site_nights": 951, "norway_count_ready_site_nights": 929,
        "tower_paired_active_nights": 70, "tower_pairs_without_count_conflict": 69,
        "camera_hours": 2045, "camera_hours_with_verified_event_join": 845,
        "actual_uptime_rate_ready_hours": 0, "ecological_model_fit": False,
        "independent_forest_species_height_calibration_admitted": False,
        "checks": ["release checksums", "independent CSV and gzip readback", "source values to long table",
                   "unique clip and event keys", "uncertain labels preserved as missing", "tower long-wide closure",
                   "image counts and valid effort closure", "absent bat-hours never converted to zero"],
    }
    (root / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release_directory")
    p.add_argument("--hendel-xlsx")
    p.add_argument("--norway-source")
    a = p.parse_args()
    print(json.dumps(verify(a.release_directory, a.hendel_xlsx, a.norway_source), indent=2))
