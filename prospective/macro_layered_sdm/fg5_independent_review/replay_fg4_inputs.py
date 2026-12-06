#!/usr/bin/env python3
"""Independent FG5 input replay. Does not import fitting code or fit any model."""
import argparse
import csv
import hashlib
import io
import json
import math
import zipfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--fg4-root", type=Path, default=ROOT / "fg4_work")
parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
args = parser.parse_args()
OLD = args.fg4_root.resolve()
OUT = args.out.resolve()
OUT.mkdir(parents=True, exist_ok=True)
RESULT = OLD / "fg4_results"
INPUT = OLD / "inputs"
PIN = "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a"
PINS = {
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "neobat.zip": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
}
CANDIDATE_PIN = "34c5d540ca85a3ab10ae34ec35f7cc5c2d311ba40e1739d8a1188f5cde76adfa"
GUILDS = {
    "canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
    "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"],
}
SPECIES = sum(GUILDS.values(), [])
BASE = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy", "between_js",
        "horizontal_entropy", "RH98", "npp", "x", "y"]
MODELS = ["CF", "CF_BG", "CF_BG_OWN", "CF_BG_OPP", "CF_BG_SAME", "CF_BG_OWN_OPP", "CF_BG_OWN_HALF"]
FRAMES = {"core": (84, 25, 1094, ["79", "80", "82", "83", "84"], 24),
          "broad": (85, 30, 1153, ["79", "80", "82", "83", "84", "85"], 29)}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def from_zip(archive, member, encoding="utf-8"):
    return list(csv.DictReader(io.StringIO(archive.read(member).decode(encoding))))


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


artifact = (INPUT / "fg4_verified.zip").read_bytes()
assert sha(artifact) == PIN
exact_files = {}
with zipfile.ZipFile(io.BytesIO(artifact)) as z:
    assert z.testzip() is None
    for member in z.namelist():
        assert not member.endswith("/")
        content = z.read(member)
        local = RESULT / Path(member).name
        assert content == local.read_bytes(), member
        exact_files[member] = {"bytes": len(content), "sha256": sha(content)}
assert len(exact_files) == 11

archives = {}
for name, expected in PINS.items():
    b = (INPUT / name).read_bytes()
    assert sha(b) == expected
    archives[name] = zipfile.ZipFile(io.BytesIO(b))
    assert archives[name].testzip() is None
native_rows = from_zip(archives["b58f.zip"], "plant_native_areas.csv")
native = defaultdict(set)
for row in native_rows:
    native[row["accepted_id"]].add(row["area"])
candidate_path = OLD / "fg3_source_audit/candidate_native_areas.csv"
assert sha(candidate_path.read_bytes()) == CANDIDATE_PIN
piper_rows = []
for row in table(candidate_path):
    name_id = row["accepted_id"].removesuffix(".0")
    if name_id == "2559296":
        piper_rows.append(row)
        native[name_id].add(row["area"])
assert piper_rows

# Rebuild reference geography without the FG4 source or fitting modules.
sites = from_zip(archives["b58f.zip"], "site_botanical_area.csv")
raw = from_zip(archives["neobat.zip"], "NeoBat_Interactions_Records.csv", "latin1")
groups = json.loads((INPUT / "area_groups.json").read_text())
assert sha(json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()) == "e7a56a8d0838b73b6697897e3b347c66cb8aa3b9d88e280df282477a6071f2cf"
site_lookup = {r["SiteCode"]: r for r in sites}
ref_sites = {(r["RefCode"], r["SiteCode"]) for r in raw + sites}
unsafe = {ref for ref, site in ref_sites if site_lookup[site]["area_status"] != "UNIQUE"}
assert len(unsafe) == 12
ref_groups = defaultdict(set)
for ref, site in ref_sites:
    r = site_lookup[site]
    if r["area_status"] == "UNIQUE":
        ref_groups[ref].add(groups[r["area"]])

support = json.loads((RESULT / "source_support.json").read_text())
assert support["fixed_cohort"] == GUILDS
food_rows = table(RESULT / "external_food_sets.csv")
assert len(food_rows) == 2302
food = defaultdict(set)
food_keys = set()
for row in food_rows:
    frame, held, bat, plant = (row[k] for k in ["frame", "level2", "bat", "accepted_id"])
    key = (frame, held, bat, plant)
    assert key not in food_keys
    food_keys.add(key)
    assert frame in FRAMES and held in FRAMES[frame][3] and bat in SPECIES
    assert plant in native
    refs = set(row["refs"].split(";"))
    assert not refs & (unsafe | {"BPR013", "BPR027"})
    assert all(held not in ref_groups[r] for r in refs)
    food[frame, held, bat].add(plant)
assert len(food) == 66

environment = table(RESULT / "area_predictors.csv")
assert len(environment) == len({r["area"] for r in environment}) == 63
all_rows = []
frame_receipts = {}
for frame, (high, narea, nparent, expected_folds, expected_held) in FRAMES.items():
    areas = sorted((r for r in environment if 79 <= int(r["level2"]) <= high), key=lambda r: r["area"])
    assert len(areas) == narea
    assert sum(int(r["parent_n"]) for r in areas) == nparent
    assert support["frames"][frame]["eligible_folds"] == expected_folds
    independent_folds = []
    for held in sorted({r["level2"] for r in areas}):
        test = [r for r in areas if r["level2"] == held]
        train = [r for r in areas if r["level2"] != held]
        if len(test) >= 3 and len(train) >= 15 and len({r["level2"] for r in train}) >= 3:
            independent_folds.append(held)
    assert independent_folds == expected_folds
    assert sum(r["level2"] in expected_folds for r in areas) == expected_held
    for held in expected_folds:
        union = set.union(*(food[frame, held, bat] for bat in SPECIES))
        for area in areas:
            name = area["area"]
            own = {s: sum(name in native[p] for p in food[frame, held, s]) / len(food[frame, held, s]) for s in SPECIES}
            background = sum(name in native[p] for p in union) / len(union)
            for guild, species in GUILDS.items():
                other = GUILDS["understory" if guild == "canopy" else "canopy"]
                for bat in species:
                    r = {"frame": frame, "held_level2": held, "role": "held" if area["level2"] == held else "train",
                         "area": name, "area_level2": area["level2"], "bat": bat, "guild": guild,
                         "parent_n": int(area["parent_n"]), **{k: float(area[k]) for k in BASE + ["rel_half"]},
                         "own_resource": own[bat], "opposing_resource": math.fsum(own[s] for s in other) / 3,
                         "same_resource": math.fsum(own[s] for s in species if s != bat) / 2,
                         "background_resource": background, "own_native_taxa": len(food[frame, held, bat])}
                    assert all(math.isfinite(r[k]) for k in BASE + ["rel_half", "own_resource", "opposing_resource", "same_resource", "background_resource"])
                    assert all(0 <= r[k] <= 1 for k in ["rel_half", "own_resource", "opposing_resource", "same_resource", "background_resource"])
                    all_rows.append(r)
    frame_receipts[frame] = {"areas": narea, "parents": nparent, "folds": expected_folds,
                             "held_areas": expected_held, "predictor_rows": narea * len(expected_folds) * 6,
                             "training_only_groups": sorted({r["level2"] for r in areas} - set(expected_folds))}
assert len(all_rows) == 1830
assert sum(r["role"] == "held" for r in all_rows) == 318
assert all("observed" not in r for r in all_rows)
write_csv(OUT / "frozen_fg5_predictors.csv", all_rows)

# Exact replay only: compare old response and old unmodified prediction losses.
saved = table(RESULT / "held_predictions.csv")
response = {r["area"]: r for r in table(RESULT / "species_area_mapped_fraction.csv")}
pred_lookup = {(r["frame"], r["held_level2"], r["area"], r["bat"]): r for r in all_rows if r["role"] == "held"}
predictor_error = response_error = 0.0
old_losses = defaultdict(lambda: defaultdict(list))
for row in saved:
    frame, held, area, bat, guild = (row[k] for k in ["frame", "level2", "area", "bat", "guild"])
    q = pred_lookup[frame, held, area, bat]
    assert q["guild"] == guild
    for k in ["own_resource", "opposing_resource", "same_resource", "background_resource"]:
        predictor_error = max(predictor_error, abs(float(row[k]) - q[k]))
    y = float(row["observed"])
    response_error = max(response_error, abs(y - float(response[area][bat])))
    for model in MODELS:
        old_losses[frame, guild, bat, held][model].append((y - float(row[model])) ** 2)
assert predictor_error < 1e-12 and response_error == 0
assert len(old_losses) == 66
species_fold = {key: {m: math.fsum(v) / len(v) for m, v in models.items()} for key, models in old_losses.items()}
reported_losses = {(r["frame"], r["guild"], r["bat"], r["level2"]): r for r in table(RESULT / "species_fold_losses.csv")}
loss_error = max(abs(v[m] - float(reported_losses[key][m])) for key, v in species_fold.items() for m in MODELS)
assert loss_error < 1e-12
reported = json.loads((RESULT / "result.json").read_text())
baseline = {}
mean_error = 0.0
for frame, (_, _, _, folds, _) in FRAMES.items():
    baseline[frame] = {}
    for guild, species in GUILDS.items():
        fold_mse = {held: {m: math.fsum(species_fold[frame, guild, bat, held][m] for bat in species) / 3 for m in MODELS} for held in folds}
        means = {m: math.fsum(fold_mse[h][m] for h in folds) / len(folds) for m in MODELS}
        mean_error = max(mean_error, *(abs(means[m] - reported["frames"][frame]["guilds"][guild]["mean_mse"][m]) for m in MODELS))
        gains = {h: fold_mse[h]["CF_BG_OPP"] - fold_mse[h]["CF_BG_OWN"] for h in folds}
        mean_gain = math.fsum(gains.values()) / len(gains)
        baseline[frame][guild] = {"mean_mse": means, "primary_fold_gains": gains,
                                  "primary_mean_gain": mean_gain,
                                  "primary_relative_gain": mean_gain / means["CF_BG_OPP"],
                                  "primary_positive_folds": sum(d > 0 for d in gains.values())}
assert mean_error < 1e-12
(OUT / "unchanged_fg4_baseline.json").write_text(json.dumps(baseline, indent=2) + "\n")
receipt = {
    "status": "PASS", "FG4_artifact_sha256": PIN, "all_11_original_outputs_byte_identical_to_successful_CI": True,
    "verified_files": exact_files, "additional_input_sha256": {**PINS, "candidate_native_areas.csv": CANDIDATE_PIN},
    "model_code_imported": False, "models_fitted": 0, "new_bounded_or_clipped_scores_computed": False,
    "predictor_matrix_contains_outcomes": False, "fixed_cohort": GUILDS, "frames": frame_receipts,
    "food_set_rows": len(food_rows), "food_sets": len(food), "unsafe_reference_count": len(unsafe),
    "classification_references_excluded": ["BPR013", "BPR027"],
    "all_saved_food_references_outside_whole_held_region": True,
    "predictor_rows": len(all_rows), "held_predictor_rows": len(saved), "training_predictor_rows": len(all_rows) - len(saved),
    "old_held_predictor_max_abs_error": predictor_error, "old_response_max_abs_error": response_error,
    "old_species_fold_loss_max_abs_error": loss_error, "old_guild_mean_mse_max_abs_error": mean_error,
    "predictor_matrix_sha256": sha((OUT / "frozen_fg5_predictors.csv").read_bytes()),
    "baseline_reconstruction_sha256": sha((OUT / "unchanged_fg4_baseline.json").read_bytes()),
    "script_sha256": sha(Path(__file__).read_bytes()),
}
(OUT / "input_replay_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps({k: v for k, v in receipt.items() if k not in {"verified_files", "additional_input_sha256", "fixed_cohort", "frames"}}, indent=2))
