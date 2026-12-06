# B59-EXT11 — verified source admission for forest resources and tower activity

2026-12-06 JST. Parent research branch commit `924d08eff8d6949a37cdd71ff37ba77005d54546`.

**Two previously blocked B59 sources are now available as checked, normalized tables.** The release resolves the original-file access stops for Hendel (Black Forest) and McKay (Marker windpark). It does not add an independently calibrated species-level forest-height model. No ecological model was fitted and no previous failed test was rerun.

## Start here

1. Read `verification.json` and the two `source_audit.json` files for counts and admissible interpretation.
2. Use `norway/paired_tower_nights.csv` for the 70 explicitly paired active nights. The `fully_resolved_count_pair` field identifies the 69 pairs without a count-classification conflict. Both detectors are on one tower.
3. Use `norway/camera_bat_hour_join.csv` for observed ground-camera/acoustic event joins. There are 845 supported event joins; no hour has verified recording uptime for a complete hourly detection rate.
4. Use `hendel/hendel_original_values.csv` with `hendel/hendel_sampling_support.csv`. The 65 plot rows are preserved; the paper's 64-plot analysis roster and row-specific understory imputation status remain unresolved.
5. Consult `source_admission_registry.json` before acquiring or analysing the same literature sources again.

## What the measurements mean

| Source | Measured quantity | Sampling grain | Current use |
|---|---|---|---|
| Hendel, Black Forest 2020 | Mean active one-minute intervals per night; light-trapped moth counts/richness; pitfall-averaged beetles; forest covariates | 65 archived plot aggregates, four bat response labels | Resource/context archive; no paired bat heights and no confirmatory 64-plot reproduction |
| McKay, Marker 2020, tower | Normalized source acoustic label tokens at method heights45/95m | 70 paired nights on one tower;69 fully resolved count pairs | Conditional recorded activity support, with orientation and height-caption caveats |
| McKay, Marker 2020, ground | Annotated acoustic clips and insects visible in valid camera images | 951 total active site-nights including140tower nights;2,045camera hour windows | Event joins and provenance checks, with incomplete hourly uptime retained |

Hendel's bat activity averages the first and third nights; moth trapping occurs on the second night. Bat microphones were at1.8m and moth traps at1.4m according to the study protocol, not a per-row height measurement. Beetle sampling start dates precede bat/moth campaign starts by11–115days; the approximately36-day pitfall sampling duration means some windows may overlap. Twelve plots' understory values were regression estimates according to the paper, but their row identifiers are absent from the archived table. The source has65 unique plots whereas the publication analyses64; no record was deleted to force a match.

For Norway, the archive contains27,516 exported acoustic rows and26,742 site+canonical-file keys. There are774 repeated keys:703 have matching relevant metadata and71 have conflicting export labels/metadata. Separately45 keys combine automatic Noise with a manual bat label, with7 keys overlapping the export conflicts. All109 unresolved keys have missing label/guild/behaviour counts; affected session totals are explicitly partial. The unresolved tower record is MetB on2020-08-03. MetA→45m and MetB→95m follows the pinned author code and article methods; the figure caption reports90m for the upper recorder. Directions north/east differ. Neither actual uptime nor detection kernels are available, and there are no tower insect samples.

The776 invalid insect images remain missing. Camera hours without archived bat clips remain missing rather than zero; an active-night record is not proof of every-hour uptime. `DURATION` is audio clip length and is never used as monitoring effort. `count_ready` means the archived count has no unresolved classification/export conflict; it does not indicate ecological calibration. An event join is not a detection-rate observation.

## Contents and provenance

- `verified_source_manifest.json`: six original files matched against official Dryad sizes and SHA256 digests. Both datasets are distributed under CC0-1.0.
- `source_admission_registry.json`: source identity, prior-use checks, new candidate exclusions and eligibility boundaries. This is a bounded audit, not an exhaustive global literature review.
- `hendel/`: exact original-value CSV, sampling support,260 linked response rows (not260 independent sites), audit and output manifest.
- `norway/`: canonical clip keys, duplicate and classification-conflict ledgers, code dictionary, active-night counts, tower tables, camera event joins, audit and source/output manifest.
- `normalize_hendel.py`, `stage_b59_ext11_norway_intake.py`: deterministic extraction from the pinned original files.
- `verify_release.py`: independent standard-library readback and source rehashing.
- `release_manifest.json`, `verification.json`: release-file checksums and verification result.

Yoh and Erasmy recovered uploads match exact previously analysed archive hashes. Gomes, Supi and Pounsin were also already used in the project. Nigeria Tanshi2019 was absent from the checked B24/B49 inventory, but published species counts pool ground/canopy strata. Kenya Rainho2023 reports paired20/35m detectors, but its repeated raw acoustic table is available only on request. No author was contacted. These findings do not establish that no suitable public dataset exists elsewhere.

## Reproduce

Python3.11+ was used with pandas2.2.3, NumPy2.3.5 and openpyxl3.1.5. The original files are identified by the official dataset/file URLs and digests in the source manifest. The scripts operate on local original bytes; they do not require or implement a download workaround.

```bash
python normalize_hendel.py --xlsx ORIGINAL_HENDEL.xlsx --out hendel
python stage_b59_ext11_norway_intake.py ORIGINAL_NORWAY_DIRECTORY norway
python verify_release.py RELEASE_DIRECTORY --hendel-xlsx ORIGINAL_HENDEL.xlsx --norway-source ORIGINAL_NORWAY_DIRECTORY
```

Running the verifier without the two optional raw-source arguments checks the release tables and manifest. A recorded raw-source hash check requires the actual original files. Preserve the release manifest as supplied; edits or regenerated tables that differ must not pass as the same release.

## Primary references

- Hendel et al. dataset: https://doi.org/10.5061/dryad.xksn02vr1 ; publication: https://doi.org/10.1111/1365-2664.14822 . Official file3563140, version323544,15,919bytes.
- McKay dataset: https://doi.org/10.5061/dryad.x0k6djhrp ; publication: https://doi.org/10.1002/wlb3.01168 . Official version266552, five original files.
- McKay author cleaning code: https://github.com/airmckay/Bats-Insects-BorealForest-WindPark/blob/3239b70c7034d42f2a161cee2a73e0e65904b1e4/1.%20Cleaning%20Bat%20Acoustic%20Data.Rmd . Source identity/behaviour parsing and two documented rechecks are used; the published filtering/model pipeline and pass totals are not claimed to have been reproduced.
- Tanshi et al.2019: https://doi.org/10.11609/jott.5294.11.14.14788-14801 .
- Rainho et al.2023: https://doi.org/10.3390/biology12081116 .

Decision: **SOURCE_ACCESS_STOPS_RESOLVED_PARTIAL_OBSERVATIONS_ADMITTED_NO_NEW_SPECIES_HEIGHT_CALIBRATION**. Previous EXT8/9/10 and B59T/U/S decisions remain in force. The separate macro wing/sensory analysis branch is not modified.
