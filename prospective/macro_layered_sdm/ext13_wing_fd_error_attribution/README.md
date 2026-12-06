# EXT13 release — fixed wing-diversity error attribution

**Complete, independently verified descriptive attribution.** The original EXT12 no-adoption decision remains in force. See [the decision](../STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_DECISION.md) for the complete interpretation and all regional exceptions.

## Read the result

- `result.json` contains the fixed comparison, source scope, all global/regional/class readouts, original adoption decision and production checks.
- `region_global_decomposition.csv`, `class_decomposition.csv` and `species_prediction_diagnostics.csv` are the compact exact tables.
- `cell_decomposition.csv.gz`, `block_decomposition.csv`, and full pair/species tables retain all signed contributions. `top5_pairs.csv` and `top5_species.csv` are deterministic summaries, not tests.
- `native_error_attribution.npz` has 15 bands, the original 142 × 360 EPSG:6933 geometry and exactly 7,976 valid cells per band. Negative values are meaningful.
- `wing_fd_error_attribution.png` / `.svg` are the presentation figure. The unchanged production figure remains `regional_signed_gain.png` / `.svg`. `plot_metadata.json` records the plotted values and source hashes.

BF means different families; BG means same family/different genera; WG means same genus. Q sums squared standardized differences over two log-wing traits. A positive gain is a reduction in complete Q squared error from TAX to PHY. Pair/species allocations are not causal effects, local coexistence measurements, phylogenetic-age bins or fractions of explained variance.

## Verify the stored release without recalculating predictions

Run from the repository root:

```bash
python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/verify_release.py prospective/macro_layered_sdm/ext13_wing_fd_error_attribution
```

`release_manifest.json` covers the delivered files and the top-level protocol/decision; `verification.json` records the release check. `output_manifest.json` is the unmodified manifest produced by the one successful empirical attribution run. `independent_review.json` and `export_review.json` document separate mathematical and export verification. The original EXT12 release remains in the sibling `ext12_phylogenetic_fd_transfer` directory at commit `8a3523f2a172ada46316eb57dc21468b9e2e6d0e`.

## Reproduce the fixed attribution if a numerical rebuild is needed

The work is already complete; these commands document reproducibility and do not imply that a repeat fit is required. Install the versions in `requirements.txt`. Provide the original B54 artifact `15909063358` ZIP at the indicated path; SHA256 must be `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`. The source EXT12 manifest is pinned to `4b31ec843c6f0cb0b547aec8d89b1b9b8a7abbb621b0fca0b574753597b1c2cd`.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/run_ext13.py \
  --ext12-source prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer \
  --range-zip ext12_work/inputs/15909063358.zip \
  --protocol prospective/macro_layered_sdm/STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_PROTOCOL.md \
  --protocol-commit 36be501b45415b91a79ad01afde4f5692e27fe42 \
  --protocol-sha256 94c4b565b07cf9213bcf0a294254d934e96b43193e484af22a1f2074f18078eb \
  --out ext13_reproduction

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/independent_replay.py \
  --ext12-source prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer \
  --range-zip ext12_work/inputs/15909063358.zip \
  --production ext13_reproduction \
  --out ext13_reproduction_independent_review.json
```

No optimizer or new model fit is used by either script. `--prepare-only` on the main script verifies original source hashes, schema, roster and support without calculating components. Outputs should go to a fresh directory to keep the stored release immutable.

## Ancillary resource-support audit

`resource_support_audit.md` / `.json` preserve source admission and the overlap review that selected this bounded next step. They are not an EXT13 effect result. The source-only reproduction uses B54 artifact `15909063358`, B58V artifact `15977111477`, and the pinned TDWG geometry included as `resource_support_sources/level3.geojson`:

```bash
python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/reproduce_resource_support_audit.py \
  --b54 ext12_work/inputs/15909063358.zip \
  --atlas ext12_work/inputs/15977111477.zip
```

The script reads only range support and the documented area crosswalk/held-area support columns for this audit. It does not refit or rescore the resource model. Source/member hashes, CRCs, the full taxon/area rosters and parallel-stage context are in the receipt. Raw source ZIPs are reused rather than copied into this release.
