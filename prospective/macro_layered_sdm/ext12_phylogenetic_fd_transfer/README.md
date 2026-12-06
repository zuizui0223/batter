# EXT12: Wing diversity predicted without target-region trait measurements

**Status: complete analysis; broad-transfer adoption screen fails.**

Across six geographic windows and 7,976 native cells, continuous phylogenetic covariance reduces average diversity-prediction MSE by 14.03% relative to a family/genus model and 54.28% relative to exchangeable species. It does not improve against both baselines in every window. Africa and Australasia worsen relative to taxonomy; Africa and South America worsen relative to exchangeable species. The complete result is retained without choosing a successful regional subset.

Read the [decision and interpretation](../STAGE_B59_EXT12_PHYLOGENETIC_FD_TRANSFER_DECISION.md) and [frozen protocol](PROTOCOL.md). The study concerns measured-subset functional diversity of mapped potential assemblages, with all measured species in each target window withheld from fitting. It does not predict observed height, local occupancy or abundance.

## Contents

| File | Meaning |
|---|---|
| `result.json` | Primary/secondary scores, fixed adoption decision, software versions and limits |
| `source_receipts.json` | Four archive hashes and every used-member hash; range/tree/atlas checks |
| `support_plan.json` | Exact training/held species and scoring cells for all six windows |
| `measured_species.csv` | Fixed 264-species wing roster, measured AR/WL, family/genus and scoring membership |
| `fitted_models.json` | All 18 training-only fits, REML parameters, optimizer candidates and diagnostics |
| `held_moments_*.npz` | Ordered held names, raw-log predicted means, row covariance and 2-axis covariance for all models |
| `held_species_predictions.csv` | Species-level predicted/observed standardized traits and covariance diagonals |
| `primary_cell_predictions.csv.gz` | All 7,976 observed Q, expected Q, mean-only/covariance contributions and support fields |
| `block_scores.csv`, `region_scores.csv` | Exact primary and fixed secondary loss aggregations |
| `native_grid_predictions.npz` | Eight 142×360 native-grid bands, EPSG:6933, affine transform and NaN nodata |
| `wing_fd_transfer.png` | Regional prediction errors and their geographic pattern |
| `wing_fd_transfer.svg`, `plot_ext12.py`, `plot_metadata.json`, `ne_110m_land.geojson` | Editable figure, rendering code, source/scale receipt and geographic background |
| `run_ext12.py`, `phylo_engine.py` | Frozen empirical runner and mathematical engine |
| `check_phylo_engine.py`, `phylo_engine_synthetic_checks.json` | Pre-score numerical checks on artificial inputs |
| `pre_score_review.json` | Independent formula/implementation review before empirical fitting |
| `independent_replay.py`, `independent_review.json` | Independent verification of source joins, selected fits, moments and reported scores |
| `release_manifest.json`, `verification.json` | Exact release bytes and final verification |

Q uses the **sum** of squared differences in the two B57-standardized log axes. It matches B58V's diversity convention; the earlier B57 cell-Q export averaged the two axes. Expected Q includes the conditional-covariance term. Mean-only imputed traits are not the primary diversity forecast.

## Reproduce

The implementation was frozen in commit `3d238d7ff6c44c6c7735ea2d7d2b7e8aa7400931`, following protocol commit `bd6b04995ce8d777ce2d2b7bd54b182cb413e7d0`. The empirical analysis ran once with Python 3.12, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0. Exact versions are also in `result.json` and `requirements.txt`.

Place the four original GitHub Actions ZIP files in a directory, named `15911971675.zip`, `15909063358.zip`, `15738118665.zip` and `15977111477.zip`. These IDs refer to repository `zuizui0223/batter`; all expected hashes are fixed in the protocol and runner. The original archive may be retrieved through the repository's authenticated Actions artifact endpoint while retained. The script does not silently replace an unavailable or mismatched source.

```bash
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_ext12.py --inputs INPUT_ZIP_DIR --out NEW_OUTPUT_DIR --protocol PROTOCOL.md
```

Use `--prepare-only` to validate source bytes, support and original atlas Q without fitting the new models. No original range masks are included in this release. The exported moments and scored-cell table preserve the completed forecasts even if an upstream Actions artifact later expires.

To independently reconstruct the selected-parameter predictions and scores, without running any optimizer:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python independent_replay.py --inputs INPUT_ZIP_DIR --results RELEASE_DIR --review-json NEW_REVIEW.json
```

To check release bytes and principal invariants without the input ZIPs:

```bash
python verify_release.py RELEASE_DIR
```

To redraw the figure from the saved numerical outputs and pinned geographic background:

```bash
python plot_ext12.py --results RELEASE_DIR --land RELEASE_DIR/ne_110m_land.geojson
```

The independent source-and-algebra replay passed 3,745 checks with maximum absolute disagreement 9.09e-13. It does not repeat extraction from the original ecological literature, re-extract posterior trees, or claim that numerical agreement establishes ecological validity.

The NPZ map has `values[band,row,col]`, `bands`, `transform`, `epsg`, and `nodata`. Its eight bands are measured Q, IID expected Q, TAX expected Q, PHY expected Q, PHY mean-only component, PHY conditional-covariance component, wing coverage and known species count. Every band has the same 7,976 valid cells; the other native pixels are NaN. This is a scored forecast map, not a newly calibrated whole-world trait or height atlas.

## Provenance and scope

B8 covariance derives from [PHYLACINE 1.2.1](https://github.com/MegaPast2Future/PHYLACINE_1.2), averaging 20 normalized source-tree covariance matrices. Its original NEX SHA and exact indices are in `source_receipts.json`. The average matrix is used as a prediction kernel; no time-unit distances or tree-uncertainty interval are inferred. Measured wing values and their fixed scaling are inherited unchanged from the exact B57 archive; range and atlas inputs are inherited unchanged from B54/B58V.

The figure background is [Natural Earth land geometry](https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_land.geojson), retained at the exact SHA256 in `plot_metadata.json`. It is contextual only and never enters fitting or scoring. Natural Earth makes its map data available in the [public domain](https://www.naturalearthdata.com/about/terms-of-use/).

The comparison shares a compiled measurement source and uses range-defined potential assemblages. Hidden known species are not assumed representative of all taxa with genuinely missing measurements. The six window folds share species across folds, and cells repeat species measurements. Consequently no cell-wise p value or causal interpretation is attached to these prediction scores. The release keeps both regional failures and the aggregate improvement, and does not replace the measured atlas.
