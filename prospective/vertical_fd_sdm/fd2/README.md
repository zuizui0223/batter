# FD2 — range-weighted relative-height functional-diversity atlas

Executed 2026-12-04 JST. This is a deterministic scenario atlas, not a calibrated ecological SDM. It does not supersede the failed B3–B10 validation gates. The analysis uses only the original strict 280-species physical wing table, not the 10 additional B7 taxa. B3 published reference scores are replayed within 4.1e-8 with the recorded approximate Mocoa H = 26.1396 m. P0/P2/P3 were re-fitted from the pinned observation subset, not loaded from the unavailable B9 ZIP.

## Input archives (not included; exact GitHub artifacts)
Repository: zuizui0223/batter.

- b9-native-range-support.zip: artifact 15743585403, run 47138897466.
- v95b-absolute-height-profile-cube.zip: artifact 15686265288, run 47035524203.
- crane-physical-lsa-crosswalk.zip: artifact 15069663941, run 45717291943.
- b8-pinned-phylacine.zip: artifact 15738118665, run 47136758064.

The exact SHA256 pins and source member hashes are in run.py and receipt.json. b3_subset.json is included and its Git blob SHA matches 0b3be77340e5ca91868d505a9f1c4f4c0536882a. Original range data and other raw source archives are not redistributed. For B9 support replay, 5,469 is the number of coarse cells with native GEDI support, including 165 with zero mapped species. The 255-species, 98,753 species-coarse pair and 3,474,355 species-native pair totals reproduce exactly. The strict 280 trait arm yields 245 mapped species, 5,304 positive coarse cells, 93,531 species-coarse pairs, and 4,537 cells with ≥5 mapped species. No additional synonym or imputation.

## Execution
Requires Python, numpy, pandas, scipy, pyproj, rasterio, matplotlib, basemap.

```
OPENBLAS_NUM_THREADS=1 python run.py --inputs /path/to/archives --out results
python plot_atlas.py
```

- cells.csv: all mapped positive cells; primary_support means ≥5 species. Equal mapped species weights; gamma, alpha, beta, fraction for each scenario.
- regional.csv: equal-cell means on primary support; regions assigned by plurality of GEDI native cells. Region means not equal-area across unsampled territory and not observations of occupancy.
- species.csv: 245-species projection roster, trait values and reference slope; number of mapped cells and training indicator.
- relative_profiles_and_fd.npz: aligned cell/species/scenario names, 16-bin relative q, layer Rao Q, CWM (standardized log traits, order AR, WL, mass), effective species count and layer mass. These are conditional scenario metrics. The original full 280-species trait table fixes mean and SD.
- relative_FD_atlas.tif: EPSG:6933, original PHYLACINE grid, 39 bands, named band descriptions, primary support mask. All band values reopened and checked. First seven bands are gamma, alpha, beta, fraction, P2 fraction, P3 spread, richness, followed by 16 pairs of layer Rao Q and layer mass.
- held_study_replay.csv, receipt.json: fit replay, model parameters, hashes, invariants and limits. 100 sampled cells (300 direct-sum comparisons) passed; P0 beta ~0; gamma invariant; raster values pass. No new independent validation.
- atlas_preview.png: horizontal gamma and relative-height beta fraction. White is outside displayed support, not zero diversity.

## Interpretation boundary
P0, P2, P3 all have species-specific but geographically fixed relative-height q (uniform for P0). Spatial variation in beta/gamma is compositional only. The GEDI profile source restricts the forest domain; it does not determine q in this analysis. P3 uses the same flight traits as the Rao FD endpoint, so its higher beta is a model consequence and cannot establish independently observed segregation. Absolute height, MDD source sensitivity, global profile permutation null, and independent observed FD validation remain to be executed. The six P3 assumption scenarios are not sampling intervals. B3 development consists of 12 species / 15 rows / three forests. No above-RH98 inference; no abundance, occupancy, climate response, or causal forest structure claim.
