# PR #133 reproduction and correction audit (2026-12-28)

Replayed on original PR head `b57de94d8cf0c3e0e018368f8c09a55edb502f4f` from the actual repository inputs without changing the source data or original random seeds. Python 3.12.16, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0; single BLAS/OMP thread. This is a computational reproduction, not an independent dataset or a preregistered confirmation.

Run from the repository root (original scripts produce historical as well as corrected outputs):
```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd analysis/shared_plant_bone_v1 && python run.py && python fingers.py)
(cd analysis/finger_roles_v1 && python run.py && python recheck.py && python recheck2.py && python report_holm.py)
```

The original output CSVs remain byte-preserved as archival baselines. Replay comparison used exact matching for all P-value fields, and numeric relative tolerance 1e-12 / absolute tolerance 1e-14 for floating point roundoff. All 4 tables reproduced:

| CSV | Rows |
|---|---:|
| shared_plant_bone_v1/results/pairs.csv | 617 |
| shared_plant_bone_v1/results/tests.csv | 16 |
| finger_roles_v1/results/tests.csv | 16 |
| finger_roles_v1/results/partial.csv | 9 |

The shared-plant run log, finger-role run log and recheck log matched after removal of timings/blank lines; the individual-digit historical log matched as the suffix of the replay (the imported run module prints its own report first).

## Interpretation check

- Original two primary contrasts: both Holm P=.446 (unsupported).
- All Phyllostomidae: 41 species / 26 forests, D3 partial r=.47732795 (P=.0046), D5 partial r=−.48229623 (P=.0038), exploratory, unadjusted.
- Non-fruit Phyllostomidae: 14 species / 16 forests, D3 partial r=.57325695 (P=.0306), D5 partial r=−.79691348 (P=.0001).
- New exploratory Holm sensitivity across the four individual-digit A/B comparisons is computed by `report_holm.py`; D3/D5 adjusted P values: A=.6878/.6878, B=.0918/.0004.
- Shared plant, different genera: 25 forests, 23 species, ratio-slope phylogenetic P=.0572, original Holm P=.1716. The shared-plant condition does not establish identical local food resource use. After corrected individual-digit testing, neither the fruit-only broad panel nor the food-adjusted subset establishes both digit relationships.
- The correction does not change the historical tests/outputs or present them as valid. It removes superseded significance claims from the current shared-plant evidence table and labels historical CSV/log files. See both RESULT.md files plus results/README.md.

## Sensitivity replay: PASS

All five original Python commands exited 0. The full recheck2 log matched its archived reference after removal of timing/blank lines. For B, D5 retained its negative sign in all species/forest/genus omissions: maximum P=.001 (species), .0005 (forest), .0385 (genus). With mass held, r=−.79801672 and P=.0001. D3 dropped to r=.25, P=.536 after omitting Desmodus; mass-adjusted P=.1381. For the full family, omitting Phyllostomus raised D5 P to .1005. The calibrated null simulation reproduced B D3/D5 false-positive rates .13/.005, and full-family .07/0 (0 of 200 simulations). These values do not imply exact calibration or zero population false-positive probability. The shared-plant direct-ratio correlation/tree null reproduced P=.055 and its simulated false-positive rate .0575.

The four original CSVs were restored after numeric comparison so the original checksums and provenance of superseded outputs remain intact. `exploratory_holm.csv` is a new derived result. This replay verifies computational reproducibility; it does not establish causal biomechanics, same-guild effects or phylogenetic transfer to another dataset.
