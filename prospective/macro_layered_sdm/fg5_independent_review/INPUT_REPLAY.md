# FG5 independent input replay

Status: PASS before fitting any new bounded model. This audit uses the fixed FG4 result artifact and separately reconstructs every predictor for both training and held areas. It does not import the FG4 fitting module, rerun old models, or compute new bounded/clipped model performance.

## Fixed data and checks

- FG4 successful-CI ZIP SHA256: `e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a`.
- All 11 original result files in the local FG4 directory are byte-identical to the artifact.
- Same six bats: Artibeus obscurus, A. lituratus and Chiroderma villosum (canopy); Rhinophylla pumilio, Carollia perspicillata and C. brevicauda (understory).
- Core: 25 areas, 1,094 parent cells, held groups79,80,82,83,84; 24 held areas.
- Broad: 30 areas, 1,153 parent cells, held groups79,80,82,83,84,85; 29 held areas.
- Group81 remains training-only. Fold eligibility is independently recomputed from area metadata.
- All 2,302 saved food-set rows refer to taxa in the pinned native distributions, with the scoped Piper-aduncum-L. native-area addition. None of the supporting references is unsafe, one of the two excluded classification sources, or located in the held level2 region.

## Outcome-free predictor matrix

`frozen_fg5_predictors.csv` has 1,830 rows: 1,512 training and 318 held. Its key is `(frame, held_level2, area, bat)`; `area_level2` is distinct from the held fold ID. `role` is `train` or `held`. The matrix contains the 13 inherited environmental predictors, relative-upper-half foliage, own/opposing/same/background resource fractions and food-set size. It contains no response, prediction or fitted coefficient.

For every area, own resources are an equal-taxon native-presence fraction; opposing resources are the equal-species average over the other guild; same resources are the equal-species average over the other two same-guild bats; background is an equal-taxon fraction over the six-bat union. The matrix is unstandardized; any later model must derive scaling from its training rows alone.

Matrix SHA256: `1d68821de5fd11f22c45ef828260185b143961ea66b89f5efbf62b58281d6f45`.

## Exact historical baseline replay

All 318 old held predictor values match within1.11e-16, old responses match exactly, old66 species-fold losses match within2.23e-16, and guild-mean MSEs match within2.78e-17. `unchanged_fg4_baseline.json` preserves these historical metrics without refitting or clipping.

Complete byte hashes, counts and numerical discrepancies are in `input_replay_receipt.json`. Reproduce with:

```bash
python fg5_work/review/replay_fg4_inputs.py --fg4-root fg4_work --out fg5_work/review
```

The supplied FG4 root must contain `fg4_results/`, `inputs/` with the pinned original ZIPs and area-group map, and `fg3_source_audit/candidate_native_areas.csv`. The new FG5 protocol and models are controlled by the parent task; this input audit does not prescribe or validate a new fit.
