# B60B executed decision — no supported differential disparity association or spatial increment

2026-12-06 JST. **COMPLETE.** The predeclared limited-region association screen fails, the held-spatial-block increment screen fails, broad geographic support is unavailable, and the reference-restricted null stops for insufficient support. Do not add the proposed foliage-dependent acoustic-versus-wing disparity term to the SDM on this evidence.

日本語要旨：欧州・北米の638セル、無脊椎動物食と記録された25種について、葉層の多様さに対する音響形質と翼形質の多様性の応答差を検定した。科と粗い採餌分類から期待される変化を差し引いた差の係数は -0.01958、置換 p = 0.829、空間ブロック区間 [-0.13441, +0.14377]。欧州と北米で符号が異なる。葉層指標を追加した空間外予測の平均MSEは0.82%悪化した。地域・被覆・資料の制約を残し、この追加項は採用しない。

## 1. Frozen question, execution, and support

This is a same-source exploratory extension of B60A, not an independent replication or revision of its decision. B58D tested trait CWMs; this stage tests **within-cell trait disparity on the identical measured species roster**. It uses measured forest profiles and potential range assemblages, not hypothetical bat-height allocations. The two-domain difference is explicit: summed four-dimensional squared-Euclidean Rao Q would only add the wing and acoustic Q values and would not create a measure of complementarity.

- [Protocol initially frozen at 0cae338](https://github.com/zuizui0223/batter/blob/0cae338b0758238d91e0738d3f22df6ee4b83ba7/prospective/macro_layered_sdm/STAGE_B60B_MATCHED_DISPARITY_FOREST_PROTOCOL.md); [pre-score interval-direction clarification at 8a504b5](https://github.com/zuizui0223/batter/blob/8a504b5b32fcfe450001f95986259fc696d34e07/prospective/macro_layered_sdm/STAGE_B60B_MATCHED_DISPARITY_FOREST_PROTOCOL.md). Both preceded all B60B effect calculations.
- [Core analysis 1ef8fa5](https://github.com/zuizui0223/batter/blob/1ef8fa5f64c296191ea3a37a567ab76ab3120229/prospective/macro_layered_sdm/stage_b60b_matched_disparity_forest.py); [spatial implementation 4ee74b8](https://github.com/zuizui0223/batter/blob/4ee74b8b4d704e416e7683cd44c41af783bb65f7/prospective/macro_layered_sdm/stage_b60b_spatial.py); workflow d5bf488d1dd05f0d210c18a183b91a33eb94809c.
- [Run 47644855441](https://github.com/zuizui0223/batter/actions/runs/47644855441), job 146067320998: **SUCCESS on the first attempt**. No score rerun, outcome-dependent model repair, source change, or threshold search.
- [Artifact 15984864275](https://github.com/zuizui0223/batter/actions/runs/47644855441/artifacts/15984864275), `b60b-matched-disparity-forest`, 3,199,529 bytes; SHA256 `9f218fcfea3ec655902ecce4853976be94466489a7c332735d94fce583ca8864`. Downloaded hash and ZIP CRC pass. Current expiration: 2027-01-05 20:38:24 JST.

Inputs are B60A artifact 15984291731 (SHA256 `aa3859809cfa68cc96dc73bd3e2f7c4601925b31c2f638b34ab0225e5c083bd2`), B58V artifact 15977111477 (`61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1`), and B54 range artifact 15909063358 (`1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`). Every archive hash, CRC, selected member hash and the original range census were checked. The support-only plan was generated before effects and reproduced exactly by scoring.

The source intersection has 60 taxa. The primary requires at least five joint-known taxa per cell, at least 25% of all mapped richness, at least 100 cells/ten 5x5 blocks/eight 10x10 blocks per region, and a full-rank inherited environmental design. These fixed conditions retain:

| Primary region | Cells | 5x5 blocks | 10x10 blocks | Weighted joint-trait coverage |
|---|---:|---:|---:|---:|
| Europe | 250 | 33 | 12 | 48.3015% |
| North America | 388 | 38 | 16 | 56.4388% |
| Equal-region target | 638 | 71 region-specific blocks | 28 region-specific blocks | 52.3701% |

Africa 36, East Asia 2 and South America 15 cells pass the cell-level trait gate but fail regional admission. The >=4-region broad-inference gate therefore fails **before effects**. This is not a global sample of bat ecological responses.

The primary union contains **25 taxa and 146 mapped pairs**, all with a reported diet profile entirely assigned to invertebrates. Its four active family/profile blocks are Molossidae/A (2 taxa), Rhinolophidae/A (2), Vespertilionidae/A (16), and Vespertilionidae/S (5); A/S remain literal source codes. The primary has 19 exact acoustic reference strings. It cannot test the earlier plant-feeding resource result. Coverage describes the measured subset in selected cells, not global representativeness.

The source forest region assignments are retained. Two of all 3,774 forest parents (20251 and 20254) are assigned South America in the forest table and North America in the range-window table. They are disclosed in the source receipt; they do not change the primary Europe/NA support. The native range grid is EPSG:6933, 142 x 360, approximately 96.5 km cells; GEDI information is aggregated to this grain. Neither a native cell nor its range overlap establishes local coexistence.

## 2. What was estimated and what happened

For each domain, define disparity as Q/[2(1-1/k)], the mean distinct-pair squared trait distance per standardized axis. Wing and acoustic domains each have two axes and retain B60A's original full-source log scales. The factor removes self-pair mass and the mechanical finite-richness factor; it does not correct missing traits.

An exact reference expectation is obtained by reassigning whole four-vectors within the active **family x literal coarse-profile** blocks. Within-block donor pairs exclude self-pairs; cross-block donor pairs use all combinations. Subtract this reference from each domain's observed cell disparity. The primary response is acoustic residual disparity minus wing residual disparity. Positive foliage slope would mean a larger acoustic-relative-to-wing departure from that repertoire as foliage entropy increases. This is a taxonomic label-exchangeability comparison, not evolutionary branch-length control or a measure of realized resource-niche overlap.

Regional regressions retain all inherited environmental controls, richness and coverage terms. Only land_area_m2 is removed as an exact affine duplicate of land_fraction. The final designs have 25 columns including the intercept, condition numbers 297.24 (Europe) and 250.63 (NA). Predictors are regionally standardized using equal five-grid-block/cell weights; response units remain fixed. All slopes below are per one weighted regional SD of foliage entropy, with the other controls held fixed; they are not correlations or standardized-response CWM coefficients.

| Foliage slope component | Europe | North America | Equal-region mean |
|---|---:|---:|---:|
| Observed wing disparity | -0.198041 | -0.352956 | -0.275499 |
| Observed acoustic disparity | +0.349086 | -0.187239 | +0.080924 |
| Wing departure from repertoire expectation | -0.186577 | -0.205946 | -0.196262 |
| Acoustic departure from repertoire expectation | -0.305525 | -0.126159 | -0.215842 |
| **Acoustic-minus-wing departure** | **-0.118948** | **+0.079787** | **-0.019581** |

Before subtracting the taxonomic repertoire expectation, the equal-region acoustic-minus-wing slope is +0.356422394251. The corresponding reference-expectation slope is +0.376003128050. Their difference is **-0.019580733799**. Thus a superficially positive differential pattern is compatible with the changes expected from the fixed taxonomic repertoires and their geographic composition. This algebraic comparison is not a percentage of variance explained or a causal attribution to ancestry.

The frozen primary null permutes the same AR/WL/frequency/duration four-vector together within each block, once globally per draw, retaining shared species identity across regions. All support gates pass: four movable blocks, 25 movable taxa, 146 nonzero pair influence coefficients, 1,999 distinct statistics. The exact null expectation is zero. The observed statistic is -0.01958073379915, null mean +0.00134596217135, SD 0.08816572007729, central 95% null interval [-0.17023857950714,+0.17117036782385]. There are 1,657 equally or more extreme draws; **p=(1657+1)/(1999+1)=0.829**. The null interval is not an interval for the true effect.

All 1,999 spatial bootstrap indices are jointly valid in both regions. The primary equal-region difference-slope interval is **[-0.134412845349,+0.143765065718]**. Europe and NA have opposite observed signs. Domain intervals also include zero: wing [-0.384009111388,+0.047572579268], acoustic [-0.352484887044,+0.010296384564]. The negative domain point estimates do not establish general filtering of either trait domain. Bootstrap uncertainty is conditional on the fixed taxa, reference and geographical block convention.

The reference-string-restricted diagnostic has only **three movable blocks/seven taxa**, below the fixed four-block/20-taxon minima. Status **SUPPORT_STOP**, no p. Its exact expected statistic is -0.010067988265 under the finer restriction; it is not zero and is not an estimated source-bias correction. Identical reference strings would not guarantee comparable recordings. Source robustness remains unresolved.

## 3. Spatial prediction and predeclared sensitivities

The baseline model contains the inherited covariates without within-column foliage entropy; the augmented model adds that single term. Both use exactly the same held cells, training-only predictor scales, and fixed full-roster disparity endpoint. There are no fold failures: all 638 primary cells are predicted once in 28 paired-valid held 10 x 10 block folds. MSE is averaged equally over blocks and then regions.

| Region | Baseline MSE | With foliage entropy | Relative MSE change | Improving blocks |
|---|---:|---:|---:|---:|
| Europe | 0.016824367863 | 0.016633251286 | -1.1360% | 6/12 |
| North America | 0.022273538759 | 0.022784867641 | +2.2957% | 6/16 |
| Equal-region mean | 0.019548953311 | 0.019709059464 | **+0.8190%** | **12/28** |

The error gain is -0.000160106153 overall (negative means worse). NA worsens and only 42.857% of folds improve, below the predeclared two-thirds rule. **The spatial-increment screen fails.** This predicts an exported range/trait response at held locations, sharing species measurements and the reference pool; it is not independent source or species validation and never forecasts measured bat heights.

| Arm | Cells | Active taxa | Regions | Weighted trait coverage | Difference slope |
|---|---:|---:|---:|---:|---:|
| Primary, five-grid weights | 638 | 25 | 2 | 52.37% | -0.019581 |
| Same primary cells, eight-grid weights | 638 | 25 | 2 | 52.92% | +0.035851 |
| At least 50% coverage | 418 | 25 | 2 | 57.16% | +0.059595 |
| No coverage cutoff, minimum five taxa | 2,442 | 55 | 5 | 27.88% | +0.194015 |

These secondary arms receive no new primary p values. The sign changes under weighting and coverage confirm that there is no stable primary directional claim to promote. The low-coverage arm is a different measured-subset target, not a rescue for missing global coverage. Its active reference roster changes from 25 to 55 taxa, so expected disparities can change even for a shared cell; its difference is not attributable solely to adding locations. Its regional slopes are Africa +0.135073, East Asia +0.723576, Europe +0.045537, NA -0.028845 and South America +0.094734. The large EastAsian descriptive value is retained without selecting it as a new hypothesis result.

## 4. Verification and deliverables

Source counts, exact taxonomy and prior B60A trait counts/coverage match. Original B60A wing and acoustic Q values replay on all 638 primary cells with maximum errors 1.78e-15. Direct pair and moment representations of disparity agree, as do full regression, partial-regression influence and signed species-pair influence calculations. A genuinely shuffled first draw was checked by recalculating cell responses and refitting the regression. The largest production arithmetic difference across all recorded checks is 1.11e-12. The archived workflow confirms exact GeoTIFF readback for pixels, band descriptions, CRS and transform.

The independent [replay script](stage_b60b_independent_replay.py) and [audit record](b60b_independent_review.json) report **PASS**. Without importing either production module, the replay verified output/member bytes and the original range archive, reconstructed all 638 primary endpoints by explicit species-pair sums, independently refit partial slopes and all 28 held-block model pairs, and reproduced 146 pair influence coefficients, reference expectations and all decision gates. Maximum absolute disagreement is 5.78e-13. The stored null was re-ranked and the stored bootstrap table checked for joint validity, component closure and percentile intervals; no new random assignments were generated. Original trait standardization, environmental-source derivation, secondary scores and raster readback were not independently repeated.

```bash
python stage_b60b_independent_replay.py ARTIFACT_DIR RANGE_ZIP REVIEW_JSON
```

The artifact directory must contain the pinned `b60b.zip` and its extracted members; RANGE_ZIP is the separately supplied original B54 archive. Source and derived-data checks are explicit in the audit record.

The artifact has 16 files: frozen protocol; core and spatial source scripts; support plan and full result JSON; all 60 source taxa with primary membership; four arm cell tables; 146-row primary pair-distance/expectation/influence table; 1,999 primary null draws; 1,999 bootstrap rows; 28 held-fold scores; 638 held predictions; and the eight-band native-grid GeoTIFF. No raw species range masks are included.

`matched_forest_disparity.tif` maps observed wing/acoustic disparity, expected wing/acoustic disparity, the two residual disparities, their difference, and measured foliage entropy. Each band contains exactly 638 valid primary cells. It is a map of measured-subset functional geography, with no new bat vertical allocation and no extrapolation beyond admitted support.

| Reproducibility object | SHA256 |
|---|---|
| Full output ZIP | `9f218fcfea3ec655902ecce4853976be94466489a7c332735d94fce583ca8864` |
| `result.json` | `704dad8a00e0306d37923896bc5f44be12a8ece3ef3388cb1197bd8edd4c6d12` |
| `support_plan.json` | `7d58aa141cae138115f4671a1072e8d080188109ea9dba0a73117ccbf2504a88` |
| `primary_cells.csv.gz` | `62d4dd7f7d05e6b9df491119e282764a447e6d6df3b2449ebc379cdb5a777465` |
| `primary_pair_influences.csv` | `d7f5b029cc1d85c5ed8affab050db3f071787efa4fc2d67e8b530fba057fccf2` |
| GeoTIFF | `e2767ebdf6c910818a45f169bc9806f63abefdb1843d6b00ad562966623668ea` |

## 5. Integration decision

**NO_DIFFERENTIAL_DISPARITY_INCREMENT.** Keep the exact matched-trait map, null and held-prediction outputs as completed negative evidence. Do not add a foliage-dependent acoustic-versus-wing disparity term, reinterpret the low-coverage sensitivity as a primary positive result, or adjust thresholds/covariates to seek significance. Failure to detect the proposed differential response is not evidence that forest structure has no ecological effects.

B58B coarse-breadth failures, B58D CWM results, B60A's unconfirmed pair complementarity, and the separately supported plant-resource/diet findings keep their original scopes and decisions. This 25-taxon invertebrate-feeding primary cannot contradict or validate plant-resource effects. The new result does not calibrate height use, demonstrate local competition or niche partitioning, or establish a causal environmental filter. Work is saved on `prospective/macro-foliage-richness-20261206`; no merge or main change is included.
