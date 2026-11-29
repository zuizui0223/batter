# V32 regional calibration and functional composition

The prespecified genus-reweighting test failed at both block sizes. This descriptive comparison uses the existing target-region mean (T) and the climate analog shifted to that regional mean (A). Both use the same target calibration fold, disjoint from the test fold. The difference asks whether source-trained climate analogs add information once the target regional mean is known. The strategy domain uses the reported diet and stratum categories. Region and trait coverage differ across cohorts. These are mapped potential assemblages.

Each cell below gives 100 × (1 − MSE of A / MSE of T), followed by the number of regions where A had lower MSE. Positive values denote improvement. Joint scores in the wing-matched cohorts average the wing and strategy losses. Values use the saved losses and region-level scores in MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json, raw result commit 387a51ced4cd4d0b46a300ad589d7f45072b1b79.

| Cohort | Species | Cells | Domain | 5 × 5 native cells | 10 × 10 native cells |
|---|---:|---:|---|---:|---:|
| primary | 234 | 7,264 | joint | +13.31% (5/6) | +10.66% (5/6) |
| primary | 234 | 7,264 | wing | -4.52% (2/6) | -7.82% (2/6) |
| primary | 234 | 7,264 | strategy | +31.17% (5/6) | +29.80% (5/6) |
| primary | 234 | 7,264 | mass | +5.48% (4/6) | +6.76% (4/6) |
| higher_coverage | 234 | 4,174 | joint | +12.41% (3/5) | +14.37% (3/5) |
| higher_coverage | 234 | 4,174 | wing | +9.54% (3/5) | +14.48% (3/5) |
| higher_coverage | 234 | 4,174 | strategy | +16.29% (5/5) | +14.19% (3/5) |
| higher_coverage | 234 | 4,174 | mass | +6.65% (4/5) | +10.97% (4/5) |
| broad | 1034 | 7,146 | strategy | +36.13% (6/6) | +39.30% (6/6) |
| broad | 1034 | 7,146 | mass | +17.68% (5/6) | +20.17% (5/6) |
| woody | 234 | 2,232 | joint | +14.50% (3/4) | +14.56% (3/4) |
| woody | 234 | 2,232 | wing | +1.62% (3/4) | +1.43% (3/4) |
| woody | 234 | 2,232 | strategy | +23.76% (4/4) | +24.27% (4/4) |
| woody | 234 | 2,232 | mass | +4.71% (3/4) | +10.43% (3/4) |

In the primary 234-species roster, the calibrated climate analog improved joint losses in five of six regions at both grains. The outlying region was Europe, with 26.0% and 37.1% higher joint losses than the target mean. Strategy improved on average across all four overlapping cohorts. The wing-domain result changed sign in the higher-coverage and woody subsets. The 1,034-species scope check uses a different roster and trait encoding and shares input maps with the primary analysis. The A–T contrast was summarized after inspecting the archived scores and was outside the primary genus test.
