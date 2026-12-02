# Same ten bat species, four forest-profile scales, southern versus northern recorded-label comparison
Date: 2026-12-02. Completed after the southern 14-species and northern standalone scale analyses. This is an **exploratory cross-region stress test**, not new independent confirmation of mapped vegetation profiles; both source regions are taken from the same August 2026 GBIF download snapshot.

**Decision: the frozen geographic replication criterion FAILED.** On 1/2/5/10 km matched source-cell support, southern models retained the 1km and 2km profile increments; the separate northern sample did not show a reliable positive 1km increment over the shared baseline or a reliable 1km-over-5/10km increment. No regional ecological mechanism or flight-height scale is identified.

## Matched data and integrity
- The same previously fixed 10 taxon names in both regions. Southern: original 25,849 composite pair assignments before cross-grain support, retained **23,075 comparisons, 38 independent 200km blocks, 35 dataset providers, 10 taxa**. Northern: original 47,741, retained **29,250 comparisons, 27 blocks, 15 providers, 10 taxa**.
- The original 200-km block coordinates and provider IDs are DISJOINT between southern and northern samples (assertion passed). Original source/year cell grouping and capped pair construction unchanged; folds are geographic 200-km block holdouts (5 per region); no individual pair treated as independent statistical replication.
- Original 1km recorded-site R50 replay from the six complete-native-pixel GVSM 2020 quantiles: southern max abs error 1.23×10⁻¹² across 1,334 evaluated endpoints; northern 1.09×10⁻¹² across 1,535 endpoints. RH98 replay errors 4.97×10⁻¹¹m and 5.29×10⁻¹¹m. Source native window digests and all support criteria are in the full JSON artifact.
- Both regions use the same ten taxon-contrast projector, AR-shared baseline nuisance, ridge=.1, local climate/land cover/RH98 and common 2/5/10km RH98 height controls. R50 is the *predicted return-height quantile ratio*, not measured PAVD or actual bat flight elevation.

## Within-region held-out log-score gains (nats / recorded-label composite comparison)

| Contrast | Southern (in-domain GVSM) | Northern (out-of-domain GVSM) |
|---|---:|---:|
| 1km R50 vs same no-R50 baseline | +0.009207 | −0.001461 |
| 2km R50 vs baseline | +0.012609 | −0.002399 |
| 5km R50 vs baseline | +0.001302 | −0.001876 |
| 10km R50 vs baseline | +0.002139 | +0.000683 |
| 1km vs 2km | −0.003402 | +0.000938 |
| **1km vs 5km** | **+0.007905** | **+0.000415** |
| **1km vs 10km** | **+0.007068** | **−0.002144** |

South: R1-R5 positive 5/5 folds and 25/38 blocks, 9,999 resampled-block conditional 95% interval [+0.00293,+0.01327], delete-one-block min +0.00684. R1-R10 positive 5/5 folds and 23/38 blocks, interval [+0.00158,+0.01293], delete-one-block min +0.00608. Both clear within this fixed archive.

North: R1-R5 positive 4/5 folds but only 16/27 blocks, interval [−0.01102,+0.00982], delete-one-block min −0.00113. R1-R10 positive 4/5 folds but 17/27 blocks, interval [−0.01753,+0.00924], delete-one-block min −0.00342. Neither passes the cross-region criterion. Absolute neutral -log(2) is approximately −0.693147. Northern mean fitted log-score values are around −0.710, weaker than naive equal allocation; this argues strongly against treating the northern differences as established ecology.

## Why this doesn't prove ecological latitudinal divergence
The northern GVSM profiles come from a model applied outside its training latitude (north of 51.6°N). Northern and southern occurrence sources differ in protocols and detectability. They are geographically disjoint but not separate global species pools or fully independent trait products. We cannot distinguish forest-map extrapolation error, different ecological filtering, observational sampling or species specificity. Also, the prior northern 1–25km support used 16,731 pairs and a different baseline (2/5/10/25km height), and its R1-R25 benefit must **not** be substituted for the matched four-grain result or considered equivalent evidence.

## Reproducibility and custody
Frozen design: [DESIGN.md](DESIGN.md). Code: [run.py](run.py). Pinned sources: original [north/input/input_manifest.json](../north/input/input_manifest.json), [southern six-grain implementation](../scale_context/run.py) (same source branch). GitHub Action [46823692667](https://github.com/zuizui0223/batter/actions/runs/46823692667) completed successfully; result archive 15576946353, SHA-256 `407bfc9da8bbae12bbc92a04548d792915fd9479ec8fed28cc4778f4f7985884`, ZIP CRC validated and internal result `status=COMPLETE` and `provenance_disjoint_check=true`. This result is not claimed to generalize beyond the observed ten species and fixed source snapshot. No change to main, primary SDM non-admission, or manuscript freeze.

## Next scientifically decisive action
Acquire an independent *in-domain* 1-km species/community observation archive with dataset-year-site provenance and verify local structure products directly at the same forest sites. Train with one observational source, score held-out independent source and geographic blocks using full native-raster profile at 1/2/5/10 km. Do not call the out-of-domain northern non-replication an ecological countergradient. A separately sampled forest-structure validation is essential if the intended claim is about flight-scale mechanisms rather than source-model prediction.
