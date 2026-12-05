# FD42 — conditional absolute-height PAVD reconstruction and vertical compression

Frozen protocol bc2a352bc79f646d1daddac40c61f3c2ce95b666. Successful [run 47481825572](https://github.com/zuizui0223/batter/actions/runs/47481825572), job 145554295958, artifact 15916626671, SHA256 sha256:a0ead3c1bbf7fbde677c99fc5854a978a54418123de346dda754eb3573a97f9a from Actions registry (not locally rehashed output ZIP). Exact V95B and V83 archive/member pins, source grid and complete 16-band count/mask verified. 167361 native forest-screened cells in six regions; 477 480-km and 174 960-km region-separated blocks, all 16 held folds supported with one-native-cell buffer. 24508 recorded numerical/assertion checks, maximum discrepancy 4.440892098500626e-15. All 54 fitted model-setting scores, 63 contrasts and 18 known-coarse reconstruction scores produced; explicit per-row loss audits and exact float32 raster readback. Main unchanged.

## Model and estimand

Measured 5m-band plant-area masses normalized by exact measured integrated PAVD A over 0–80m. H is mean RH98, not a hard maximum; no clipping or relative-coordinate interpolation. Known summaries (including measured total A) at held cells: N training mean, H log1p RH98, HA adds log1p A, C adds six climate axes/cover/PAI, V adds separately archived lower-half scalar. S includes exact target-derived centroid and entropy, a privileged summary reconstruction, not independent prediction. Weighted additive quadratic ridge on square-root proportions, projected to nonnegative unit mass. Equal region/block/native-cell weights; no animal records, traits, q, inferred canopy porosity or use probabilities.

## Primary held squared Hellinger loss (ridge .1; smaller better)
| Design | N | H | HA | C | V | S |
|---|---:|---:|---:|---:|---:|---:|
| spatial40 | 0.014994 | 0.005845 | 0.005415 | 0.004357 | 0.004046 | 0.001363 |
| spatial80 | 0.013893 | 0.005398 | 0.004994 | 0.004127 | 0.003889 | 0.001405 |
| region40 | 0.015195 | 0.006094 | 0.005713 | 0.005281 | 0.005313 | 0.001721 |

H vs N reduces loss 61.02%, 61.15%, 59.90%; H beats N in every primary region and in all nine penalty/design combinations (see sensitivity receipt). V vs N reduces loss 73.02%, 72.01%, 65.03%. V vs HA gain 25.29%, 22.12%, 7.01%; adding lower-half scalar alone (V vs C) +7.14%, +5.77%, −0.60%. At primary V model, average total variation 5.14%, 4.97%, 5.95%, bin-midpoint transport distance .853, .837, .991m. These are errors for normalized *gridded mean profiles*, not probabilities or actual flight-height errors. S vs V improves Hellinger loss 66.31%, 63.87%, 67.61% using two summaries computed from the target distribution. Not an independently available model or a biological result.

Frozen broad V incremental gate FALSE: all V−HA aggregate gains are positive, but the .3 whole-region comparison is only +0.247%, three of six regions positive, leave-one-region minimum −.00022525, violating the fixed all-sensitivity omission condition. At primary .1, V−HA positive 4/6 held regions, all primary omissions positive. No rescue by choosing penalties or alternative S. Conventional summaries contain substantial physical profile information, especially height, but incremental transfer is not robust. Preserve FD41's unresolved relative-height direction; these lower reconstruction losses do not identify unobserved fine configuration or repair earlier ecological calibration failures.

## Exact vertical coarsening information

Within each original region, generalized Jensen–Shannon dispersion across profiles using equal-block/equal-cell weights. Chain rule: full dispersion = coarse-bin dispersion + conditional within-bin dispersion. Report equal-region mean of retention ratios; not percentage of individual plants or animal information preserved.

| Spatial weighting blocks | Absolute height bin | Mean retained | Region range |
|---|---:|---:|---:|
| 480 km | 10 m | 88.91% | 87.66–89.34% |
| 480 km | 20 m | 65.59% | 62.42–68.42% |
| 960 km | 10 m | 89.05% | 88.23–89.65% |
| 960 km | 20 m | 65.27% | 60.75–68.64% |

10m aggregation loses about 11% and 20m about 34–35% of the measured between-cell profile information (relative to original 5m resolution, not a continuous reference). Exact observed coarse mass supplied to reconstruction is a privileged input. At 480km held blocks, conditional C split of known 10m masses gives TV 2.22% vs uniform 8.77%, known 20m TV 3.76% vs uniform 13.80%. Region transfer 2.48% and 4.21%; residual fine-height detail remains. These are not predictions of unknown coarse mass or independent validation. Coarsening loss and reconstruction error answer different questions.

## Outputs and decision

Artifact includes full result.json with fold and per-band data, score/contrast/region-band CSVs, exact compression and coarse-reconstruction CSVs, compact 167361-cell spatial40 held profiles, and two 16-band EPSG:6933 GeoTIFFs (V predicted PAVD at known A; V minus observed PAVD). All outside-atlas cells nodata. No actual flight-access or species distributions. Logged result excerpt in GitHub omits large per-band/fold metadata; full receipt remains in the artifact. The next useful ecological step is to avoid fitting additional conditional trait models until absolute-band physical contrasts can be linked to independent height-resolved animal observations, or to explicitly propagate profile errors as uncertainty of an environmental layer without claiming animal calibration. No new species-level ecological gate passed.
