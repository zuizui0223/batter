# FD43 — empirical calibrated absolute-band profile intervals: completed, utility gate false

Frozen protocol da8e2dc6ff4b36a96c1b87ffe50259b69121b0db. [Run 47493367126](https://github.com/zuizui0223/batter/actions/runs/47493367126), job 145590884627, successful. Artifact 15921137814, Actions registry digest sha256:881ee25cd16e42abfcd261abf3dcd69ff34b96754a03aca3c23a8a30cf8715b1. Exact original V95B/V83 and FD42 artifact ZIP/member checks, full 167361 cells/six regions, and all nine original H/HA/V primary design scores reproduced with zero discrepancy (four loss metrics each). 6666 recorded numerical/assertion checks, 1152 independent scalar LP endpoint checks, maximum numeric discrepancy 3.552713678800501e-15. All 16 three-way partitions supported. No animal data/fit. Main unchanged.

## Design and interpretation

Same absolute 5m PAVD masses and exact total A (0–80m). H, HA, V are FD42 summaries-only models at fixed ridge .1. New independent fit/calibration/test partitions on exact outer FD42 folds: next outer fold calibration for spatial, next alphabetical region calibration for regional; separate block membership and one native-cell buffers. Regional calibration holds one different region, not arbitrary-region robustness. Weighted empirical error quantiles .90 and .95, simultaneous maximum scaled absolute residual, scale from FIT weighted band SD floored .005. Clip to [0,1] and exact unit-simplex intersection. Marginal intervals separate. Empirical holdout coverage is not a guaranteed conformal level or formal confidence interval, because sampling/regions differ and spatial dependence remains. Conditional reconstruction error at known A and summaries, not instrument error, actual foliage geometry, obstacle volume, species use or biological uncertainty.

## Coverage and width

| Design | Model | Nominal | Joint 16-bin coverage | Mean joint band width (fraction of full mass) | Point TV |
|---|---|---:|---:|---:|---:|
| spatial40 | H | 0.9 | 89.342% | 5.691% | 0.062773 |
| spatial40 | H | 0.95 | 94.477% | 7.314% | 0.062773 |
| spatial40 | HA | 0.9 | 89.554% | 5.487% | 0.059083 |
| spatial40 | HA | 0.95 | 94.709% | 7.094% | 0.059083 |
| spatial40 | V | 0.9 | 89.788% | 4.884% | 0.051570 |
| spatial40 | V | 0.95 | 94.561% | 6.244% | 0.051570 |
| spatial80 | H | 0.9 | 89.966% | 5.593% | 0.060434 |
| spatial80 | H | 0.95 | 95.811% | 7.363% | 0.060434 |
| spatial80 | HA | 0.9 | 90.020% | 5.236% | 0.056504 |
| spatial80 | HA | 0.95 | 95.527% | 6.879% | 0.056504 |
| spatial80 | V | 0.9 | 89.792% | 4.614% | 0.050042 |
| spatial80 | V | 0.95 | 95.229% | 6.232% | 0.050042 |
| region40 | H | 0.9 | 88.632% | 5.833% | 0.064954 |
| region40 | H | 0.95 | 93.832% | 7.435% | 0.064954 |
| region40 | HA | 0.9 | 87.886% | 5.574% | 0.061694 |
| region40 | HA | 0.95 | 93.473% | 7.070% | 0.061694 |
| region40 | V | 0.9 | 87.636% | 5.323% | 0.061336 |
| region40 | V | 0.95 | 93.212% | 6.872% | 0.061336 |

Primary V .90 joint coverage 89.788% / 89.792% / 87.636% (480km/960km/region transfer). At .95 94.561% / 95.229% / 93.212%; do not promote a more favorable level. At primary V .90 joint coverage by region:
| Region | 480km | 960km | Held region |
|---|---:|---:|---:|
| Africa | 82.447% | 83.174% | 71.923% |
| Australasia | 92.524% | 92.026% | 84.910% |
| East_Asia | 96.305% | 95.602% | 97.669% |
| Europe | 85.052% | 88.713% | 81.327% |
| North_America | 92.673% | 91.792% | 93.718% |
| South_America | 89.726% | 87.442% | 96.268% |

Frozen global joint gate FALSE: all three aggregate .90 V coverages fall below .90, and individual region coverages below .85. Africa held-region coverage 71.92%; spatial40/80 Africa 82.45/83.17%. More detailed V summaries narrow mean simultaneous band interval relative to H in all three designs, but H and HA are not universally calibrated either. At spatial40, V mean joint width 4.88 percentage points; lower height bands much wider. Equal-region/block weights, not simple cell fractions.

| 5m band (m), spatial40 V .90 | Mean observed mass | Mean joint width | Separate marginal coverage | Simultaneous-band coverage |
|---|---:|---:|---:|---:|
| 0–5 | 23.781% | 16.903% | 90.335% | 99.268% |
| 5–10 | 26.447% | 14.111% | 89.718% | 99.178% |
| 10–15 | 23.308% | 7.943% | 90.133% | 94.871% |
| 15–20 | 13.488% | 10.600% | 90.551% | 97.793% |
| 20–25 | 7.073% | 10.378% | 90.018% | 97.780% |
| 25–30 | 3.376% | 6.637% | 89.744% | 97.435% |
| 30–35 | 1.471% | 3.506% | 89.930% | 97.352% |
| 35–40 | 0.605% | 1.737% | 90.045% | 97.298% |
| 40–45 | 0.245% | 0.930% | 90.068% | 97.639% |
| 45–50 | 0.102% | 0.826% | 89.891% | 99.259% |
| 50–55 | 0.047% | 0.782% | 89.878% | 99.790% |
| 55–60 | 0.024% | 0.765% | 89.847% | 99.913% |
| 60–65 | 0.014% | 0.758% | 90.008% | 99.963% |
| 65–70 | 0.009% | 0.755% | 89.790% | 99.985% |
| 70–75 | 0.006% | 0.753% | 90.129% | 99.994% |
| 75–80 | 0.005% | 0.752% | 90.031% | 99.995% |

High bands have small absolute width partly because they contain very little mass; a small width is not evidence of well-resolved flying space. Frozen usable-band screen (coverage >=.90 both marginal definitions, joint mean width <=.05, mean observed mass >=.01, all three designs): 0/16. All nine fixed mass/width threshold combinations also zero. Heuristic thresholds, not universal biological limits. Do not reinterpret this as no reliable direct measurement or all profiles wrong.

## Adjacent height ordering

Sharp extrema for differences within simultaneous box plus simplex checked with independent LP. For all adjacent 5m comparisons combined, equally weighted across bands and original spatial weights, primary V .90:
| Design | Actual measured difference >2pp | Direction called >2pp | Correct beyond 2pp among calls | Any nonzero direction called |
|---|---:|---:|---:|---:|
| spatial40 | 31.173% | 2.446% | 99.963% | 4.105% |
| spatial80 | 31.524% | 2.668% | 99.872% | 4.505% |
| region40 | 31.173% | 2.074% | 99.769% | 3.630% |

A direction call is made only if the entire feasible interval exceeds the threshold, not simply if point estimate differs. Most comparisons abstain even though >31% of measured contrasts exceed 2pp. Selective correctness is conditional on called comparisons; does not imply all adjacent heights are predictable or guaranteed coverage. At .95, call rates shrink further. Coarse 10m/20m bounds use exact group sums and unit mass constraint; no interpolation, wider absolute group-mass intervals are not directly comparable to per-5m width without accounting for group mass and number of bins.

## Decision and outputs
The point reconstruction can be useful as an environmental description, but a universal calibrated absolute-band operational claim fails. Preserve all earlier FD gates; no new ecological positive. Retain measured 5m PAVD where supported, label predicted replacements as conditional reconstructed profiles, retain interval/abstention metadata. Do not replace measured geometry by fitted profiles for an animal model while assuming known relative layer preference. Next distinct biological stage requires independent height-resolved animal observations or an explicitly assumption-conditional sensitivity analysis, rather than continuing to tune the same vegetation response. Artifact contains result.json, split/calibration/band/region/block/group/direction tables, spatial40 V .90 observed/predicted/lower/upper NPZ and two 16-band PAVD interval GeoTIFFs at known A. Exact raster readback, no inference outside atlas. Logged GitHub JSON excerpt omits detailed band/regional/calibration/direction/group arrays; full receipt and CSVs retained in artifact.
