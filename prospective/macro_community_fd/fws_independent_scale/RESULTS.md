# FWS independent observation-system scale test: nonreplication
2026-12-02 JST. Frozen contract 6922e69ce38cac8fe4d4e09dd278c9225708a16d, executed code 70615ba62ac4284ec80b83df640691e7356ebad5, workflow 6d6ee5a71d8447e11acb59378f7199ea43e672cd. **The predeclared strong external replication gate FAILED.** Native in-training-latitude GVSM profiles at 1/2/5/10 km were tested against the same independent US FWS road-receiver acoustic label comparisons, not a new flight-height sample. Prior FWS 6-km absolute-score failure was known before the design; this is a different scale question, not a blind first test of FWS predictability.

## Support and numerical results
Public Access database SHA256 adc036ca0e0b8f822925db22151562b01321ab61fc7d9c611aca21257da9b490; source attrition reproduced 9,975 calls before grid support; fixed nine taxa 9,939 calls in 1,506 recorded-coordinate cells, 50 routes, 252 events. Original stable +2 native CSV vs database header discrepancy retained. Complete native GVSM 2020, CHELSA and LC100 2019 screening: 1,399 local forest cells, 1,366 with all four context scales. Constructed local pair sample 53,800; retained **52,695**, 1,359 actual endpoints, 48 routes, 24 geographic blocks and 9 taxa. All five held-out spatial folds and all common pairs scored with entire test routes excluded from training. Equal geographic block / group / pair weights. Local reference B includes climate, 1km landcover and RH98 at each of the four scales. The outcome is conditional allocation of two observed acoustic species labels, not absence, species occupancy, or animal position. All fits used fixed ridge .1.

| Context | Absolute log score | Increment vs B (nats/pair) | Positive folds | Conditional block resample 95% interval for increment |
|---|---:|---:|---:|---|
| Neutral | -0.693147 | — | — | — |
| B | -0.720819 | — | — | — |
| R1 | -0.721776 | -0.000957 | 2/5 | [-0.002679,+0.000321] |
| R2 | -0.720181 | +0.000638 | 4/5 | [-0.000322,+0.001956] |
| R5 | -0.718995 | +0.001824 | 4/5 | [-0.000260,+0.005528] |
| R10 | -0.721404 | -0.000585 | 3/5 | [-0.001932,+0.000323] |

R1−R2 = -0.001595 (0/5 positive folds, interval [-0.002945,-0.000545]); R1−R5 = -0.002781 (0/5 positive folds, interval [-0.006537,-0.000179]); R1−R10 = -0.000372 (1/5 positive folds, interval [-0.002595,+0.001887]). Both R1−R2 and R1−R5 remain negative under every single-block deletion. These intervals are conditional descriptive resamples of fixed held-out block scores, not independent-pair confidence intervals or corrected multiple tests. A 5-km model does not establish usable prediction: all absolute scores are worse than neutral, and R5-B interval includes zero.

GPS-time <=1s sensitivity retains 52,635 pairs on the same 1,359 cells, 24 blocks and 48 routes; only 60 primary pairs removed. R1-B = -0.000990, R2-B = +0.000665, R5-B = +0.001822, R10-B = -0.000592. The stronger time-match filter is almost redundant; it does not establish metre-scale GPS accuracy or bat flight location. Same-coarse-cell proportions at 2/5/10km are 4.74%, 20.44%, 42.79%; zero contrast after coarsening is an ordinary feature of the comparison.

## Interpretation and decision
The southern European positive 1–2km result is not a universal transferable rule. The northern out-of-training-latitude result had a vegetation extrapolation confound, but FWS is inside GVSM latitude training support. FWS still has a different species pool, route-receiver observation geometry, unverified metre-level positioning, source-specific detection, and different adjustment model. Therefore map extrapolation alone cannot explain away all evidence against generalization, yet neither the sign difference nor the best numerical grain identifies a biological movement scale. Do not select 5km as a new positive headline. The specified FWS gate, including R1>neutral, failed in both primary and GPS sensitivity. No further outcome-driven tuning, no 20-taxon or actual 3D SDM admission.

## Verified custody
Action run [46826694306](https://github.com/zuizui0223/batter/actions/runs/46826694306), job 143273421302. Artifact 15579516174, exact downloaded ZIP independently SHA256 checked 691fb97f500aacebd1896e919cf91f3effa106dd1c499b334d82562cb95a36bb and member CRC checked, full internal result COMPLETE. Aggregate [RESULT_SUMMARY.json](RESULT_SUMMARY.json) from successful job log. Earlier outcome-blind [SUPPORT_RESULT.json](SUPPORT_RESULT.json) is before climate/LC100 forest selection and is a candidate upper-bound census, not fitted results. Main and frozen manuscript unchanged.
