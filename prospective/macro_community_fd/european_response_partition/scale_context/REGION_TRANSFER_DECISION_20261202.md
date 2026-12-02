# Spatial scale and out-of-region transport — consolidated decision (2026-12-02)

## Main distinction

**Within the GVSM original latitude domain:** Complete-native-raster 1/2/5/10/25/50 km contextual R50 comparisons on fixed original 14-species European observed-label pairs showed prediction improvements at 1 and 2 km and weak-to-negative gains at >=5 km. An additional ten-species-matched southern analysis retained strong 1km-over-5/10km gains. This is observed-label sorting on fixed pair arrays and supports a **data-conditional local-structure information effect**, not an actual bat habitat-selection/flight-height length scale.

**Across the training-latitude boundary:** Previously source/block-disjoint northern ten-species data failed to consistently reproduce the local 1km advantage on 1/2/5/10km common support. The cross-region criterion was pre-specified but tested after viewing original southern and initial northern outcomes. **Do not claim globally transferable scale, causal scale mechanism, or northern biological absence.** Original GVSM 1km raster values replay exactly in both regions, but replay verifies computational reproducibility, NOT GVSM accuracy outside its trained region.

## Fixed numerical evidence (nats per same-pair held-out log-score)

| Data and spatial support | Context 1km - common baseline | 2km - baseline | 5km - baseline | 10km - baseline | 1km - 5km | 1km - 10km |
|---|---:|---:|---:|---:|---:|---:|
| South 14sp; all-six-grain intersection 6,970 pairs/39 blocks | +0.003421 | +0.004093 | +0.000129 | −0.001665 | +0.003292 | +0.005087 |
| South **10sp** 1–10km intersection 23,075 pairs/38 blocks | +0.009207 | +0.012609 | +0.001302 | +0.002139 | **+0.007905** | **+0.007068** |
| North **10sp** 1–10km intersection 29,250 pairs/27 blocks | −0.001461 | −0.002399 | −0.001876 | +0.000683 | **+0.000415** | **−0.002144** |
| North 10sp **secondary 1–25km** intersection 16,731 pairs/25 blocks | +0.001638 | −0.004522 | −0.001487 | −0.002581 | +0.003125 | +0.004219 |

The last row is a different geography and baseline; its strong R1-R25 gain (+0.009133, 9,999 block resample interval positive) is **not** an alternative successful replication of the matched 1–10km test. The original 14sp sample and ten-species samples are nested and not independent replicates. Resampled comparisons within the same source/year/block are composite likelihood contributions; the true independent spatial units are far fewer than pair counts. Conditional block intervals are descriptive only.

The matched southern ten-species 1km-vs-5/10km gains passed 5/5 folds and conditional block resample intervals excluding 0. Northern matched ten-species gains failed the same criteria. The geographic cross-region replication gate is **failed**, independent of what is chosen as the manuscript title.

## Document custody
- South original six scales: [primary result](PRIMARY_RESULTS.md), [post-hoc support diagnostics](POSTHOC_RESULTS.md), [frozen design](DESIGN.md), [Actions success](https://github.com/zuizui0223/batter/actions/runs/46821074090).
- North secondary (geographically and provider-disjoint): [result](../north_scale/RESULTS.md), [design](../north_scale/DESIGN.md), [run](../north_scale/run.py), [Actions success](https://github.com/zuizui0223/batter/actions/runs/46823354926).
- Matched ten species south/north: [result](../matched10_scale/RESULTS.md), [design](../matched10_scale/DESIGN.md), [run](../matched10_scale/run.py), [Actions success](https://github.com/zuizui0223/batter/actions/runs/46823692667).

No downstream SDM release, main merge, fixed manuscript changes or scientific claim promotion. Next publishability gate requires a genuinely distinct in-training-latitude bat observation system combined with trustworthy independent 1km forest profiles and source/geographical holdouts. The northern extrapolated result cannot satisfy that gate even with a positive score.
