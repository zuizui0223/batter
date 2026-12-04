# FD25A — Independent Landsat tree-cover loss / GEDI annual-height pilot

Status: 3 region pilots completed; conditional association only. Source: Hansen/UMD/Google/USGS/NASA, GFC-2022-v1.10, CC BY 4.0; GEDI annual native artifact 15816194824 from FD24. Protocol frozen before outcomes at 5a53ab3629dfc3555fe49d397c9d89b80ff9487a; source-schema correction 9929e29b19d4137cdebfef2143424ab49dd30686; East Asia size-cap retry e0ebbe43aee148faead1c5f1b5423a21d4721077.

## Primary results (loss fraction >= 2%)

| Region | Tile | Eligible native cells | Matched pairs | Pair mean difference (m) | Equal-block difference (m) | Block bootstrap interval (m) |
|---|---|---:|---:|---:|---:|---|
| Africa | 10N_020E | 2050 | 64 | -0.853 | -0.756 | -1.662, 0.201 |
| South_America | 00N_060W | 4339 | 98 | -0.990 | -0.770 | -1.595, 0.021 |
| East_Asia | 30N_100E | 2562 | 85 | -0.421 | -0.244 | -1.374, 0.931 |

All three primary pair and equal-block differences are negative; all three primary block bootstrap intervals include zero. At >=5% sampled loss, the East Asia difference reverses (+1.257 m pair mean; +1.646 m equal-block mean; 20 blocks), so no robust common monotone response is established. 26/27 sensitivity summaries are negative by pair means and 23/27 by equal-block means. These overlapping sensitivity conditions are not independent tests. Eligible 8951 native cells; 247 disjoint primary matches. Each region contributes one tile selected using eligible annual GEDI support, not a representative continental sample. Residual imbalance, sparse lattice loss measurement, uncertain annual GEDI observation footprints, and non-random loss remain. Zero sampled loss is not proof of unchanged forest; cover2000 >=30% with no earlier recorded loss is a proxy for baseline forest. No permanent-deforestation or causal interpretation.

## Artifacts and scope

- Africa: run 47301776061, job 144934820333, artifact 15825590059, SHA256 40850c8df241a0c25325089dc8048fab7acdfd2756f6fca2edb6cebd761445ba. [Artifact](https://github.com/zuizui0223/batter/actions/runs/47301776061/artifacts/15825590059).
- South_America: run 47301776061, job 144934820768, artifact 15823912844, SHA256 aeb7b696f80c528f547c3c2275d02b8696458192f9e1ce813731ef7fdb464602. [Artifact](https://github.com/zuizui0223/batter/actions/runs/47301776061/artifacts/15823912844).
- East_Asia: run 47302011627, job 144935617432, artifact 15824447525, SHA256 8a785014290c7e1b233e956057d716ec425ef29bca43bb75613f65bafbfc7fa3. [Artifact](https://github.com/zuizui0223/batter/actions/runs/47302011627/artifacts/15824447525).

The archived result JSON is extracted from completed job logs; listed artifact digests were checked against the Actions API (not a fresh local rehash). Initial resolution assertion failed before sampling; corrected to native 0.00025 degrees. East Asia initial 750 MiB cap failed; reran unchanged sampling/analysis with 2 GiB cap. The temporal diagnostic described in the protocol has not yet been executed, and exact FD24 coarse-cell overlap and FD response have not yet been calculated. Do not interpret the native-height pilot as validating observed bat FD. Next: temporal placebo and matched FD24 overlap, retaining the East Asia reversal and failure records. Main branch unchanged.
