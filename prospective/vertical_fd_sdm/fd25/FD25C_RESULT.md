# FD25C1 — exact geometry and coverage audit complete; biological FD join blocked

Frozen at 204732053873aad87fc5aba4b5484ed30c86701f. [Run 47305272349](https://github.com/zuizui0223/batter/actions/runs/47305272349), job 144946564257, artifact 15826725528 (ZIP SHA256 e18a8a5de4f1efe09735adc538e91d5d97c95c5f299f0099fa0328ce459fd5a9, checked against Actions API; not locally rehashed). Compilation, synthetic geometry selftest, all five input archive hash checks, annual native geometry hash, FD25A lattice/exposure replay and exact native-key height/count/SE joins completed. 167361 native cells map to 5469 coarse cells, 90570 annual-eligible native cells, 2578 geometry candidates containing 69616 annual-eligible native cells. Geometry is only a necessary condition for FD24 admission; do not equate these 2578 with the actual 1925 FD24 cells.

| Region | Valid FD25A native cells | Geometry candidates | >=80% coverage candidates | High >=2% | Sampled zero | Intermediate | Within-coarse original pairs / all pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| Africa | 2050 | 21 | 20 | 5 | 0 | 15 | 41/64 |
| South America | 4339 | 106 | 90 | 29 | 1 | 60 | 51/98 |
| East Asia | 2562 | 57 | 34 | 10 | 1 | 23 | 58/85 |
| Total | 8951 | 184 | 144 | 44 | 2 | 98 | 150/247 |

At exact 100% coverage: 102 candidates, 33 high and 2 sampled zero. At >=50%: 165 candidates, 46 high and 6 sampled zero. Coverage refers to annual-eligible native support, not physical area or observed loss area. The 144 candidates at >=80% are an upper bound for actual overlapping FD24-admitted cells. The zero group of 2 is also an upper bound, so the frozen high/zero comparison cannot yield meaningful regional inference even if all exact FD24 inputs are recovered. 60.7% of native matched pairs collapse to the same coarse cell; the remaining 97 pairs need not be independent and cannot be assumed to represent distinct coarse FD contrasts. Do not relax thresholds after seeing these results to rescue the contrast. Continuous loss gradient, more independent tiles or a new explicit resolution-specific estimand would require a separate prospective protocol; no causal biological claim.

FD25C2 exact join was implemented but not run. The original bat_vertical_fd_FD24.zip is absent from the current runtime, compact GitHub tree and attempted connected file searches. The two necessary members and exact hashes are pinned in run_fd25c.py. Supply original archive to verify 1925 admitted cell IDs and all reference trait-domain FD fields; until then no actual overlap or shape-specific FD estimate. Even with archive, high/zero comparison is a support diagnostic, not a viable regional hypothesis test. FD25B timing gate remains failed. Main unchanged.
