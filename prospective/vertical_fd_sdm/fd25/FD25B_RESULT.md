# FD25B timing diagnostic — completed, timing gate failed

Frozen at c854f0f2327d960b712dea6bb34a564b32851e01; [run 47303409494](https://github.com/zuizui0223/batter/actions/runs/47303409494), job 144940312235, artifact 15825497879 (ZIP SHA256 3699d1435f4b578eaa4780164a35fcac45102b3c520e3199985ec71c44a03684; digest independently checked against Actions API, not locally rehashed here). Code compiled; synthetic selftest passed; all three input ZIP hashes, lattice values, primary eligibility, 247 archived original pair effects and region means replayed. All nine frozen region/threshold conditions retained in result JSON extracted from job log.

Primary threshold 2%, 2022-only sampled loss and valid annual support:

| Region | eligible 3 years | high | matched pairs / blocks | earlier difference m | later difference m | later minus earlier m | block bootstrap 95% |
|---|---:|---:|---:|---:|---:|---:|---|
| Africa | 1494 | 0 | 0 | NA | NA | NA | NA |
| South America | 3584 | 28 | 10 / 10 | -2.362 | +2.576 | +4.938 | +1.741, +8.184 |
| East Asia | 2119 | 4 | 2 / 2 | -0.155 | -3.680 | -3.524 | NA (2 blocks) |

The primary direction and strong timing gates both fail. South America has the opposite timing direction; East Asia is too sparse; Africa has no treated support. At 1% Africa has 3 pairs, South America 17 (16 blocks; timing +2.412), East Asia 17 (16 blocks; -2.140); both latter timing intervals include zero. At 5%, only South America has matches (5, opposite timing). The main sample reduction is a support issue, not evidence of no height change. Do not pool threshold cases, select a favorable threshold or treat these as independent replications.

FD25A pooled 2021–22 association remains weak; timing diagnostic does not validate annual-height responses to disturbance. Unknown acquisition dates, differing annual GEDI footprints, sparse lattice, nonrandom loss, residual imbalance and regression to mean remain. No observed bat FD effect. The original FD25A protocol called the future coarse overlay FD25B; this commit uses FD25B for timing only; use FD25C for separately frozen exact FD24 overlap/support audit, not as rescue of timing gate. Prior FD24 scenarios are retained as conditional projections. Main unchanged.
