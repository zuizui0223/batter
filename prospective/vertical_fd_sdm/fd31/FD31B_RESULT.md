# FD31B — empirical recorded-layer trait assignment against an exact conditional null

Frozen at ad428557bc4f6b47f0283990c18a5962a3e3bbb8. [Successful run 47332103917](https://github.com/zuizui0223/batter/actions/runs/47332103917), job 145038074026; [artifact 15838994500](https://github.com/zuizui0223/batter/actions/runs/47332103917/artifacts/15838994500), ZIP sha256:e9669f2e6ba3d2297d411a9f6f55c650788350eeb584b14bf0364c5e3c8be8bd (Actions API digest). 4,524 checks, maximum numerical discrepancy 4.163336342344337e-16; 630 panel-domain rows, 180 paired-domain rows and 156 aggregate rows. Exact source and trait archive hashes checked. No new fit or q estimation. All data derive from previously used surveys (FD4/FD21); distinct retrospective diagnostic, not a newly independent replication. 42 overlapping capture rows are not pooled. Development forests BDFFP/Makiling/Mocoa excluded. See FD31A intake failure.

## Analytical result

For equal species weights, symmetric zero-diagonal negative-type dissimilarity D and observed upper proportions q, let n be roster size, w=mean(q), v=mean((q-w)^2) and gamma=mean(D)>0. With centered x=q-w, beta/gamma = -x'Dx/(n^2*w*(1-w)*gamma). A uniform permutation of q gives E[x_i*x_j]=-v/(n-1) for i != j; hence E[beta/gamma]=v/((n-1)*w*(1-w)). This expectation does not depend on trait domain on an identical roster. Exact permutation enumeration (n<=7) or 4999 random permutations checked the expectation. Zero trophic gamma yields undefined fraction, not zero. Conditional permutation quantiles/tails are not sampling confidence intervals or independent forest-level hypothesis tests.

## Primary results (raw proportions, >=5 events/taxon, >=3 matched taxa/panel)

Equal panels within forest then equal forests. Response is observed beta/gamma minus exact conditional null in percentage points. FA164 primary reproduces FD21 support (B4: 49 taxon-panel rows, 8 forests/9 panels; M1 acoustic: 33 rows, 5 forests/5 panels).

| Roster | Source | Flight | Acoustic | Integrated | Acoustic minus flight |
|---|---|---:|---:|---:|---:|
| FA164 | Capture | -0.428 | +0.274 | +0.025 (I2) | +0.702 |
| FA164 | Acoustic | -0.425 | +2.820 | +1.350 (I2) | +3.244 |
| FAT146 | Capture | -0.431 | +0.186 | -0.684 (I3) | +0.617 |
| FAT146 | Acoustic | -0.464 | +2.923 | +1.383 (I3) | +3.387 |

For FAT146, capture diet fraction excess -0.870 pp (8 forests); acoustic diet fraction undefined, not a zero effect. Capture I3 leave-one-forest-out mean -1.500 to +0.404 pp, acoustic I3 -0.367 to +1.944 pp. Acoustic A mean positive but only 2/5 forests positive, LOO range -0.601 to +4.242 pp. A-F contrast LOO crosses zero in both sources. Wing direction is negative in both FA164 sources across raw cutoff/min-species sensitivities and all raw primary LOO means, but capture smoothing LOO includes zero. Capture A changes sign with Jeffreys smoothing (+0.274 to -0.131 pp on FA164); stricter thresholds yield positive A but fewer forests. Integrated effect not robust: FA164 capture at cutoff10 -0.064 pp, acoustic +0.080 pp. No positive domain passes the frozen broad robustness criterion on both sources. Do not promote a threshold-selected result.

## Interpretation / decision

FD27–29 concern modeled susceptibility to hypothetical canopy change, whereas FD31B is cross-sectional recorded-layer assignment, not a disturbance experiment. This diagnostic does not refute the simulated mathematical sensitivity; it provides no robust empirical evidence that observed trait–layer assignment generally elevates vertical FD over random assignment. Positive acoustic-domain average is sample/site-sensitive, cannot be interpreted as a causal sonar effect (species-specific acoustic detection and method/geography/species confounding). No new field survey; earlier calibration stops remain. FD31A Japanese and Italian candidate data not admitted. Next empirical priority: a genuinely distinct accessible species × height × site record source or author-supplied data, and explicit detection/effort observation model. Retain all nulls; do not fit a replacement q on these same forests and call it independent validation. Main unchanged.
