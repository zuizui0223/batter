# FD29 — mobility-matched within-stratum profile swaps

Frozen protocol 855c243554a9b6895274e2faf613b8b18edd1bdf. Both panels completed 56,448 profile-swap evaluations (112,896 total); same 144 rosters per panel and 49 draws per arm, eight arms. All 1,925 cells replayed per panel (1,232,000 entries, max error 2.22e-15). The two complete swap checkpoints were saved by run [47319515446](https://github.com/zuizui0223/batter/actions/runs/47319515446), artifacts 15832139517 and 15831549847. The jobs failed only after the swap calculations and fidelity tables had been written because pandas DataFrame.T is transpose, not column access. Earlier attempts failed at archive loading before generating any swaps; summary-kernel path also corrected. No new draws or altered estimands. See IMPLEMENTATION_NOTE.md. Both report recovery jobs succeeded in run [47319961641](https://github.com/zuizui0223/batter/actions/runs/47319961641), rechecking exact array axes, capacities, fixed doses, no-change rows, P0 and regenerating original fidelity tables. Recovered full reports: [panel 1](https://github.com/zuizui0223/batter/actions/runs/47319961641/artifacts/15833560211), [panel 2](https://github.com/zuizui0223/batter/actions/runs/47319961641/artifacts/15831719029). Recovered ZIP digests verified against Actions API; exact input hashes checked by code. Compact receipts extracted from successful logs.

## Common-dose primary results

Fixed species identities, richness, distances and profile multiset; hypothetical common canopy geometry 25 ->18.75 m. Joint cluster capacity defines a common number of disjoint transpositions per cell. Average moved share 68.95/69.52% in panels 1/2, exact matched within panel and cell. Active joint-capacity cells 142/144 and 141/144. All six regions retained; 65 diet-defined cells per panel, with insufficient diet support in several regions. No claim on dietary FD for all regions. Integrated I3 includes coded diet distance.

| Arm | I3 B22 reference amplitude retention, panels 1 / 2 | centered pattern retention, panels 1 / 2 | pattern wins vs U, 12 panel-profile combinations |
|---|---:|---:|---:|
| U unrestricted | .275 / .257 | .734 / .719 | — |
| P phylogenetic | .498 / .570 | .708 / .793 | 6/12 |
| T trait | .387 / .377 | .800 / .816 | 12/12 |
| PT joint | .549 / .612 | .709 / .790 | 7/12 |

B22 I3 absolute-change pattern gains T-U .0319–.1286 (12/12; active-only 12/12); P-U -.0617–.0734; PT-U -.0933–.1023. All three constraints preserve more centered regional variance than U in all 12 conditions (T 1.29–1.60x; P 1.72–2.29x; PT 1.78–2.53x). Amplitude preservation is not equivalent to correct regional ranking/pattern. Mean q total variation across all taxa (reference, panel1/2): U .1613/.1648, P .1382/.1403, T .1328/.1343, PT .1258/.1281. Thus equal label-movement dose does not imply equal perturbation of q. Stronger constraints preserve more of q by construction. Uneven, coarse trait clusters and partially wing-trained q retained.

The I3 fidelity advantage of T is conditional: B_eq22 absolute-change T > U only 2/12, P 2/12, PT 0/12. Relative percent B22 T > U 8/12, P 8/12, PT 0/12. Do not claim universal superiority or independent phylogeny/trait effects. For B22 A-minus-F contrast, all three constrained common-dose arms have lower pattern fidelity than U in all 12 combinations, despite larger amplitude. Contrast depends on more than coarse cluster identities; no simple taxonomic hierarchy of protection. Q_full from FD28 is contextual only, not dose-matched.

## Interpretation

FD27–29 support a *conditional* distinction between regional trait composition, the magnitude of FD change and species-specific trait–profile correspondence. FD29 does not validate real ecological q, establish which phylogenetic level causally drives response, or show that acoustic or flight traits have a universal biological effect. Neither random panels nor alternative fixed q settings are independent empirical replicates. Previous ecological/timing gates remain failed. The next distinct priority is an outcome-independent validation of height use or trait–height correspondence on independent observations, not more permutations of the same wing-trained q. If only occurrence data are available, separate claims about structural distribution from observed vertical use. Main unchanged.
