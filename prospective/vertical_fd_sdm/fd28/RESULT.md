# FD28 — constrained community composition and profile assignment nulls

Frozen protocol cca3d2dada52b87a81e0b86408528bea9d812d80; [run 47308925970](https://github.com/zuizui0223/batter/actions/runs/47308925970). Both panels completed. Original FD27 common geometry 25 ->18.75m, no new fit. Each panel replays all 1925 cells, 1,232,000 metric entries with maximum error 2.22e-15; active 145 of 146 common taxa. 42,336 evaluations per panel (84,672 total), six nulls x49 draws x144 cells. Panel1 job 144958965891, artifact [15827387558](https://github.com/zuizui0223/batter/actions/runs/47308925970/artifacts/15827387558), ZIP sha256:c640ccb4afb0caf349280219fb9784d8b135db6af117002dc9b1f8068a45211d; panel2 job 144958965581, artifact [15828500479](https://github.com/zuizui0223/batter/actions/runs/47308925970/artifacts/15828500479), ZIP sha256:ed9e41b1daefe05e0832e9df89dea040f2f4f8577c9fa235d534baf3e8b17e60. Artifact digests checked against Actions API, not locally rehashed. Full draws, cluster assignments, pattern metrics and sensitivity results in artifacts. Compact log-derived receipts archived here.

## Primary result: integrated FD B22, absolute change in beta/gamma (percentage points)

Pattern retention = 1 - squared error of centered expected null regional vector relative to centered original regional vector / original centered SS. Not an R2 from regression or a causal percentage. Negative is possible. Amplitude retention separately = variance of expected null centered vector / original variance.

| Null | Pattern retention P3 reference panel 1 / 2 | Pattern retention across 12 panel/profile conditions | Improvements over R |
|---|---:|---:|---:|
| R global richness only | .210 / .228 | .152–.245 | — |
| RP regional pool | .654 / .664 | .417–.686 | 12/12 |
| P phylo cluster counts | .520 / .614 | .109–.680 | 11/12 |
| T integrated trait cluster counts | .451 / .442 | .259–.567 | 12/12 |
| PT joint cluster counts | .773 / .763 | .649–.782 | 12/12 |
| Q original roster, shuffled profile assignment | .578 / .560 | .535–.633 | 12/12 |

PT exceeds RP in 12/12 for I3 and flight, 11/12 for acoustic; I3 B_eq22 PT exceeds RP and R in 12/12 (.622–.783). However relative-percent I3 B22 PT exceeds RP only 1/12; do not generalize the absolute-change result. Joint constraints overlap and differ in replacement freedom; not additive or independent phylogenetic/trait contributions. Global richness replacement averages 90.9/90.6%, regional pool 56.9/55.4%, P 74.6/74.1%, T 78.7/78.0%, PT 67.4/66.7%. Thus PT improvement over RP not solely due to lower replacement mobility, but no formal mobility-matched inference. Clusters are uneven: largest trait cluster 106/145, largest phylo 60/145, joint 27 occupied groups, 11 singleton groups. Trait null is coarse and not exact trait matching.

## Profile assignment and geographic contrast

Q holds the entire species roster and local multiset of q profiles fixed while permuting assignment to taxa (90.8/90.9% labels moved on average). I3 B22 P3 reference absolute-change amplitude retention .148/.139, centered-vector correlation .943/.938. Thus the geographic pattern direction is largely retained but between-region variance in the expected null is ~85–86% smaller. F amplitude retention .112/.096; A .510/.372. The absolute-change A-minus-F contrast pattern retention under Q is -.026 to .049 across 12 conditions; near zero despite same species roster. PT retains .345–.578. Profile-trait correspondence is important for modeled magnitude and cross-domain contrast. Not a measured mechanism; q is partially defined by wing traits, so some signal is built into model. Relative-percent I3 B22 Q pattern retention .873–.965 across 12, showing strong metric dependence. Regional direction alone does not establish assignment necessity.

The original roster baseline includes broad diet, but strict all-null/all-draw positive-gamma diet intersection retains only 4 / 2 cells (North America only), so no meaningful all-domain comparative analysis. I3 includes the coded diet distance even where T ratio undefined; no independent diet-specific claim. No real population or bat height response inferred. No independent empirical replication from two panels. FD25B/earlier calibration stops remain unchanged. Next distinct conditional test: mobility-matched finer balanced trait/phylogeny strata or profile shuffles within phylogenetic/trait strata, then independent height-use observations to validate the q-to-trait correspondence; do not keep changing nulls to obtain a significant result. Main unchanged.
