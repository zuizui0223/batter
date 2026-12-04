# FD33 — matched-roster foliage-context alignment diagnostic: confirmation gate fails

Frozen protocol 64950d3acfb9bf89e26359484704bf15fca2a28b after FD32B. Initial run 47420340971 completed computations but failed JSON serialization of NumPy int64; correction at 595aa6570a17e5b800fdefc39907a84fd332b3fc affects reporting only. Successful run [47420540415](https://github.com/zuizui0223/batter/actions/runs/47420540415), job 145347579609, [artifact 15888080657](https://github.com/zuizui0223/batter/actions/runs/47420540415/artifacts/15888080657), digest sha256:7c36d8e518fbeaf43739c7adfabe891db9234e6193faabe610afc49189850e8a (Actions API metadata). Replayed 560 FD31B panel metrics; 19155 checks, max discrepancy 1.2434497875801753e-14. 180 condition-pair rows, 540 graph summary rows. Original source hashes and fixed FD32B forest context verified. No new field survey or model fitting. Main unchanged.

## Fixed-roster primary diagnostic

Seven original South American B4 capture forests. Same two-grain intersection. 27 candidate condition pairs, 20 admitted, 16 unordered forest edges, 3–8 shared species per comparison; 42 maximum disjoint matchings of three edges, not 16 independent forests. Each edge compares identical taxa (the common set can differ between edges); average condition pairs within edge. Positive gamma F/A and both recorded strata. No outcome-driven subset. Primary FAT146, count >=5, shared >=3; FA164 same graph. At >=4 species only 5 forests, 6 edges, maximum 2 disjoint edges; at count >=10 only 4 forests, 3 edges, maximum 1. Both stricter support gates fail.

Let E be the exact random-allocation expectation from FD31B and L_D=B_D/E. For E>0, normalized assignment contrast is L_A−L_F, not FD percentage. Relative foliage center predictor is a satellite archive ratio. Slope of difference in L_A−L_F against difference in relative foliage center, through origin, equal forest-edge weight:

| Recorded share transformation | Coarse slope | Coarse concordance | Native slope | Native concordance |
|---|---:|---:|---:|---:|
| Raw | -2.655 | 3/16 | +3.631 | 7/16 |
| Jeffreys smoothing | -3.069 | 3/16 | +3.587 | 7/16 |
| Centered log odds | -4.722 | 4/16 | +3.737 | 8/16 |

Raw coarse leave-one-forest-out slope range -5.244 to -1.084; native -1.069 to +6.285. All maximum matching raw slopes range -17.870 to +9.276 coarse and -5.927 to +10.358 native. Frozen gate false. Log-odds alignment is invariant to an additive common effort log offset, not a Rao FD fraction or correction for species-specific detection. Equal q gives undefined normalized alignment, not zero. No causal scale attribution.

## Exact decomposition of the domain contrast

For C=100*(B_A-B_F) pp, delta C=100*(mean(E)*delta Ldiff + mean(Ldiff)*delta E), computed on same finite edges. This splits assignment orientation and overall layer-share dispersion/marginal component, not causal contributions. Raw slopes per 0.1 unit of the relative foliage center predictor:

| Component | Coarse | Native |
|---|---:|---:|
| Whole C difference (pp) | -0.0254 | +4.0354 |
| Assignment orientation term | -2.9445 | +0.9574 |
| Dispersion/marginal term | +2.9191 | +3.0780 |

At native grain, about 76.3% of the positive arithmetic slope is the spread/marginal component; coarse terms nearly cancel. The spread term is not variation alone (E contains both variance and the mean-share denominator); not an explanation of true ecological effect. Native raw whole-contrast LOO slopes positive, but disjoint matching range includes negative. Both components are unstable across matchings. No positive confirmation of preferential sensory assignment. Exact triplet diagnostic: 14 shared triplets, each present in 3–5 forests, raw positive correlations 5/14 coarse, 9/14 native; overlapping triplets, not independent tests; no consensus. Smoothing and log odds do not restore consistency.

## Decision
FD32B's positive full-roster rank correlations do not survive the stronger roster-matched normalized-alignment diagnostic. This does not prove a composition-only mechanism: subset change, dependence among edges, method-specific observation selection, spatial grain, unequal local measurement timing and actual species-level ecological use remain unresolved. FD33 rejects promotion of the proposed foliage-center sensory-specific relationship within this retrospective design; not evidence that forest vegetation has no biological effect. The prior scenario atlas FD26–29 remains conditional. Stop tuning context models on these seven forests; next independent research direction should require new source-supported observations OR a genuinely distinct broad-scale target (e.g., independently observed range/occurrence response to forest profile distributions without claiming true vertical use). No new species-height dataset, no calibrated ecological SDM.
