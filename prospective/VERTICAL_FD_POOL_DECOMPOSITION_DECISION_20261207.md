# Shared-pool decomposition of geographical differences in vertical FD — 2026-12-07

Parent 664eee9e0ab5326d8f79015f4856025ad862fcb7; protocol 51fe0790a4247e443ec5a2af6f0cb08042557677 fixed before scoring. Code a6fca5cc5cff914ad023a04d80116b230bd2fb7f. Initial run 47820447870 completed map calculations but stopped at observed count CSV: blank-containing records column became strings. Reader-only fix 9cf5640500953897fccc279e1cbb9816ebcf21e9 explicitly parses counts, keeps missing values missing, verifies high+low=records. [Successful run 47820671113](https://github.com/zuizui0223/batter/actions/runs/47820671113), [artifact 16059232858](https://github.com/zuizui0223/batter/actions/runs/47820671113/artifacts/16059232858), SHA256 registry 2370778711e3fd88c723db905c0c2d0faf44a9863d4c8e6c489ef0944e3825ad. Prior artifact 16034299794 verified SHA256 3d12334fba146fb9ab6cb65d685f2686f0a023acceaca65d3cea65e0b2815a0f. Existing five trait/map Git blobs and field_inventory blob verified. No refits or independent biological data. Same horizontal mask and H, 71 species/619 cells/28810 species-cells. Max mass error 5.960464477539063e-8; decomposition closure max 5.551115123125783e-17. 113856 map contrast rows, 323 observed contrast rows (repeated metrics/settings, not independent units).

## Estimand

For each pair, restrict both endpoints to the exact common trait-complete roster. Membership component M is the difference in the contribution of nonshared species. On the shared roster, split the remaining difference by averaging the two orders of changing horizontal weights H and upper-layer allocation q. Exact identity delta = M + W + V. Main percentages below are **mean absolute contribution divided by sum of mean absolute contributions** (M,W,V); not causal shares, independent explained variance or a proportion of actual movement. Components can cancel. Signed covariance shares also archived; they may lie outside 0–1 and depend on arbitrary edge orientation; do not use them as causal fractions.

## Conditional map: adjacent cells

958 native four-neighbour edges/612 connected cells, every metric meets >=5 shared represented species for all four scenarios. 821 two-step edges. Mean common/union roster fraction 96.84% for species and phylogeny, 98.82% wing, 98.36% call, 97.50% diet, 97.41% AR/PF. Seven of 619 mapped cells have no adjacent eligible neighbour. M/W/V in %:

| Metric | REML phylogeny (fixed q) | Old canopy | REML canopy |
|---|---:|---:|---:|
| Species TV | 64.8 / 35.2 / 0 | 28.1 / 14.1 / 57.8 | 32.7 / 16.3 / 51.0 |
| Phylogenetic Rao fraction | 60.7 / 39.3 / 0 | 33.2 / 22.4 / 44.4 | 25.7 / 18.1 / 56.1 |
| Wing Rao fraction | 37.2 / 62.8 / 0 | 14.7 / 24.0 / 61.2 | 10.1 / 16.3 / 73.6 |
| Acoustic Rao fraction | 60.4 / 39.6 / 0 | 26.4 / 17.8 / 55.8 | 14.4 / 9.9 / 75.7 |
| Diet Rao fraction | 60.8 / 39.2 / 0 | 27.8 / 17.5 / 54.7 | 23.3 / 15.3 / 61.5 |
| Joint AR/PF fraction | 62.0 / 38.0 / 0 | 24.1 / 14.8 / 61.1 | 15.2 / 9.8 / 75.0 |
| Plant diet contrast | 65.2 / 34.8 / 0 | 15.5 / 8.5 / 76.0 | 11.4 / 6.1 / 82.5 |
| Upper mass | 71.0 / 29.0 / 0 | 12.8 / 5.2 / 82.0 | 8.0 / 3.5 / 88.5 |

Old BM closely matches fixed REML split. Fixed-q V numerically <1e-6 and equal-weight W zero, as required. No new independent verification of q. In primary REML canopy, mean absolute adjacent difference TV=.006845, phy fraction=.001417, wing=.004853, call=.006121, diet=.003738, ARPF=.007537. For fixed REML these are .003221,.000574,.001334,.001376,.001471,.001740. Local differences are larger in canopy-responsive scenarios by construction of their varying q; previous canopy transfer failed, so this is not empirical evidence that actual landscape transitions are larger. V shares for wing/call/diet/ARPF remain >50% under both canopy models, both distances and both weighting conventions (wing 60.5–86.5%, call 52.0–79.9%, diet 54.7–69.0%, ARPF 60.8–80.7%; check exact rows in summary). Species TV V falls to 48.2% in REML canopy H two-step. Phylogenetic fraction V falls below 50% in old canopy. Do not claim universal >50%. Model ensemble is not uncertainty distribution.

Earlier across-cell negative canopy correlations persist with fixed q, so regional geography can arise from species membership and horizontal weights alone. New adjacent-cell readout shows that a canopy-dependent local allocation can strongly alter local FD gradients even when nearly the same species remain. These are different spatial summaries, not contradictory. Do not infer actual scale-dependent mechanisms from modeled contrasts.

## Observed forest comparison (separate methods)

Min5 raw inventory 16 capture forests/89 species/224 forest-species rows, 9 acoustic forests/44 species/76 rows after condition aggregation. Min10: 15/63/142 capture, 8/40/61 acoustic. Require >=5 shared supported taxa, equal species weights, effort-corrected capped proportions. All forest pairs evaluated, not chosen for observed effects; forest-equal incident-edge aggregation. W=0 because no abundance or horizontal suitability weights used.

| Capture metric | Eligible forest pairs / forests min5 | M / V (%) min5 | M / V (%) min10 (pairs) |
|---|---:|---:|---:|
| Species TV | 35 / 11 | 31.9 / 68.1 | 50.6 / 49.4 (10) |
| Phylogenetic fraction | 35 / 11 | 41.2 / 58.8 | 49.0 / 51.0 (10) |
| Wing fraction | 7 / 6 | 56.4 / 43.6 | 88.8 / 11.2 (1) |
| Acoustic fraction | 20 / 8 | 49.6 / 50.4 | 38.3 / 61.7 (5) |
| Diet fraction | 30 / 10 | 46.5 / 53.5 | 20.9 / 79.1 (5) |
| Joint AR/PF fraction | 33 / 10 | 48.8 / 51.2 | 64.5 / 35.5 (10) |
| Plant diet difference | 30 / 10 | 50.2 / 49.8 | 46.9 / 53.1 (5) |

For species TV, mean absolute M=.0932213, V=.1988058, total delta=.185548, with 36.46% cancellation. For phy fraction, cancellation 68.86%; diet fraction 70.33%. Thus restricting to common species or to membership alone can substantially misrepresent net differences; observed q shifts can reinforce or oppose membership. Min5 acoustic species TV 5 pairs/6 forests, M41.4/V58.6; phy fraction M47.9/V52.1, 5 pairs. Min10 only 3 acoustic pairs/3 forests. No acoustic diet fraction support (constant/insufficient diet variation); plant-diet difference zero on four primary pairs, share undefined. Independent JS arithmetic check of species TV and plant difference for both thresholds/methods reproduced available counts and M/V percentages, closure <=5.55e-17. Same data, not independent field replication.

## Decision

POOL_AND_SHARED_ALLOCATION_BOTH_MATTER_DESCRIPTIVE / GEOGRAPHIC_LOCAL_RESPONSE_MODEL_DEPENDENT. Distinguish two facts: (1) conserved species-level allocation plus mapped roster and weights suffices to generate some broad conditional FD patterns; (2) even when shared taxa are retained, empirical capture allocation changes contribute materially to differences between forest record assemblages, but magnitude and trait-specific partition depend on support and threshold. These are observed record distributions, not census species pools, true plasticity or environmental causal response. Map contrasts compare near-identical adjacent rosters whereas forest pairs share only ~25% of union for primary capture TV; not a direct map-vs-observation validation. Sampling/detection variation may contribute. No p-values over dependent pairs; no claim of new universal mechanism. Preserve previous strong-baseline failure and no SDM promotion. Incorporate as distinct results paragraph/figure in synthesis, not as independent studies or a fully validated global forecast. No new point-cloud data. Avoid another tuning ladder on the same held data.
