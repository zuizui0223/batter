# V35 paired wing–acoustic disparity decision

Decision: COMPLETE; primary geography-conditioned FAIL, high-coverage FAIL. Frozen protocol 81298ad107a20dec326a3922cb7aba5d285b54ab; implementation 4f44e1e9b3bcb34c20cb94cb92ecbab0962076a7; workflow b5efdbc5d4dd1a9c26f63c7e4c894dd296d5655b. [Run 46263764258](https://github.com/zuizui0223/batter/actions/runs/46263764258), completed success. Artifact 15310169716, 22576 bytes, ZIP SHA256 7142338a38bbc1e08b2ab91f3f9d935ba03a3fe1945f5f535e3d754694ca3d6d; independently verified SHA256 and ZIP CRC. Member macro_fd_v35_result.json (121653 bytes), SHA256 9d785962caa22dab792b5e7c61ff810d1457b6e81c2d534a36603a4e5f46975c. V34 replay maximum absolute MPD error 1.7764e-15. Identical 161 species, 71 genera, 6406 primary cells/six regions, 2775 high-coverage cells/five regions. Four-trait vectors shuffled together; 9999 permutations per null, fixed species incidence, paired domain distances.

## Frozen contrast

Delta = acoustic fractional deviation from its own conditional expected MPD minus wing fractional deviation from its own conditional expected MPD. All quantities except p in table in percentage points (fraction x 100). p is the registered upper-tail Monte Carlo fraction with +1 correction; significance criterion is observed above the 97.5th percentile, plus positive regional deletion contrasts, not p<.05. Same draws shared across grains and cohorts, not independent replications.

| Null | Cohort | Grain | Wing deviation | Acoustic deviation | Delta | Null 95% interval | p | Pass |
|---|---|---:|---:|---:|---:|---|---:|---|
| genus | primary | 5 | -18.8389 | +0.4321 | +19.2710 | [-21.4533, 17.2109] | .0084 | yes (secondary) |
| genus | primary | 10 | -17.6475 | +0.7015 | +18.3490 | [-21.5444, 16.5488] | .0101 | yes (secondary) |
| genus | high | 5 | -22.6976 | +0.9485 | +23.6461 | [-18.6987, 19.4968] | .0046 | yes (secondary) |
| genus | high | 10 | -21.1088 | +0.4796 | +21.5884 | [-18.5381, 18.7744] | .0090 | yes (secondary) |
| genus + geography | primary | 5 | -0.0368 | +1.3160 | +1.3528 | [-1.9838, 1.9762] | .1114 | no |
| genus + geography | primary | 10 | +0.0842 | +1.1194 | +1.0352 | [-1.8665, 1.8551] | .1603 | no |
| genus + geography | high | 5 | -0.2716 | +0.5841 | +0.8557 | [-1.7201, 1.6607] | .1623 | no |
| genus + geography | high | 10 | -0.4691 | +0.7129 | +1.1819 | [-1.7145, 1.6650] | .0869 | no |

Primary paired contrast attenuates by 92.98% / 94.36% relative to genus-only reference. This is a difference between conditional reference models, not a variance partition or causal fraction explained. Wing-only lower-tail p=.0082/.0091 under genus and .4670/.5601 under geography; acoustic upper-tail p=.0874/.1100 under geography. No equivalence claim for acoustic dispersion. Domain-z difference also fails primary geographic criterion (p=.1695/.2309). Genus-only p=.0477/.0498 for z contrast, not passing its 97.5% percentile; report as secondary, not rescue.

## Support and diagnosis
Genus-only 112 movable taxa / 71 strata, primary pair masses involving at least one movable taxon .8543/.8600. Geography-conditioned 49 movable taxa / 133 strata, primary pair masses .4321/.4458. On the latter movable-pair contributions alone, relative contrast +2.75/+1.97 pp (descriptive), still much smaller than genus-only full contrasts. Restricted exchangeability is not complete phylogenetic adjustment, and smaller mobility constrains inferential resolution. East Asia primary geographical contrasts +8.81/+7.60 pp, regional tail fractions .0485/.0433, not a prespecified regional discovery test. North America +1.01/+1.08 pp; Africa +.24/+.68; Australasia -1.49/-2.51; Europe -3.34/-2.97; South America -.08/-.03. Primary delete-one-region contrasts span [-.259, 2.187] and [-.346, 2.090] pp; high coverage [+.195,1.752] and [+.333,2.218]. The primary sign fails leave-one-region support. High coverage is overlapping support, not independent replication. 
## Interpretation and closure
A genus-only wing deficit is a conditional descriptive finding; it is not robust to accounting for coarse geographic structure of ranges. Do not describe the attenuation as evidence of ecological sorting, competition, geographic causation, or conserved acoustic diversity. The restricted null can also condition on genuine trait geography and the sampling of the matched roster. Close V35; no tuning bins, statistic, trait roster or thresholds and no regional subgroup rescue. The V34 GEDI prediction failures and V33 transfer failure remain unchanged. Further work requires a distinct estimand or independent evidence rather than repeated repartition of these known outcomes. No merge.
