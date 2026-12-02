# D04 decision — conditional guild discrimination persists, but mixed-family support is restricted to Vespertilionidae

2026-12-02 JST. Retrospective diagnostic of already inspected predictions, not new ecological validation. Contract 8c4c34b6b6f7b42a3f0bf97b221ae1b5d46fce99; executed calculation archived as audit.mjs at 790f5dda2fd61b25025693c94827e86429eb8b37; full output result.json at a146c192b168faab7eeeed7153d526b16e1c2d56. Input commit bec808af09ec93e34556f60a3c2ba0841cdd0d74; fetched exact source files with returned Git blob IDs d735fa87081e306696021634a812e0233be3212f (family predictions), 2b40e9b8efc982ed49f31d571ee94117a364498a (archived scores), 91707b2970e11d443580c00006be43b004580f7f (V55B predictions including family map). The calculation used those fetched contents, not a new V55B fit. Archived Node wrapper independently checks input Git blob hashes when run; that wrapper was not separately executed in this turn. Every paired score was checked against its probability and observed label; original overall loss replayed within 1e-10; conditional dynamic-program scores checked against shift invariance and exhaustive assignments in all mixed strata.

| roster | species | region-species rows | families | overall B / W | pure-strata contribution to B-W | mixed contribution |
|---|---:|---:|---:|---|---:|---:|
| original |62|69|9|.711709/.230245|.350264|.131200|
| common_external |32|37|6|.704544/.258103|.357920|.088521|

Pure label family-region strata account for 72.75% and 80.17% of the respective original weighted gain. This is an arithmetic contribution, not a causal partition or proof that the classifier uses only family identity. Original mixed support: 4 regions, 4 strata, 22 rows, 19 unique species, 31 opposite-label pairs; external: 3 regions, 3 strata, 15 rows, 13 unique species, 27 pairs. Every mixed stratum is Vespertilionidae. Deleting that family leaves no conditional comparison.

Conditional assignment log loss per species given each family-region's observed open count, equal strata within regions and equal regions:
| roster | region | n / open | B | wing | uniform | B-W |
|---|---|---|---:|---:|---:|---:|
| original | Australasia |2/1|.694225|.465970|.346574|.228255|
| original | East Asia |4/2|.531614|.024080|.447940|.507534|
| original | Europe |10/3|.311607|.064005|.478749|.247602|
| original | North America |6/1|.474093|.108557|.298627|.365537|
| original | region mean | |.502885|.165653|.392972|.337232|
| external | East Asia |2/1|1.550258|.377072|.346574|1.173186|
| external | Europe |10/4|.380562|.306512|.534711|.074050|
| external | North America |3/1|.166231|.078326|.366204|.087905|
| external | region mean | |.699017|.253970|.415829|.445047|

Conditional wing improves B in all seven mixed strata, and pooled conditional uniform in both rosters; it is worse than uniform in original Australasia and external East Asia. External East Asia has only two species and a poorly ranked baseline; its contribution to the external region-mean conditional gain is .391062/.445047 (87.87%). The other two regional gains are small (.07405/.08790; mean .08098). This is post-result descriptive decomposition, not another test. Conditional scores have a different support and weighting from unconditional log loss, so magnitudes cannot be compared as a causal variance partition. Positive probabilistic assignment gains are consistent with the weaker same-family rank diagnostic on external labels; the metrics answer different questions.

Conclusion: original cross-family/region transfer of coarse guild labels remains positive. Conditional discrimination is possible in the sampled Vespertilionidae, not shown to recur across multiple families, and the external conditional magnitude depends strongly on one two-species stratum. Neither analysis identifies actual local habitat use or vertical niche, because the nominal guild definition may include morphological/acoustic information. D03 completed with no new nonexact trait join, D01/D02 pair support stops remain; no further sensory-over-wing rescue or main merge/submission. Update manuscript limitations with this diagnostic before treating the positive guild result as evidence of general convergence.
