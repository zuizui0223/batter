# V33 cross-domain cross-genus routing decision (2026-11-29)

Frozen protocol f07eb40e44768e76377a5284ed2a900ba1b76544; run head 92a821638d9a95dbec890e8eb11cae3b5f97f19a, workflow 46260302605, job 141338199547 completed success. Artifact 15310040902, 6760 bytes, SHA256 ef8a26ec0ee95e0302dad58b01e94fdff85193bb2fc6522719382827dee6aac3 independently matched the downloaded ZIP; full ZIP CRC passed. Member macro_fd_v33_result.json reports COMPLETE and primary_pass=false. All V32 control MSE values reproduced exactly. Null movable fraction 0.9529914529914529; no denominator failures in any admitted target pool.

## Primary 234 taxa, 7264 cells, six regions
Relative wing MSE reduction for F_wing:
| grain | vs T | vs A | vs G | regions better than T/A/G | null rank <= observed |
|---|---:|---:|---:|---|---:|
| 5 | 1.7886% | 6.0376% | 7.0837% | 5/4/4 of 6 | 1/199 |
| 10 | 0.9773% | 8.1620% | 6.3100% | 4/4/4 of 6 | 4/199 |

F_wing MSE .09485488515412409 / .11250108914525149. Permutation lower 2.5% .09531789329083691 / .11259095097718694. Both grains below null threshold; delete-one-region mean gains positive against T,A,G. Required >=5/6 regions beating A and T fails. Higher coverage (4174 cells, 5 regions) F_wing gains vs T +0.795%/+0.876%, vs A -9.662%/-15.909%, vs G +1.695%/+3.630%. Thus a small conditional routing signal beyond local mean and shuffled routing labels, not a robust global transfer improvement.

Reciprocal F_strategy vs T +2.214%/+2.297% (6/6), vs A -42.063%/-39.171%, vs G -4.492%/-12.538%. Higher coverage F_strategy vs T +0.673%/+0.332%, vs A -18.658%/-16.152%. No universal reciprocal result.

## Decision
Retain the negative primary verdict. Potential mapped community means are not observed assemblage traits or flight heights. No independent regional observations, no causal claim. Same 6 regions at both grains, not independent replication. Do not tune routing bandwidth or switch the target domain to declare V33 successful. Use artifact digest above to recover original complete results; no merge.
