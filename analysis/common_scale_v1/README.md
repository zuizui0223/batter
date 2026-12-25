# common_scale_v1: one scale for the ecological claims (2026-12-25)

**Superseded by `../meta_v1`.** Its intervals for the voice result ([.33, .57]) were too narrow; the corrected one is [.17, .70]. Kept as the record of the first pass.

Exploratory. Written after the individual results were known.

**Scale.** In each forest, the Spearman correlation between a species attribute and its effort-corrected upper share. At least four species. Fisher z weighted by species number minus three, averaged over panels in a forest, then over forests. Intervals: random effects with the Hartung-Knapp correction. P values: 4,999 shuffles of the attribute over species and 4,999 Brownian draws on the tree, two-sided, larger one reported. Holm and false-discovery corrections run over all 35 comparisons. Pair claims use |attribute difference| against |difference in upper share|. Order between forests uses species shared by two forests (at least five), with a forest bootstrap.

**Files.** `run.py` (all comparisons), `robust.py` (harder conditions for voice and bone), `results/common_scale.csv`, `results/robustness.csv`, `results/forest_rho.json`, `results/ledger_mapping.csv` (61 entries of the 6 December ledger of positive results, sorted by whether this scale can hold them).

**Reading.** Finger ratio in all captured bats is the strongest attribute (+.58, 16 forests, 58 species; Holm .014). Order repeats between forests (+.64, Holm .016). Distant relatives differ more in height (+.17, Holm .007). Call bandwidth in recorded insect-eaters is positive in 9 of 9 forests (+.46 [.34, .57]; P .014/.037) but does not survive correction over 35 comparisons (false-discovery .13), and does not pass without Limousin and Belarus (+.39, P .10/.15). The wider-gap claims are weaker than the order claims (bone +.21, P .029; voice +.15, P .12), in line with the independent dyad analysis in `voice_bone_v1/macro`.

**Limits.** The same forests serve all rows, so rows are not independent. Few species per forest hide differences between forests. No bone test outside the Neotropics passes the four-species rule.
