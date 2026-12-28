# Nonfruit digit completion v1 — 2026-12-28
Parent PR #153 67839aac; sources and analysis plan frozen at daca8ea. No new capture counts, no canonical DB rewrite, no imputed lengths. Measured-source overlay is in measurement_totals.csv, eligible_completed.csv.gz, and target_audit.csv. Exact previously accepted traits retained; 18 overlapping #153 size-model coefficient rows numerically replayed.
## Recovery
Of 22 gleaning animalivore and 13 nectar species present in the paired layer capture database, complete measured total digits and mass increased 11→13 and 5→9 respectively (six distinct newly measured species, 28 rows/286 captures with the new morphological linkage). Primary 11 specimens (one source may report adult-sized rather than explicitly adult). Values are geometric species means of direct whole-digit or complete segment sums; units mm.
| Guild | Species | DIII | DV | Source |
|---|---|---:|---:|---|
| animal_glean | Lophostoma silvicola | 105.951 | 84.660 | Husson 1962 3 adult-sized specimens |
| animal_glean | Mimon bennettii | 101.250 | 77.240 | Husson 1962 2 adults |
| nectar | Anoura caudifer | 77.100 | 49.000 | Husson 1962 adult |
| nectar | Choeroniscus minor | 74.300 | 48.500 | Husson 1962 adult holotype |
| nectar | Eonycteris spelaea | 120.100 | 80.400 | Xie et al 2020 molecularly identified adult |
| nectar | Macroglossus minimus | 82.324 | 62.321 | Jentink 1902 3 reproductive/adult |
One L. carrikeri candidate with reserved identification is sensitivity only (81.5/73 mm from complete segment sums); see measurement_totals for exact value; Lichonycteris split rejected. For L. silvicola independent historical Brazilian sex means from Willig 1983 as quoted by Smith 2008 are alternate-only. Strict adult sensitivity excludes the adult-sized L. silvicola primary specimens. Exact allometric adjustment uses the previous compiled mass, not specimen-specific mass; sources are heterogeneous (preservation and CT vs whole/summed digits). See SOURCE.md and audit.
## Results
Within forest/source/panel/family/guild exact grouped binomial lower capture odds with effort offset and both measured digit totals plus mass, effects per 10% digit length:
| Cohort | Before rows/forests/species | After rows/forests/species | DIII | DV |
|---|---|---|---|---|
| Nonfruit | 111/15/36 | 134/17/43 | -1.658 [-3.296,-.021] | +1.789 [-.143,3.722] |
| Animal glean | 29/6/9 | 36/7/11 | -1.379 (CI unavailable) | +2.641 (CI unavailable) |
| Nectar | 12/6/3 | 28/11/8 | not estimable | not estimable |
| Animal glean + nectar | 41/10/12 | 64/13/19 | -1.515 [-3.146,.117] | +2.850 [-1.295,6.995] |
| Aerial | 43/8/19 | 43/8/19 | -.751 [-2.981,1.478] | +.853 [-1.084,2.790] |
Primary Holm p=.094876 both (raw .0474, .0673). More support / narrower interval than #153, but not adjusted confirmation. New capture comparison support includes previously measured Eonycteris robusta 504 captures in Palanan (formerly singleton within guild/family), plus 6 new morphological species. No new geographically independent forest. Equal forest weights DIII -2.757 [-5.867,.352], DV +3.398 [-.578,7.374]. n>=10 sensitivity only 26 rows/20 spp with incomplete deletion intervals. New species leave-one-out point signs always retained; in strict adult-only both CIs cross zero; uncertain L. carrikeri sensitivity both CIs cross zero. Animal/nectar pooled estimates also retain signs across all source/drop sensitivities.
Full control (peak, bandwidth, AR, WL, mass) nonfruit 75 rows/13 forests/21 spp, 1183 captures: DIII -3.079 [-16.420,10.261], DV +3.201 [-10.155,16.557]. This excludes pteropodid observations because acoustic traits are structurally missing; no inference about their independent acoustic controls. Target combined full model 38/10/10 fails fit; separate guilds fail support.
Phylogenetic GLS on effort-corrected lower share: nonfruit size 119/17/37 DIII -.280 [-.591,.032], DV +.308 [-.075,.691]; nonfruit full 75/13/21 DIII -.412 [-1.095,.272], DV +.518 [-.259,1.295]. Target combined size 56/13/17 DIII -.209 [-.609,.191], DV +.269 [-.317,.855]. Animal glean phylogeny DV direction opposite, -.260 [-3.149,2.628] (9 spp); aerial -.032 with wide CI. Nectar insufficient 8 spp (gate 10). Cross-family size GLS DV nominal interval excludes zero but corresponding count fit is inconclusive and full count reverses sign; exploratory only.
Direct fruit/nonfruit count interaction (nonfruit minus fruit slope, separate mass slopes, family/guild/forest controls): 305 rows/21 forests/72 spp DIII +1.619 [-4.020,7.258], DV -.817 [-6.160,4.526]; phylo interaction -.117 [-.754,.520], +.078 [-.543,.699]. No evidence of differing slope, NOT evidence of equivalence or universality. Fruit full GLS shows opposing nominal effects on exact rows, not new independent fruit evidence.
## Conclusion
Within-guild opposing digit associations supported directionally across nonfruit strata pooled; more data, not general independent confirmation. Focal guilds require more unique species and acoustic/geometry data; aerial remains uncertain. The response is effort-adjusted mist-net capture distribution, not direct flight or food distribution, and source length heterogeneity, rare catches and phylogeny constrain inference. Keep generalized flight role as hypothesis.
## Replay
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/nonfruit_digit_completion_v1/run.py; python analysis/nonfruit_digit_completion_v1/validate.py. Validation compares exact prior numerical results, input content hashes, raw captures, matched denominator and effect rows. 111 cells, 73 fits, 260 effects, 61 phylogenetic coefficient rows. 
