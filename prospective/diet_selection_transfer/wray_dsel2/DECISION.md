# DSEL2 completed: recorded diet transfers; a fixed diet/trap correction does not add value

2026-12-14 JST. Bat-only reanalysis of the Wisconsin2015-2018 Wray study series. Primary protocol b9f4bb208bae1d3b3a260d26595263f5749958b6; executed original code SHA256 b8373e1cb277699f79ba1939c52e084749b9b4d45a827ebc782024e9c897d3cb. Source-taxon sensitivity separately frozen at97878b07f3c54fa85c7238c4373c7ba6cc8b84c7 after inspecting original scores. It does not replace the primary result.

## Decision

RECORDED_DIET_PREDICTION_TRANSFERS_WITHIN_SPECIES / NO_INCREMENT_OVER_DIET_HISTORY_FROM_FIXED_RATIO_CORRECTION / CAUSAL_SELECTION_AND_SPECIES_SPECIFICITY_NOT_IDENTIFIED.

Mean diet learned at other sites predicts the recorded nine-order DNA composition better than contemporaneous local trap counts alone. A transferable multiplicative diet/trap correction S is worse than diet-only D in both species, in the spatial holdout and forward temporal test. This is evidence about predictive information in this campaign, not evidence that prey selection is absent. A pooled-diet comparator was not tested; D outperforming A does not establish a species-specific advantage over generic bat diet.

## Admitted observations

Diet: Wray et al.2022, https://doi.org/10.1002/ece3.8978, Figshare17267150.v1. Resource counts: Wray et al.2024, https://doi.org/10.1111/ele.14437, Figshare24954366.v1. Provider MD5 and retained SHA256 were verified. The publications cover the same Wisconsin series and are not independent field replications.

Primary treatment-only support is211 pooled-roost guano samples and194 species/site/year/week contexts: Eptesicus fuscus81 samples/73 contexts/four sites; Myotis lucifugus130 samples/121 contexts/seven sites. Two site codes occur in both species, so these are nine distinct physical sites, not eleven independent locations. Exact site/year/week joins, source dates, weeks20-36 and positive matched totals were enforced. Ten year/date conflicts were excluded without correction. ENG is control-labelled in the trap table and was excluded primarily, then included in a fixed sensitivity. Unmatched locations were not guessed.

DNA reads were closed within sample before equal-sample context averaging. Trap counts were used once per context. All training and evaluation means use equal site weights. The nine-order endpoint excludes other recorded arthropods rather than treating them as absent. Matched-read coverage across admitted samples has median96.59%, mean88.38%, minimum0.73%; the low minimum reinforces that these are conditional recorded compositions, not complete diets.

## Primary predictive losses

Squared Hellinger distance, lower better; DNA-read endpoint, epsilon.02, treatment-only. Spatial tests hold every year from one physical site out. Temporal tests train2015-2016 and test2017-2018; test sites can have occurred in earlier years.

|Model|EPFU held site|MYLU held site|EPFU forward|MYLU forward|
|---|---:|---:|---:|---:|
|U uniform|0.488865|0.456960|0.495994|0.495987|
|A local traps|0.395359|0.374131|0.392949|0.381800|
|D training diet mean|0.318994|0.277540|0.300990|0.320129|
|H Hellinger diet centroid|0.329475|0.263810|0.285391|0.313997|
|C seasonal training diet|0.319915|0.283989|0.303086|0.322147|
|M equal A/D mixture|0.335827|0.299131|0.322229|0.324422|
|S fixed diet/trap correction|0.410109|0.305393|0.383948|0.346641|

D reduces mean error relative to A by19.315% for EPFU and25.817% for MYLU in held-site tests, winning at3/4 and7/7 sites. In the forward test the reductions are23.402% and16.153%, winning at4/4 and4/5 evaluated sites. These are relative error reductions, not accuracy percentage points. D-versus-A gains remain positive after deleting any single scored site; these deletions summarize saved scores and do not refit models.

S raises error relative to D by28.563% and10.036% in held-site tests, and27.562% and8.282% in forward tests. S improves on A for MYLU, but that does not meet the actual multiple-baseline objective. Seasonal C and loss-matched H were fixed before scores; S does not exceed them in mean primary performance. EPFU has only four primary held sites and therefore cannot meet the five-site broad descriptive-support gate regardless of score.

## Sensitivities and source-taxon issue

For each admission set/species/split, all six combinations of measurement(reads/OTU incidence) and epsilon(.01,.02,.05) give D<A and S>D in mean Hellinger loss. Including ENG does not change this conclusion. MYLU is identical across admission sets; duplicate settings and alternative measurements are not independent biological evidence.

OTU120(Cimex adjunctus, Cimicidae) was retained by the original nine-order definition. It is a known bat ectoparasite(Talbot et al.2016, https://doi.org/10.1186/s12862-016-0839-1); its exact route into these samples is not identified. Coverage inspection found it in three primary MYLU samples/contexts,0.2097% of pooled matched reads but up to72.074% of one sample and36.037% of one context. That local concentration required a concrete sensitivity, not dismissal by the pooled percentage.

The separately documented post-score sensitivity removed this one source family row and changed nothing else. Support remained unchanged; every EPFU score remained identical. MYLU D-versus-A reduction became26.208% for held sites and16.074% forward, versus25.817% and16.153% originally. D<A and S>D remain true in all saved settings. Original outputs, altered-target outputs and the explicit after-score timing are retained. No further filters or thresholds were tuned.

## Verification and interpretation

An independent reviewer reconstructed the primary EPFU/BAL fold from the admitted context table:28 held contexts, seven models, three equally weighted training sites. All196 predictions agreed within8.88e-16. The reviewer checked all42 distinct split memberships, single-trap resource vectors,336 mean-score rows and480 model-comparison rows. No split or aggregation defect was found. Original execution produced23604 model/context prediction rows; the source-taxon sensitivity produced the same number. These are saved calculations, not that many observations or independent validations.

The biological statement supported here is limited: information in observed diet is useful beyond the particular local blacklight abundance proxy, and transfers across sampled sites and years. Those observations can contain foraging selectivity, hunting-ground access, assay bias and trapping bias. The test does not separate those explanations. A fixed multiplicative correction failing to outperform diet history does not imply no prey selection or no resource effects. Species specificity against pooled diet, coexisting-species causal partitioning, individual preference and any vertical mechanism remain untested.

The main goal of this stage is complete. Exact code is committed; the full prediction/support tables and input receipts accompany the research delivery. Ghana remains a separate endpoint/campaign and is not pooled numerically with these losses. Independently acquired Hartke Eifel matrices are structurally paired at three colonies and six rounds; they await a separately frozen within-colony temporal analysis. No Hartke predictive result is claimed. Fruit/flower sources lacking joint site/time keys were not fitted. See ../NEXT_SOURCE_ADMISSION.md.
