# DSEL4: same-species transfer versus local dietary history

Date: 2026-12-14 JST. Status at this file's first commit: new comparator scores not computed. This is a RETROSPECTIVE diagnostic designed after DSEL3 results were inspected, not preregistered independent confirmation or a new field dataset. DSEL1B/DSEL2/DSEL3 and BatVerticalDB v12 remain unchanged.

## Motivation and scope

DSEL3's own-colony history H outperformed P, but P included another bat species. That comparison did not isolate local history beyond species identity. Test whether own-colony diet predicts a later interval better than a different colony of the same species, with equal historical time support. Also compare a same-species donor with other-species donors to describe within-species transfer. All predictors use past diet only; there is no contemporary resource predictor in this stage.

The BatVerticalDB v12 roster has24 Neotropical taxon keys; the five completed DSEL bat species have no exact overlap. Its diet input is a species-level plant-food trait and its response is capture stratification, not a paired measured diet or individual flight height. No direct diet-resource-vertical merge is admitted. The v12 analysis is already complete at a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf; do not rerun it here.

## Source and why WI is eligible here

Use Hartke et al. processed data, article DOI10.1002/ece3.73509 and Zenodo10.5281/zenodo.17831245. Same validated inputs as DSEL3:

- guano_MT_comm_matrix.csv SHA256 df1c605019777cf57f5a874f9bf91351f294e880afa19bad9b22b670c1a6bad2
- community_matrix_metadata.csv SHA256 64cbab28d93aefdfd9b4652c18c549c1d2da19fa09cd1ddc907b8ab90ea831d0
- taxonomy_crosswalk.tsv SHA256 b369a737a5ef70f0be7baba5f49eefec9a026848b8d9590918e5b76007469050

BE/FL are P.austriacus; NP/WI are P.auritus. WI's insect traps failed, so WI was correctly excluded from DSEL3's paired diet-resource analysis. Its52 processed guano samples remain in the matrix and include48 single-pellet EP samples. Guano-only prediction does not require trap measurements, so WI is explicitly eligible for this new question. Do not fill its missing traps with zero and do not alter DSEL3.

The full guano matrix contains233 samples, including213 EP across23 colony-rounds. Primary eligibility: at least five positive retained-taxon EP samples per colony-round. The common observation window is rounds3–7, expected20 contexts and185 EP. All four colonies have this window. Sample pellets are not verified unique bats. Species are associated with colony/geography; two colonies per species cannot establish broad species effects.

Keep the prior source caveats: deposited versus published taxon counts differ; prose year2024 conflicts with explicit2022 dates and article; use round ordinal without date repair. SP pool size is five in metadata versus five to ten in the paper; count each pool once. Raw sequencing is not reprocessed. The full ZIP hash was not verified; selected member CRC and input SHA256 were verified.

## Fixed endpoint and aggregation

Primary universe: all335 Class|Order|Family keys from the full3623-taxon source dictionary. Retain source labels detected in only one stream or colony, and keep the two Asaphes taxa under Hymenoptera|UNASSIGNED. No selection by target prevalence, no diet/trap intersection. The dictionary is fixed from the already known source, not an open-vocabulary validation.

For each sample, count binary taxon detections in each category. Average these counts over the eligible EP samples within a colony-round, then close to sum one: d_cr. Thus the endpoint is relative taxon-detection composition, not abundance, biomass, meal mass, or necessarily direct ingestion. Keep exact sample memberships and before/after totals. All four donor histories are aggregated identically.

## Time splits and seven predictors

Primary test rounds6 and7 at each of the four colonies, eight target contexts. For target6 use shared past rounds3,4,5. For target7 use shared past rounds3,4,5,6. Every source colony uses the exact same historical rounds and no current/future diet. At least three shared earlier rounds are required. Round2 is excluded from fitting because WI has no corresponding round. Earlier test6 may enter training for target7; the two tests are not independent. There are two species-pairs, not eight independent biological replications.

Let v_c be the equal-training-round mean of sqrt(d_cr). For a donor set C, h(C)=close((mean_c v_c)^2), weighting colonies equally. Let T_e(p)=(1-e)p+e/K; e=0.02 primary. Smooth the final centroid, not the observed response. No coefficients or hyperparameters are fitted or selected.

- SELF = T_e(h({target colony})).
- SAME = T_e(h({the other colony of the same species})).
- OTHER = T_e(h({the two colonies of the other species})).
- SPECIES_POOL = T_e(h({target colony and its conspecific donor})).
- GLOBAL_POOL = T_e(h({all four colonies})).
- LAST = T_e(d_target,last historical round).
- U = uniform1/K.

SELF and SAME each use one colony with identical historical rounds. OTHER has two donor colonies; retain this sample-support difference when interpreting it. Pools include the target colony's past, not the held response. No model is called an unobserved-colony forecast if it uses that colony's past. SAME/OTHER can be described as temporal predictions using other colonies' past data within this source.

## Scoring and primary contrasts

Primary loss H2=1-sum sqrt(d_observed*p); secondary TV=0.5sum|d_observed-p|. Save per-context, per-colony, per-species and overall losses. Average target rounds equally within colony, then colonies equally; each species has two colonies. Compare all models on identical target support within a setting. Report absolute loss differences and relative error reductions with named denominator. Do not present these as classification accuracy or percentage points.

Primary contrast1: SELF versus SAME, testing predictive value of local history beyond a conspecific donor. Contrast2: SAME versus OTHER, testing predictive transfer associated with species across these colonies. The pool and LAST models are fixed context comparators, not alternative primary endpoints chosen by their ranking.

A broad descriptive claim for either primary contrast requires lower mean H2 overall, in each species-pair, and in each of the four colony means. If this fails, report the heterogeneity rather than infer no effect. No p-values or population confidence intervals: only four colonies/two pairs, two late rounds, shared seasonal context and retrospective reuse. Do not infer individual specialization, memory, causal food selection, isolation of habitat versus species, or vertical mechanisms. More favorable settings do not replace the primary result.

## Seven one-factor sensitivities

All retain the same candidate common window and eight targets; verify and report any support change caused by positivity. Do not search combinations.

1. e=0.01.
2. e=0.05.
3. Order-level34 categories instead of335 families.
4. EP+SP, each pool one sample; retain the minimum-five-positive-EP gate.
5. Close each sample to unit composition before averaging, rather than closing mean counts.
6. Exclude Ischnopsyllidae and exact Demodex folliculorum, the two pre-score taxonomy flags from DSEL3; rebuild category keys, retain all other taxa and full coverage audit. This does not assert contamination or complete decontamination.
7. Fixed early/late: train on rounds3,4,5 for BOTH targets6 and7. LAST uses round5 for both.

## Execution, verification and stop

Archive this specification/config before new comparator scoring, retaining its retrospective status. Save input/code hashes, source memberships, context profiles, donor identities, exact train/test rounds, predictions, all scores, primary contrasts, sensitivities and environment. Independently reconstruct WI target6 directly from the source, verifying inclusion of WI diet without invented resource data and the identical3–5 training window for every donor. Recompute equal-colony summaries separately. Do not refit earlier stages or add outcome-driven thresholds/removals. After declared runs and concrete implementation checks, preserve the result and finish this stage.
