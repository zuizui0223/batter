# DSEL3: Hartke/Plecotus future-round diet prediction

Status: frozen before any DSEL3 prediction scores are computed or inspected.
User-facing date: 2026-12-14 (Asia/Tokyo). Previous stage: DSEL2, commit d86b12a60bdf36ac500e5bf569c26addeab43da1.

## 1. Question and estimand

Does a contemporaneous insect-trap detection profile, corrected using earlier paired diet/resource observations, improve prediction of a later round's guano taxon-detection composition beyond the same colony's dietary history? This is a held-diet prediction conditional on traps collected in the held interval, not a forecast made before those traps are collected. The primary taxonomic resolution is family, to resolve change within insect orders. Order-level results are a predeclared sensitivity, not an interchangeable endpoint selected after scoring.

Use the authors' processed 0/1 matrix from Zenodo 10.5281/zenodo.17831245 (article 10.1002/ece3.73509). Counts of detected taxa are neither insect abundance nor biomass, and guano detections need not all represent direct ingestion. No raw-sequence reprocessing or species-label corrections. Do not refit Ghana/Wray or alter the manuscript/atlas.

## 2. Source, support, and exclusions

Inputs and SHA256:

- guano_MT_comm_matrix.csv: df1c605019777cf57f5a874f9bf91351f294e880afa19bad9b22b670c1a6bad2
- community_matrix_metadata.csv: 64cbab28d93aefdfd9b4652c18c549c1d2da19fa09cd1ddc907b8ab90ea831d0
- taxonomy_crosswalk.tsv: b369a737a5ef70f0be7baba5f49eefec9a026848b8d9590918e5b76007469050

Paired colonies BE, FL, NP; processed rounds 2–7 only. WI has guano but no working insect traps and is explicitly excluded, never zero-filled. Metadata's prose year 2024 conflicts with its explicit 2022 round dates and the article; use the round ordinal, without silently changing any date. Round 8 is absent from the processed matrix and not reconstructed. Data provenance uses verified ZIP-member CRC and hashes; the entire 4.4 GB source archive was not downloaded or checksum-verified.

Primary guano: single-pellet EP samples, at least 5 positive retained-arthropod EP samples per colony/round. Pellets are sampling units, not verified distinct bats. Primary resources: the six bins 18–20,20–22,22–24,00–02,02–04,04–06. A site/round contributes only if all six bins are represented and all selected bottles have a positive retained-taxon total. A colony/round needs at least one complete site. Never interpret an absent site/bin as a zero catch. Expected primary support: 17 colony-rounds, excluding BE7; observed-site turnover remains a limitation.

## 3. Fixed taxonomic universe and profiles

Use all 3,623 taxon names in the deposited full 24-hour matrix and its audited taxonomy dictionary, including taxa detected only in one sampling stream or only outside the paired contexts. This is a fixed source-level label universe; it is not an open-vocabulary validation. Do not select taxa by held-out diet prevalence or retain only diet/trap intersections.

Family key = Class|Order|Family; empty Family becomes UNASSIGNED within its order (the two Asaphes taxa stay in Hymenoptera|UNASSIGNED). Expect 335 keys. Order key = Class|Order, expect 34 keys. All Arthropoda classes remain. A taxonomy-only sensitivity excludes the bat-flea family Ischnopsyllidae and the exact human-associated mite label Demodex folliculorum, identified before any incidence/model scores; this is not comprehensive parasite decontamination or an assertion that every such detection is contamination. Source support: bat ectoparasite study DOI10.3897/zookeys.260.3971 and human follicle-mite study DOI10.1093/molbev/msac125.

Additional source discrepancies remain explicit: publication counts (3483 total taxa, 2382 night/guano taxa) differ from the supplied processed matrices (3623 and 2534); the analysis uses the deposited matrices and does not force reconciliation. SP pool size is five pellets in Metadata.md versus five to ten in the article; every SP pool is one sample in the sensitivity.

For sample j, x_jk is the number of taxon detections in category k. Primary diet d_cr = closure(mean_j x_j), averaging EP samples in a colony/round then dividing by the sum across categories. Primary resource a_cr = closure(mean_site mean_bin mean_bottle x_j), with equal weight for each complete physical site and each of the six clock bins; technical duplicate bottles, if any, are averaged within site/bin. All counts, exclusions, coverage and exact sample IDs must be retained in outputs. This endpoint weights taxon detections, not equal closed pellet compositions. A predefined sensitivity closes each sample first and then uses the same unit/site/bin means.

## 4. Temporal folds and predictions

Primary: rolling origin, train on all eligible same-colony rounds r<t, with at least three training rounds, test t in {5,6,7}. No contemporaneous or future diet from any colony enters fitting. Expected test support: 8 contexts (BE5–6, FL5–7, NP5–7), nested in 3 colonies. Later folds may use earlier test rounds once they have become historical; tests are not independent replicates. Cross-colony model P uses only other colonies' eligible rounds r<t. All eligible past rounds get equal weight within each colony.

Let close(x)=x/sum(x), T_e(p)=(1-e)p+e/K, e=0.02 primary. Let overbars be equal training-round averages, g = mean_train[log T_e(d) - log T_e(a)]. No estimated tuning coefficients or hyperparameter selection.

- U: uniform 1/K.
- A: T_e(a_test), current resource detection composition.
- D: T_e(mean_train d), historical arithmetic diet.
- H: T_e(close((mean_train sqrt(d))^2)), historical Hellinger centroid (loss-aligned comparator).
- L: T_e(d_last_training_round), last observed diet persistence.
- M: 0.5 A + 0.5 D, fixed equal mixture.
- S: close(A * exp(g)), current resources with fixed multiplicative correction learned from earlier paired data. Use log-space normalization to avoid overflow.
- S0: close(T_e(mean_train a) * exp(g)), the same correction with historical mean resources; comparing S with S0 specifically assesses the contribution of contemporaneous resource information.
- P: T_e(close(v^2)), where v is the equal-other-colony average of each other colony's mean_train sqrt(d). Each other colony must have at least three eligible earlier rounds; require two other colonies. P is a past-only cross-colony comparator, not evidence separating species from geography.

The held response d_test is not smoothed. Check all probabilities sum to one and all train rounds precede the test. A primary context is evaluated for all 9 models on identical support.

## 5. Scores and interpretation

Primary loss: squared Hellinger H2=1-sum_k sqrt(d_test,k*p_k), lower is better. Secondary: total variation TV=0.5 sum_k |d_test,k-p_k|. Average equally over test rounds within a colony, then equally over the three colonies. Save context and colony scores, matched comparator differences, per-colony win signs, and leave-one-colony-out summaries. Percent error reduction versus comparator B is 100*(loss_B-loss_model)/loss_B. Do not pool pellets or bins as independent validation units.

The primary incremental resource claim requires S to beat D,H,L,M,S0 in aggregate H2 and in all three colony means. Otherwise report the exact boundary and no broad incremental-value claim. This is a descriptive gate, not a p-value or proof of absence. D/H/L versus A assesses the usefulness of dietary history; H versus P addresses colony-associated history, with species/colony confounding retained. With only three colonies and one short seasonal sequence, no population-level confidence interval, independence claim, causal preference claim, or universal species transfer. Any family/order disagreement is substantive, not a reason to substitute endpoints.

## 6. One-factor sensitivities (all fixed before scoring)

Run each against primary with all other definitions unchanged; do not search arbitrary combinations.

1. e=0.01 and e=0.05.
2. Order instead of family resolution.
3. EP+SP guano samples, each pool counting as one sample, not five animals.
4. Equal closed-sample composition instead of closing averaged taxon counts, for both diet and traps.
5. Common five night bins (drop04–06 everywhere); allow BE7 if it meets support; expected 9 test contexts.
6. Fold-common physical sites: retain only sites complete in every selected training round and the target round for that colony; recompute BOTH training and test resources on this intersection. Keep the same candidate training rounds, do not drop an earlier round to rescue an empty intersection. FL7 may be unavailable. Other-colony diet P stays past-only and uses eligible primary-context diet. Compare models within the same sensitivity support and state changes in target contexts.
7. Fixed early/late: train rounds2–4 only, predict5–7 without updating diet or resource correction (8 primary-supported targets). P also trains on2–4 only.
8. Exclude Ischnopsyllidae and exact taxon Demodex folliculorum before aggregation and rebuild the category universe from the remaining source dictionary. Retain raw before/after detection totals and exact affected contexts; no other taxon removal.

## 7. Execution and stopping

Commit this protocol and its machine-readable configuration before model scoring. Save the exact executed code, input hashes, fitted weights, context profiles, fold memberships, predictions, scores and environment. Independently reconstruct one family-level fold from source files and check time isolation and shared-site effort handling. Preserve any failed support gate. After all declared runs and concrete-risk checks, stop parameter/taxon searches; summarize results, limitations, and their relation to the already frozen DSEL1B/DSEL2. Store the complete data/result deliverable and an updated state file for continuation.
