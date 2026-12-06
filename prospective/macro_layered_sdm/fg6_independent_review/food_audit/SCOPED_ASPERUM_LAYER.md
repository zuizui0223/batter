# Separate FG6 source-scoped Solanum asperum layer

2026-12-06 JST. All strict Munster-only results in `FOOD_INPUT_AUDIT.md` and their CSVs remain intact. This document describes an additional, explicitly different botanical-input layer chosen before opening FG6 outcomes.

## Evidence and scope

The original BPR158 source names **Solanum asperum Rich.** on printedp450. The fixed WCVP candidate3031520 is Accepted at species rank with that exact authored name. Its existing pinned native-area extraction contains19 areas. Root and the independent roster reviewer re-opened the primary source, confirming original deposition in UEC/IAC and the acknowledged botanical identifier. This is evidence for the source's historical authored-name unit, not evidence of a later modern voucher redetermination.

The old FG3 `authored_plant_evidence.csv` explicitly held this taxon under `NOMENCLATURE_ONLY_NO_VOUCHER_REDETERMINATION` and `primary_model_eligible=False`. That old file and its decision are preserved. The new layer applies the same historical authored-name compatibility level used for the source-specific Piper aduncum repair in FG4. It records the reassessment as a changed input rule; it does not portray the old result as already using this taxon.

Exactly two original raw rows are repaired:

| Raw row | Reference/site | Bat | Original plant | Accepted ID in this layer |
|---|---|---|---|---|
|BPI2408|BPR158/BPA188|Carollia perspicillata|Solanum asperum|3031520|
|BPI2409|BPR158/BPA188|Sturnira tildae|Solanum asperum|3031520|

No other reference's Solanum asperum is changed. Both rows, not just the expansion-target species, receive the identical rule. Solanum grandiflorum retains its separate source-concept/proxy compatibility hold; Piper gaudichaudianum retains its author hold. Solanum rudepannum retains its original issue. All remain in original-name denominators when their references are eligible. The80% and three-native-taxa criteria are unchanged.

## Full-fold support

| Held group | S.tildae resolved original names / all original names | Accepted native taxa | Gate |
|---|---:|---:|---|
|79|17/20 =85.00%|17|Pass|
|80|17/20 =85.00%|17|Pass|
|82|12/14 =85.71%|12|Pass|
|83|17/20 =85.00%|17|Pass|
|84|5/6 =83.33%|5|Pass|
|85|17/20 =85.00%|17|Pass|

All other six focal species also retain full-fold support. Whole-reference exclusion remains in force. When84 is held, both the entire Munster reference and BPR158 are excluded, so their records cannot support their own geographic holdout.

## Source-only designs ready for fixed-protocol fitting

| Cohort | Species×fold sets | Food-set membership rows | Full resource-design rows | Held rows |
|---|---:|---:|---:|---:|
|Original six with Munster + two-row repair|66|2,428|1,830|318|
|Original six + S.tildae with the same data layer|77|2,581|2,135|371|

The expanded group membership is canopy3 and understory4. Resource comparators are reconstructed accordingly: opposing and same-guild means use equal species weights, and background is the unique accepted-taxon union. This includes changes in existing species' comparator/background resources caused by the enlarged roster; those changes must not be described as only the addition of a seventh species' score.

No CF predictors, range fractions, outcomes or performance values were read by this audit. The matrices contain only geographic identifiers and food-derived variables. Each external food set records all supporting reference IDs after the held-reference exclusion. The root fit can compare its reconstructed input matrix with these independently produced files before estimating outcomes.

Key files: `scoped_asperum_two_row_repair.csv`, `scoped_asperum_native_areas.csv`, `scoped_asperum_seven_species_support.csv`, `scoped_asperum_six_resource_design.csv`, `scoped_asperum_seven_resource_design.csv`, and the corresponding `external_food_sets.csv` files. `scoped_asperum_support_receipt.json` preserves source/audit hashes and all S.tildae support counts.

The input layer is supported by `../FG6_INPUT_RULE_REASSESSMENT.md`, `../plant_source_reassessment_receipt.json`, and `../roster_audit/PLANT_IDENTITY_REVIEW.md`. It is a transparent, exploratory source-rule reassessment motivated by the data-support audit; it is not an independent confirmatory sample.
