# Shared vertical response: held-forest and peer-calibrated decision, 2026-12-07

## Data audit
Reconstructed 575 capture species-panel rows from pinned field_inventory (592 nonmissing overall not rechecked here), v4 Madre Selva and Morro source tables. No duplicate forest/campaign/condition/species keys. All 250 checks (125 v4 capture pair rows x 2 members) agree in low/high and effort within 1e-8. Profile/canopy matched and exact binomial-name filter: 463 rows before record cutoff; 228 rows/77 species at n>=5; 29 known species in >=3 forests, 164 held rows, 11 forests, 45 distinct matched-strategy pairs. This is a reconstructed CSV subset, not a complete verification of v4 SQLite or new data. Source names used as recorded; no taxonomic invention.

## Forest-held environment-only forecast
Frozen SHARED_FOREST_SHIFT_DESIGN_20261207.md (57717c40e2fa1793c3719698bc25d1954f81ca06). Fit known-species binomial models with effort offset, equal forest training weight, capped counts and ridge, all target forest rows removed. Coordinate optimization attempt timed out before output; replaced solver with equivalent ridge-kernel IRLS, four primary/quality configurations completed, maximum stationarity residual <8.1e-8. Script shared_forest_shift.mjs, receipt shared_forest_shift.json commit 292fdf8bf982db2c7f42fdf37a64b577efba9061. Remaining one-training-forest and alternative environment penalties included in script but not executed in this turn. No post-hoc model selection.

| cutoff/quality | forests/species | static NLL | canopy | leaf centroid | p12 shared | p96 shared | canopy+p12 shared | +species p12 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
|5 all|11/29|.629739|.645164|.646339|.689049|.685059|.741762|.757745|
|10 all|11/18|.638003|.650598|.643860|.685849|.705163|.743585|.752918|
|5 screened|10/25|.650107|.661384|.672424|.721582|.708594|.773078|.789638|
|10 screened|10/12|.653547|.664752|.668625|.712319|.730975|.771779|.781640|

p12 shared is worse in 11/11 primary forests. Pair probability gap MAE static 24.41 pp vs p12 shared 24.51 pp, canopy+p12 shared 25.17 pp, species p12 24.65 pp. Species-specific p12 gives 66.8% sign score vs static 62.7%, but worse marginal prediction and gap error; not a demonstrated improvement for reversal prediction. Common terms cancel in relative log odds within a single fitted model, checked numerically; different forest folds refit species coefficients, so folds need not have identical signs. Coarse profiles may fail to represent actual sampling geometry; source and date effects not identifiable. GEDI is not assumed irrelevant.

## Target-species-blind peer diagnostic
Frozen PEER_CALIBRATED_SHIFT_DESIGN_20261207.md. Independent nested Newton static fit reproduces all four previous NLLs within 3.2e-11. Require >=3 other species in same campaign/condition; exclude ALL focal species records from calibration, use only same-forest peers for offset. Pair check excludes both focal species and applies one offset. Evaluation is peer-conditioned, not target-forest-blind. 12 settings executed, ridge 2 primary and .5/8 sensitivity. Receipt peer_calibrated_shift.json commit 80ade50e5f10506c6fbfa30590cab3fa5aa2d755.

| cutoff/quality | forests/held species/rows | static | forest peer | panel peer | panel gain | forests improved |
|---|---|---:|---:|---:|---:|---:|
|5 all|10/29/161|.627058|.623211|.619329|1.23%|7/10|
|10 all|8/18/89|.624685|.620650|.613703|1.76%|5/8|
|5 screened|9/25/123|.648887|.643561|.635427|2.07%|7/9|
|10 screened|7/12/60|.644945|.634420|.622572|3.47%|3/7|

Mean pair-gap errors increase under peer correction in all four settings; main 23.872 -> 24.116 pp. The modest common calibration gain is not general. Post-outcome score-only influence analysis (peer_shift_influence.json, 8c71c97a5181ec18756d89fde6ac87757dc68925): Madre Selva and Pinkaiti (multiple survey-condition panels) contribute .09179 and .09782 primary NLL gain. Excluding them from scoring, not refitting, remaining 8 forests static .584811 -> panel .598851 (worse); all four quality configurations reverse mean gain. This cannot isolate actual ecological shifts from observation or campaign effects. Do not use peer model as independent SDM validation.

## Decision
Do not add current GEDI shared-response or species-by-profile terms to the production 3D SDM. Retain species-specific baseline as conditional vertical allocation within supported sampled species and layers, with explicit uncertainty and no claim of unknown species or continuous height forecasting. Previous within-stand acoustic gap response has a narrower regional scope; it does not rescue the 11-forest capture failure. Strongest biological hypothesis remains stable broad relative allocation plus local shifts in observed allocation, not universal environmental flexibility or demonstrated rank reversal. Next evidence should prioritize source-matched vegetation, measured height-specific sampling effort and replicated capture plots/nights rather than additional fitting on the same coarse GEDI data. No independent forest added, no full DB rebuild or production map generated. Standalone Node commands saved, analysis functions executed in JS runtime; no separate checkout/CI execution. Main and PR104 unchanged.
