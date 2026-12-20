# Matched trait inference and actual source intake (2026-12-20)

Same frozen archive; exploratory. Matched rank cohorts require all included traits, positive values, at least three taxa per panel and exact archived phylogenetic keys. The same cohort and scale is used for its univariable and jointly fitted models. Panel contrasts and REML species, phylogenetic and forest-by-trait random slopes as in the initial audit. The shared forest-slope variance is an exploratory simplification; no family-wise confirmation or prediction test. Intervals approximate. Data already inspected. Trait coverage is very nonrandom, and a joint coefficient is not a mechanistic causal effect.

| Matched cohort | species / forests / rows | Ratio beta [95% interval] | AR | Band | Mass |
|---|---|---|---|---|---|
| four traits (all) |18/15/106|.271 [.062,.481]|.048 [-.157,.253]|-.025 [-.243,.194]|.026 [-.124,.175]|
| four, capture only |18/15/103|.306 [.095,.518]|.058 [-.147,.262]|-.011 [-.230,.208]|.032 [-.117,.181]|
| ratio+AR+mass |30/17/172|.222 [.083,.362]|.042 [-.093,.177]|not fitted|-.024 [-.131,.083]|
| ratio+AR |32/17/176|.226 [.097,.356]|.038 [-.088,.164]|not fitted|not fitted|

In same two-shape cohort, separate AR .172 [.057,.286] and ratio .250 [.148,.352]. Conditional AR shrinks, ratio remains positive; this is evidence for comparative statistical association in this cohort, not evidence that AR has no biological role or that D3/D5 directly measures aerodynamic mechanism. Four-trait cohort has only 3 acoustic rows and cannot distinguish method interaction. Do not promote acoustic bandwidth result into general effect. All results and matched correlations retained.

## Actual normalisation of prior individual studies
- Salto Morato early diet, Munster 2008 Table 2 (7 taxa × 8 categories = 56 cells); later author diet matrix Porto Supi et al. (9 taxa × 37 plant labels = 333 cells). Total 389 cells, 113 positive. Source counts, sums, native taxa, zeros, time and source locators retained. These are food-record counts/incidences, not numbers of independent individuals or ingested biomass. Early and later taxonomic granularity differs. The later layer-resolved diet analysis may share the same material; keep as linked alternate view until verified.
- Carvalho 2015 Salto Morato three-layer capture table: 75 native cells, 25 taxa. All 25 matched existing binary low vs high counts exactly; the DB omits the middle layer by design of the binary view. Restore middle count in the native layer module with source effort while keeping binary counts unchanged. This is one campaign, neither a new forest nor independent replication. Source DOI/handle and blob retained.
- El Ocote fruit addition: 19 literal taxa × 2 arms = 38 native cells, source totals 375 control and 355 treatment verified. Bait at 1.6 m, no upper-layer arm and no effort denominator. Integrate as distinct experiment module, not as vertical stratum data.
- Cistrone original paired insect/recording samples (40 insect rows, 80 acoustic rows, 20 plots) have archived source hashes and analysis result, but raw row archive not copied in this intake; next recover native measurements and check trap/recorder spatial/temporal compatibility. Do not treat multiple Cistrone analyses (C032/C179/C230) as independent.
- DSEL Germany three-colony archive is a compatible diet/availability module, not forest vertical data. The 17 rounds are repeated conditions; exact primary input is earlier ZIP. Isotope, GPS and CT measurements also remain their own native modules. Further ingestion pending.

Sources transcribed in prior branch pins:
- https://github.com/zuizui0223/batter/blob/08ef3a1925b6fa186dfe01f65a50051803119966/prospective/salto_temporal_diet_transfer/SOURCE.json
- https://github.com/zuizui0223/batter/blob/08ef3a1925b6fa186dfe01f65a50051803119966/prospective/fruit_addition_response/SOURCE.json
- https://github.com/zuizui0223/batter/blob/f4a9736e09b8a93af53d06357ad0789b2337c16c/prospective/vertical_spine/OBSERVED_RESOURCE_LAYER_COUPLING_RESULT.json
- https://github.com/zuizui0223/batter/blob/0e2cc3e0a8d6a139402907cd2c4b1b4183667c8e/prospective/vertical_prey_source_recovery/CISTRONE_DECISION.md
- https://github.com/zuizui0223/batter/blob/96df835b7360e1d7c844b6f5e1a4aca6ad969ec9/prospective/diet_selection_transfer/dsel18_wingspan/README.md

Reproduce: OPENBLAS_NUM_THREADS=1 python association_review/matched_traits.py; python association_review/integrate_sources.py. No modification of previous results or main. Transcriptions reused, not independently checked against publisher PDFs in this run.
