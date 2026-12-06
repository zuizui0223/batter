# B59 EXT8 decision — shot-derived regional structure database

Date: 2026-12-06 (JST). Outcome-blind frozen plan: 9bee2b62f23c0a81b6e9547c0c99e3c5d69102eb.
Acquisition: 47632937235. Verified audit and analysis: 47633940804 (success). Artifact 15980634077, SHA256 ac004a0da349bab7554aa719a6aca5919f50c21697894618cc531cf0ac3dfcce. Exact log summary: STAGE_B59_EXT8_SHOT_STRUCTURE_MACRO_RESULT.json (8a9d39a3d11f5275004d66fd01eeb7fe83e0be26).

## Environmental result (new locations; EXT7 excluded)
180 selected mapped parent cells, 360 native sampling windows. 3,863,288 returned records; 2,578,027 accepted and globally unique shots across 357 measured windows; 3 windows below support; 177 complete two-window parents. All six regions pass the prespecified environmental support gate. Direct independent profile integral replay maximum error 4.440892098500626e-16.

| Region | Complete parents | Relative FHD: aggregate minus shot-first | Relative low-band: shot-first minus aggregate |
| --- | ---: | ---: | ---: |
| Europe | 30 | 0.029468 | 0.086085 |
| North America | 30 | 0.021508 | 0.044147 |
| East Asia | 29 | 0.021259 | 0.053911 |
| South America | 28 | 0.022151 | 0.041076 |
| Africa | 30 | 0.025549 | 0.069534 |
| Australasia | 30 | 0.020670 | 0.053923 |

Equal-region mean paired differences +0.023434 and +0.058113, respectively. Entropy difference positive in 176/177 parents; low-band difference positive in 158/177. All regional means positive for both. This replicates the environmental measurement issue on disjoint new mapped parent cells; South America now also positive at the regional-mean level (EXT7 South America three-cell result retained). Relative entropy B-A is the JSD identity on normalized profiles; the reported aggregate C-A additionally depends on height normalization. Low-band is a relative PAVD metric, not physical open flight space. Two windows are a sample, not full 96 km cell census. No vegetation-cover threshold imposed because source units were not resolved; acquisition height/quality conditions and support recorded.

## Biological results
Wing functional diversity (mapped richness n>=5 measured taxa and coverage>=25%) admitted sample counts Europe 30, North America 25, East Asia 16, South America 26, Africa 22, Australasia 16. Only Europe, North America, South America meet the frozen joint support (>=24 of 30 selected parents, >=6 blocks, >=20 parents); need >=4 regions. Primary, min50, equal-subcell and coverage50 arms STOP before outcome-model fitting. This is a sampling/trait-coverage stop, not a negative ecological effect. Australasia also has only 73 eligible baseline parents, below 100 training rows before withholding. Do not lower the gate to rescue the test.

Africa secondary (pure-invertebrate species, mapped AfroBaT open-hawking minus gleaning): 24 sampled parents, 20 blocks, 24 held predictions, 100% retention. Equal-block held loss baseline 0.780706; baseline+intercept 0.726992; baseline+intercept+three new metrics 0.744476; primary incremental gain for this secondary contrast = -0.017484 (2.4% greater loss versus intercept-only). Not a positive structure increment. Average correction coefficients FHD -0.172655, JSD -0.085157, low band +0.001463; these are descriptive standardized fold coefficients, not causal effects or direct measures of feeding/flight. All prior negative results remain. Pair partitions are descriptive mapped FD only.

## Technical audit
Europe shard 0 initially failed before querying (source connection timeout); only this shard rerun, all successful acquisition data retained. The retry artifact creation time was later although its numeric ID was smaller, so the first scoring workflow selected an old failed receipt; additionally independent audit reused a receipt-map variable name. Fixed selection by creation timestamp and pinned exact retry ID 15980213939, and fixed variable shadowing; reran audit/score from saved acquisition artifacts, not GEDI queries. No effect-selection or threshold changes. Final verified run success.

## Next admissible design
Coverage-limited design rather than further ungated regression: freeze an independent-of-response *availability-matched* extension from unused original parent cells with >=5 measured wing taxa, coverage>=25%, two valid native candidate windows, and enough baseline rows to hold out spatial blocks. Select by the existing deterministic block-balanced hash scheme, not Q, slopes, or EXT8 residuals. Keep original sample as the environmental validation cohort. Exclude regions with structurally inadequate baseline support rather than changing the training gate; do not present an extension as a new independent biological dataset because maps/traits are shared. No vertical FD/occupancy inference. Main branch unchanged.
