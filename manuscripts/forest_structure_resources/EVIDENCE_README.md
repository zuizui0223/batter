# Evidence ledger for the forest-structure and resources manuscript

## Current scope and fixed cutoff

This ledger is a source-linked index of the manuscript's quantitative claims and their limits. It was assembled on **2026-12-06 JST** from the **29 immutable snapshots** already listed in `sources/manifest.json`; it introduces no new fitted model, ecological test, simulation, data acquisition or field evidence. The 29 files include reports, numeric tables and copies of existing figures, not 29 independent datasets. No raw range maps are included.

The cutoff is the exact source-commit/file combination in that manifest, rather than whatever a branch may contain later. All 29 snapshot byte lengths and SHA256 digests were checked against the frozen manifest while assembling this ledger. The manifest SHA256 is `7950c00459b45e3d03e3378f6c72414a29e9d3951b917f52f4b6a2a93c92ef09`. These checks verify copied bytes and provenance, not biological validity. The ledger itself contains **35 source-linked rows**.

The source commits are:

| Evidence family | Fixed source commit |
| --- | --- |
| B58 richness/diet/resources and B60 composition extension | `27b663fd5e778f69f5cac87511215fcebe20dc92` |
| Old World resources | `1ea484c11a74eb0560907f908984bd516badf154` |
| Bounded-response guild sensitivity FG5 | `02a5729f1afbf2169326434b01077c6fede06c05` |
| 39-species capture association and database replay | `d53b6c7ee6295f1c3d7302c89a2f96a09bf9443f` |
| Shared-species trait-depth comparison | `5041180b7b51e889a0b3743dbd8b9568d2b5f036` |
| Shot-level aggregation studies | `62a2e197a9dd289e46f9c9af88ebf89541c96ced` |

For voice, the package at `d53b6c7e` preserves the archived association whose result file names original source commit `f97d8e07`, together with the later same-data database replay. Those layers of provenance must not be collapsed into independent biological replications. **No newer acoustic outcome run is scored or admitted as validation at this cutoff.** The copied result explicitly records `acoustic_outcome_validation_completed=false`; the copied database-replay report states that no acoustic outcome model was run in that replay. Any subsequently completed acoustic analysis would require a separately identified source update before it could change this manuscript.

## Reading and citing the CSV

`EVIDENCE_LEDGER.csv` uses stable IDs E01–E13, with suffixes for exact subclaims. `local_source_file` is relative to this manuscript directory; `source_commit` plus `source_path` identifies the original immutable repository object. Each row points to its primary numeric or narrative source; accompanying decision reports retain the design and interpretation. Full source URLs, Git blob IDs, byte counts and SHA256 digests remain in `sources/manifest.json`.

The `estimate` column retains the precision actually available in the frozen source. Some narrative reports supply rounded values; no unreported digits, uncertainty limits or subgroup coefficients were invented. The CSV is a claim ledger, not a tidy dataset of commensurate effect sizes: different rows contain slopes, loss differences, normalized-depth differences or accounting shares. They must not be pooled as a meta-analysis.

| ID | Manuscript role | Decision to preserve |
| --- | --- | --- |
| E01 | Total mapped richness versus FHD | Primary positive association and predictive-transfer criteria not supported |
| E02 | Conditional mean reported plant diet | Positive exploratory composition association on its restricted support |
| E03 | Additive trophic partition | Opposing signed contributions, not separately significant diet-group slopes |
| E04 | New World resource prediction | Predictive increment with no robust strict food-identity null support |
| E05 | Old World resource prediction | Exploratory cross-lineage recurrence, including variable20 sensitivity and small positive FHD increments |
| E06 | Food beyond shared background | Descriptive fixed12 composition improvement; broad-transfer support stop remains |
| E07 | Attribution of E06 | Same known gain partitioned by genus and congeneric allocation, with adverse genera retained |
| E08 | 39-species voice by relative foliage | Adjusted capture association; calculation replay is not field validation |
| E09 | Trait-depth supplement | No stable height-and-wing-before-voice order across trees; conditional positive sensitivities retained |
| E10/E10b | Aggregation measurement caution | Consistent measurement differences; separate biological tests stopped or failed their own criteria |
| E11 | FG5 limit | Understory mean improvement persists, but model/range stability and consistent guild ordering are not established |
| E12 | Functional-strategy breadth | Original conditional breadth hypothesis not supported |
| E13 | Wing-Q caveat | Conditional gain depends on baseline and does not justify a generally improved FD model |

`PRIMARY_NOT_SUPPORTED` and related statuses mean the specified affirmative claim failed its fixed decision criteria; they do not establish a true zero effect. `SUPPORT_STOP` means that a frozen support criterion was not met; the analysis-specific consequence must be retained. EXT8's primary biological model was not fitted, whereas B60D/E calculated descriptive endpoints from archived forecasts but retained the support stop for a broad transfer claim. `DESCRIPTIVE_*` labels identify summaries or accounting of saved predictions without new inferential tests. `COMPUTATIONAL_REPRODUCTION` concerns agreement of calculations and supplies no new environmental or biological observations.

## Dependence, follow-ups and the unit of evidence

B58B was a distinct frozen richness/breadth analysis in a programme with prior related results; it is not a claim that the entire research programme was independently preregistered. B58E is explicitly a post-outcome decomposition of the same mapped response and environment. Its conditional diet association cannot rescue the failed total-richness or functional-breadth endpoints. E02 and E03 use different estimands and support: the former is a known-species mean diet fraction, whereas the latter partitions the total-richness slope using one common response SD.

B58H and B59C use different bat lineages and independently compiled diet sources, with whole-held-region reference exclusions. Their range maps, environment pipeline and model framework are shared. They support a repeated predictive pattern, **not new independent field validation**, a directly estimated lineage difference, causal resource limitation or feeding-height inference. In both comparisons the baseline already includes forest predictors; the question is the increment from documented-food geography and FHD, not whether food replaces forest structure as a whole. Retain the small positive Old World FHD increments and the failure of strict identity nulls alongside the favorable resource increments.

**B60D, B60E and B60F describe one evidence chain, not three replications.** B60D re-expresses archived B58H forecasts using fixed projection and normalized-composition endpoints. B60E partitions the already-known B60D composition gain. B60F is its saved synthesis. The 72.0428% conditional-profile share is part of the 6.7957% composition-error reduction; it is not another 72% accuracy improvement or variance explained. Artibeus and Carollia contribute positively while Glossophaga and Sturnira contribute negatively. Six informative geographic groups remain below the unchanged eight-group broad-transfer threshold, irrespective of positive means. The shared-food union contains focal food, and phylogenetic information, list sizes, source references and geographical coverage are not independently randomized.

The 39-species capture study and 49-species trait-depth study overlap in their source observations but use different rosters and estimands. The database replay reconstructed fixed inputs and refitted two previously specified capture models; it did not add an independent forest, species observation or acoustic outcome dataset. Twenty-one capture sensitivities and twenty phylogenetic trees are not independent biological replications. The trait-depth protocol was fixed before its new statistic was computed but after related results were known, so it is not an independently unseen-data preregistration. Do not infer an evolutionary rate or a sequence of adaptive radiation from the age concentration statistic D.

EXT8 and EXT9 provide new environmental sampling locations for measurement comparisons. Their bat responses still use mapped/compiled biological information, and EXT9 locations were selected for trait availability. Environmental measurement replication does not establish that the corrected metrics improve biological prediction: EXT8 primary wing FD stopped for support, and EXT9's fitted held-prediction increment was negative. The aggregate-minus-shot entropy contrast C−A also contains height-normalization differences; only normalized-profile B−A is the exact Jensen gap. Relative low-PAVD bands are not direct flight corridors. FG5 is a post-FG4 model-sensitivity study on the same six species and overlapping geographic frames, not a new independent guild experiment.

## Uncertainty and scale rules

1. B58 intervals are spatial block-bootstrap intervals; the later decomposition intervals are pointwise post-outcome summaries. A positive mean does not imply every regional slope is positive.
2. Held-group counts and leave-one-group ranges describe geographic consistency or influence. **Deletion ranges are not confidence intervals.** No new confidence interval or significance test is supplied for the resource or composition prediction gains.
3. The voice interval is a conditional normal-Wald approximation. Whole-trait permutations do not preserve phylogenetic trait signal and are not a frequency-only conditional null. The response is upper/lower capture odds after effort correction; the vegetation variable is relative foliage allocation between 15–25 m and 0–10 m. Neither variable separates an upper decrease from a lower increase, net avoidance from habitat use, or attenuation from other processes.
4. Trait-depth ranges across trees are sensitivity ranges, not confidence intervals. The main joint-BM comparison propagates the full capture-effect covariance but assumes zero AR/PF mean-measurement error because empirical SEs are unavailable. Wing-only error scenarios yield conditional positive results and must remain visible; those assumptions cannot be chosen to override the primary result. Binary dietary mapping is conditional on the fitted rate, tree and state definition and is not a directly comparable fourth D axis.
5. Additive trophic contributions and signed error attributions can cancel or exceed the net gain. They are not causal fractions, ecological variance explained, species-removal effects or shares of independent positive evidence.

## Historical statements excluded or corrected

The frozen trait-depth report, `sources/trait_depth_results.md`, records the audit below. These statements are not promoted into quantitative manuscript evidence.

| Historical wording | Correct treatment |
| --- | --- |
| “83% of species height is constant across forests” | The corresponding denominator, estimator and output were not traced in the audit. Do not use 83% as a conserved fraction, heritability or invariant height proportion. |
| “All 11 young pairs have similar wings” | The source audit found zero pairs exceeding a preselected dissimilarity threshold in one 11-pair support set. It did not classify all 11 pairs as similar. |
| “Calls evolve 2.06 times faster” | 2.062954 is a ratio of geographic community-weighted-mean residual variance to a permutation expectation, not evolutionary tempo. |
| “Wings determine position and calls determine response” | The reconstructed 39-species wing main effect has bundle-permutation p=.1616; the call-by-relative-foliage interaction has p=.0196. A clean two-way division of roles is unestablished. |
| “A sixty-year rule fails because bats perceive space differently” | FHD's applicability is a framing question. Bird-versus-bat sensory mechanisms, causal acoustic attenuation and perception-specific niche creation were not directly compared. |
| “Height and wings diverged early, then calls drove final speciation” | The shared49-species primary comparisons do not yield a stable cross-tree order; neither D nor the call-capture interaction identifies reproductive isolation, speciation or sensory drive. |

No new independent field evidence is added by this manuscript assembly. Positive food-geography prediction, trophic composition, measurement differences and a capture association remain separate findings with their own response scales and uncertainties.

## Snapshot index

The complete file-level receipts, including figure copies, are in `sources/manifest.json`. Text and numerical sources used to assess claims are listed here for navigation.

| Local snapshot | Source commit | Original source path |
| --- | --- | --- |
| sources/macro_b58b.md | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/STAGE_B58B_RESULT_DECISION.md` |
| sources/macro_b58e.md | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/STAGE_B58E_RESULT_DECISION.md` |
| sources/macro_b58h.md | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/STAGE_B58H_STRICT_RESOURCE_STRUCTURE_RESULT_DECISION.md` |
| sources/macro_b58_protocol.md | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/STAGE_B58_FOLIAGE_DIVERSITY_RICHNESS_PROTOCOL.md` |
| sources/macro_b60d.md | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/STAGE_B60D_SHARED_FOOD_CONDITIONAL_TRANSFER_RESULT_DECISION.md` |
| sources/macro_b60e.md | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/STAGE_B60E_GENUS_COMPOSITION_ATTRIBUTION_RESULT_DECISION.md` |
| sources/macro_b60f_result.json | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/b60f_resource_prediction_synthesis_result.json` |
| sources/macro_b60f_contrasts.csv | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/b60f_resource_prediction_fixed_contrasts.csv` |
| sources/macro_b60f_group_contrasts.csv | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/b60f_resource_prediction_group_contrasts.csv` |
| sources/macro_b60f_composition_attribution.csv | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/b60f_resource_prediction_composition_attribution.csv` |
| sources/macro_b60f_genus_attribution.csv | `27b663fd5e778f69f5cac87511215fcebe20dc92` | `prospective/macro_layered_sdm/b60f_resource_prediction_genus_attribution.csv` |
| sources/old_world_b59c.md | `1ea484c11a74eb0560907f908984bd516badf154` | `prospective/macro_layered_sdm/STAGE_B59C_OLD_WORLD_STRICT_RESULT_DECISION.md` |
| sources/guild_fg5.md | `02a5729f1afbf2169326434b01077c6fede06c05` | `prospective/macro_layered_sdm/FG5_BOUNDED_RESPONSE_DECISION.md` |
| sources/voice_result.json | `d53b6c7ee6295f1c3d7302c89a2f96a09bf9443f` | `prospective/voice_vegetation_validation/standalone_call_vegetation/result.json` |
| sources/voice_plotting_data.csv | `d53b6c7ee6295f1c3d7302c89a2f96a09bf9443f` | `prospective/voice_vegetation_validation/standalone_call_vegetation/plotting_data.csv` |
| sources/voice_manuscript.md | `d53b6c7ee6295f1c3d7302c89a2f96a09bf9443f` | `prospective/voice_vegetation_validation/standalone_call_vegetation/MANUSCRIPT_EN.md` |
| sources/voice_database_replay.md | `d53b6c7ee6295f1c3d7302c89a2f96a09bf9443f` | `prospective/voice_vegetation_validation/database_replay/README_JA.md` |
| sources/trait_depth_results.md | `5041180b7b51e889a0b3743dbd8b9568d2b5f036` | `prospective/trait_divergence_depth/RESULTS_JA.md` |
| sources/trait_depth_summary.csv | `5041180b7b51e889a0b3743dbd8b9568d2b5f036` | `prospective/trait_divergence_depth/outputs/summary_tests.csv` |
| sources/aggregation_ext8.md | `62a2e197a9dd289e46f9c9af88ebf89541c96ced` | `prospective/macro_layered_sdm/STAGE_B59_EXT8_SHOT_STRUCTURE_MACRO_DECISION.md` |
| sources/aggregation_ext8.json | `62a2e197a9dd289e46f9c9af88ebf89541c96ced` | `prospective/macro_layered_sdm/STAGE_B59_EXT8_SHOT_STRUCTURE_MACRO_RESULT.json` |
| sources/aggregation_ext9.md | `62a2e197a9dd289e46f9c9af88ebf89541c96ced` | `prospective/macro_layered_sdm/STAGE_B59_EXT9_AVAILABILITY_MATCHED_DECISION.md` |
| sources/aggregation_ext9.json | `62a2e197a9dd289e46f9c9af88ebf89541c96ced` | `prospective/macro_layered_sdm/STAGE_B59_EXT9_AVAILABILITY_MATCHED_RESULT.json` |
