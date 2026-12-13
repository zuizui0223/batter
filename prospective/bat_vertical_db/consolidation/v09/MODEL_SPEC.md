# BatVerticalDB v0.9: developmental cohort and model specification

Date: 2026-12-14 JST. Status: **design and cohort preparation only; no model fitted in this version**.

This document defines a reproducible next analysis on previously exposed observations. It is an internal specification written before any new fit under this version, not an external preregistration or an independent validation. Existing restrictions on ecological interpretation, unmatched forest structure, publication admission, and operational SDM promotion remain in force. Inclusion in a developmental cohort does not change the source database's `primary_eligible` flags.

## 1. Biological question and estimand

**Do recurring differences in recorded upper-versus-lower bat captures correspond to wing and call traits, and does coarse forest structure improve prediction of those differences in another landscape?**

The response concerns recorded captures at the two sampled strata, conditional on their total and the reported effort ratio. It is not detection-corrected vertical use, individual abundance, occupancy, a continuous flight-height distribution, or a three-dimensional species distribution. Observational effort and the sampled height definitions remain part of the observation process. The traits and landscape covariates do not remove stratum-dependent detectability or placement bias.

Capture and acoustic channels stay separate. Acoustic counts have different record units and detection processes; the JDF-plus-GEDI acoustic subset has only two landscapes and is not a second fit of the proposed forest-interaction model.

## 2. Input snapshot and source identity

The input is the corrected v0.8 internal database from [Actions run 49095075621](https://github.com/zuizui0223/batter/actions/runs/49095075621), artifact `16668371304`, produced from executable commit `7523da522bebc72594ce444d970f3843fc6a3f25`.

- Original downloaded archive: `BatVerticalDB_v08_corrected_internal.zip`.
- Archive SHA-256: `65b036f2d5a86474a49378c9cf5945f72af3e51fc987706b7cace9b5a21a88e0`.
- Database: `BatVerticalDB_v0.8_internal.sqlite`.
- Original observation identity: `pair_id`, `campaign_id`, `landscape_id`, `condition`, `method`, `layer`, `taxon_original`, and `taxon_key`.
- Trait values retain their source and source-field identity. JDF values are not averaged with alternative functional or Conenna values.
- The exact source paths and blob hashes are in the [pinned v0.8 source manifest](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/prospective/bat_vertical_db/consolidation/v08/sources.json). The [v0.8 builder](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/prospective/bat_vertical_db/consolidation/v08/build.py) records their linkage and taxonomy parsing.

The new cohort is a derived view. It must not rewrite original counts, replace archived taxon identifiers, merge synonyms, manufacture missing effort, or add overlapping native observations to the binary totals. The [v0.7 representation policy](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/prospective/bat_vertical_db/consolidation/v07/README.md) and [v0.8 linkage limits](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/prospective/bat_vertical_db/consolidation/v08/README.md) continue to apply.

## 3. Main developmental cohort

The proposed common capture cohort contains **99 lower/upper paired comparisons, 29 archive taxon keys, and 9 landscapes**, after the rules below. These are design-support counts, not independently validated biological species or independent experimental replicates. The executable roster and its checksum are authoritative if a discrepancy is discovered; any change requires an explicit amendment, not an unnoticed change of denominator.

1. Use capture observations with exactly one observed lower and one observed upper cell per pair. The pair must agree in campaign, condition, method, and archive taxon key. Counts must be finite, nonnegative integers, with total at least 5. A zero at one sampled stratum is retained; an unobserved cell is never converted to zero.
2. Require a nonempty binomial archive key, excluding qualified, genus-only, or unresolved labels. Preserve accepted-name matches, synonym candidates, and historical string collisions as separate audit fields; none authorizes automatic rekeying or concept certification.
3. Require a positive and internally consistent upper/lower effort ratio. Nominal, scheduled, reconstructed, and reported effort remain distinguishable. An absolute square-metre-hour measure is not required for the conditional response, but an absolute-effort/ratio contradiction must be flagged.
4. Require the complete JDF feature vector, node-age phylogenetic support, and the archived GEDI foliage centroid. Exclude the source problems listed below. Do not use a field-derived guild that already encodes vertical stratum as a predictor of stratum.
5. Require at least two eligible taxon keys in the same landscape × campaign × condition panel. This removes Caparu's singleton from the 100-pair feature-complete candidate set. Do not replace this rule with a post hoc five-species threshold.

### Source dispositions

The source-level evidence is retained in the [pinned field-source ledger](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/manuscripts/forest_structure_resources/FIELD_SOURCE_LEDGER_v1.0.2.csv), together with the [v0.6 effort amendment and original-source intake](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/prospective/bat_vertical_db/consolidation/v06/build.py).

| Source | Core disposition | Reason and retained alternative |
|---|---|---|
| PedrasGrandes capture | Exclude | Lower and upper strata were surveyed in different years; stratum is confounded with year. Preserve descriptive observations. |
| Tolima capture | Exclude from effort-adjusted modeling | Effort ratio is unverified; do not assign a ratio of one. |
| Pinkaiti capture | Exclude | Archived cell/printed-margin discrepancy and reconstructed rounded effort; inclusion can only be a separately labeled source-quality sensitivity. |
| Catuaba capture | Exclude | Upper/lower effort alternatives 0.625 and 0.25; any later inclusion must run the paired effort alternatives explicitly. |
| Greensboro acoustic | Exclude from a vertical contrast | Horizontal position and habitat differ as well as height. |
| Makiling and RioDoce capture | Retain a placement-risk flag when otherwise eligible | Elevated sampling and gap placement differ; retain a source-exclusion sensitivity. Makiling does not enter the JDF/GEDI main cohort. |
| Madre Selva campaigns | Preserve distinct panels; one landscape | The 2004 and 2012 campaigns and the 2012 habitat conditions are not separate landscape replicates. |

The response uses archived capture-event counts. For sources with separately documented recaptures or author-excluded recaptures, retain a first-capture count and its provenance as a separate field. Subtract recaptures only where the original source supports that arithmetic, without changing the archival response. Unknown recapture status is not equivalent to zero recaptures. The model does not assume that recorded events are independent animals.

## 4. Conditional count model

For paired comparison i, let U_i and L_i be the upper and lower recorded captures, N_i = U_i + L_i, and r_i = E_upper,i / E_lower,i.

The proposed observation model is:

`U_i | N_i ~ BetaBinomial(N_i, p_i, kappa)`

`logit(p_i) = log(r_i) + alpha + b_landscape[i] + a_phylo[taxon[i]] + a_iid[taxon[i]] + T_i beta + gamma F_i + delta D5_i F_i`

Only terms belonging to the selected nested model are included. The beta-binomial allows extra-binomial dispersion of recorded proportions; it does not identify or repair capture dependence, individual reuse, or detection bias. No pseudo-count is added to the likelihood. If descriptive log rate ratios use a continuity correction, that statistic must be labeled separately and must not silently replace the count model.

The main hierarchy uses **one landscape random intercept**. Most landscapes have only one panel; only Madre Selva contributes multiple campaigns/conditions. Therefore, the main specification does not attempt to estimate unrestricted, separate landscape and panel variance components from these data. Panel dependence is retained in identifiers, landscape-level holdouts, forest-equal scoring, and one-campaign-at-a-time sensitivity. A panel random effect is a later sensitivity only, with explicit partial pooling and prior support; its variance cannot be presented as independently resolved by this design.

The species terms are:

`a_phylo ~ MVN(0, sigma_phylo^2 K)`

`a_iid ~ MVN(0, sigma_species^2 I)`

The core roster is complete for the 20-tree node-age archive, not for the smaller precomputed BM covariance file. In particular, `anoura_geoffroyi` and `artibeus_jamaicensis` lack membership in that smaller covariance roster. The 29-key analysis therefore requires an explicitly validated covariance construction from the matched node-age archive, with the tree-specific normalization, matrix index, and posterior-tree aggregation recorded. Reproduce the archived construction before fitting and check finite values, symmetry, unit diagonal, and positive semidefiniteness. Do not fill absent species with zero correlations, silently swap matrices, or infer a covariance from taxon ordering.

## 5. Predictors and M0–M4 comparisons

The fixed trait vector is calculated from source-specific JDF values:

- `log_FL = log(FL)`;
- `log_LD3FL = log(LD3 / FL)`;
- `log_LD5FL = log(LD5 / FL)`;
- `log_AR = log(AR)`;
- `log_PF = log(PF)`.

`F` is the archived GEDI foliage centroid in metres, standardized within each training set over unique landscapes. `D5` is standardized `log_LD5FL`. Digit ratios remain digit proportions; they are not substituted for measured aspect ratio or wing loading.

| Model | Terms beyond the fixed effort offset | Prespecified comparison |
|---|---|---|
| M0 | Global intercept and landscape random intercept | Observation baseline |
| M1 | M0 + phylogenetic and IID species effects | Recurring taxon differences |
| M2 | M1 + all five standardized trait terms | Trait information beyond residual species structure |
| M3 | M2 + standardized GEDI foliage centroid | Added coarse landscape information |
| M4 | M3 + `log_LD5FL × foliage_centroid` | One proposed trait-by-landscape interaction |

All five models must use the same 99-row cohort, retained evaluation rows, and folds. A broader 120-row trait cohort is an additional design, not a denominator that can be used to claim improvement over the 99-row forest comparison. All five main effects remain in M4: do not remove constituent terms when adding the interaction.

With only 29 taxon keys, the five traits, their correlation, and two species covariance components can be weakly distinguished. The five traits also share measurements through FL. Before fitting, report their unique-taxon correlation matrix, design rank, and condition diagnostics; retain the planned terms and regularization instead of selecting them from the outcome. Collinearity limits mechanistic interpretation of individual coefficients even if prediction is stable.

The following weakly informative starting priors are a developmental proposal to be checked with prior predictive simulation before the first fit: `alpha ~ Normal(0, 2)`, standardized main effects `~ Normal(0, 1)`, interaction `~ Normal(0, 0.5)`, and random-effect standard deviations `~ HalfNormal(0, 1)`. A transparent overdispersion parameterization is `rho = 1/(kappa+1)`, with proposed `rho ~ Beta(1, 4)`. Record the final parameterization and any prior amendment before fitting the observed response. Use the same priors for corresponding terms in all nested models. Do not interpret the phylogenetic/IID variance decomposition as well identified merely because sampling converges.

Landscape fixed intercepts would absorb a landscape-constant GEDI main effect; species fixed intercepts would absorb species-level trait main effects. The proposed hierarchy avoids those exact algebraic confoundings, but relies on explicit pooling assumptions. The GEDI effect remains a coarse, temporally unmatched landscape association. The source describes 12-km profiles from 2019–2023, whereas the bat surveys span other periods and sample different height intervals. No local forest mechanism follows from M3 or M4 alone.

## 6. Diet alternative and planned sensitivities

The diet comparison uses a separate **91-pair, 24-key, 9-landscape** common cohort after the same-panel rule. It combines the JDF traits with the complete functional-source diet composition; it does not require the much smaller intersection of every functional trait source. Compare diet alternatives only on this 91-row roster, refitting their shared baseline there.

Define one prespecified plant-diet fraction:

`plant_fraction = (det_fruit + det_nect + det_seed + det_plantother) / 100`.

This is a source-coded dietary allocation contrast between plant-derived diet and the remaining categories. It is not locally measured resource availability, assimilated biomass, or a claim that all nonplant categories are ecologically equivalent. Verify that all ten diet values are finite, in 0–100, and sum to 100. Standardize the fraction on unique training taxa. Compare addition of this single contrast to the trait baseline on identical rows; do not enter all ten percentages with an intercept or select categories by their association with the response.

Planned sensitivity rosters must be produced before fitting and retain all exclusion reasons:

1. Minimum total at least 10; minimum at least 2 digit-source vouchers; exact accepted-spelling match; and exclusion of historical-name collision flags. These are distinct variants, not a search for the best result.
2. Source quality: exclude flagged placement/nominal-effort sources where the remaining data satisfy the frozen fold floors; consider one Madre Selva campaign at a time. Catuaba/Pinkaiti inclusion variants require their explicit limitations and must not replace the core cohort.
3. Count definition: source-reported event counts versus documented first-capture counts where available, with changed coverage reported. Never infer missing first-capture values.
4. Zero/positive diagnostic: retain genuine sampled zero cells in the main count model, and separately report whether conclusions are driven by one-stratum-only detections. A positive-both-strata subset is selected on the response and is a diagnostic, not a replacement primary cohort or independent validation.

Threshold and source sensitivities are evaluated once under their stated definitions. Do not lower a support floor or change an exclusion because a desired comparison fails.

## 7. Frozen cross-validation and scoring

The base spatial holdout is an entire landscape, including all of its campaigns and conditions. Each focal test panel must contain at least **2 eligible taxon keys**. Three manifests are required:

| Scheme | Training exclusion | Test target |
|---|---|---|
| Leave landscape | All rows from the held-out landscape | Each eligible panel in that landscape; report seen and unseen taxon keys separately |
| Strict landscape + species | All held-out-landscape rows, plus every occurrence elsewhere of every taxon key in the entire focal test panel | That entire focal panel |
| Strict landscape + genus | All held-out-landscape rows, plus every occurrence elsewhere of every genus in the entire focal test panel | That entire focal panel |

Do not remove only one taxon or one dyad from training and label that result a strict panel holdout. Preserve the archived taxon key as the model identifier, and record the literal genus grouping used for each split. Any taxonomic grouping amendment must precede the fit and must not merge observation records automatically.

After all fold-specific exclusions, require at least **5 training landscapes, 8 training taxon keys, and 5 training genera**. These floors are fixed for v0.9; no relaxation is permitted to retain an otherwise failed fold. Record exact train/test IDs and each failed reason in the fold manifest. A fold passing cardinality floors is not thereby guaranteed to identify every coefficient or support a causal interpretation.

Traits are scaled using unique training taxa, not rows weighted by the frequency of observation. Forest covariates are scaled using unique training landscapes. Any transformation, composition reduction, or numerical regularization derived from data must be estimated on training predictors only. A feature with no variation in a training fold must be reported explicitly; do not use the held-out set to restore its variance.

Every model comparison uses identical folds and scored rows. Unknown landscape effects are integrated over their fitted population distribution; a held-out landscape intercept cannot be estimated from its test counts. Species predictions distinguish known and unseen taxa. A phylogenetic prediction for an unseen taxon requires a valid indexed train/test covariance block; it does not use that taxon's test response.

The principal uncertainty/scoring unit is the landscape. Calculate row-level predictive quantities, aggregate within each panel, aggregate panels within the same landscape, and then give each landscape equal weight. Retain predictive log scores with their exact count-distribution definition and a transparent calibration/error diagnostic for recorded upper proportions. Multiple campaigns do not give one landscape multiple independent votes. Pairwise species comparisons, if additionally reported, are dependent summaries and cannot supply independent-sample p-values.

These are retrospective, outcome-exposed cross-validation exercises. No fold is a newly acquired independent holdout, and no aggregate score can be described as prospective validation.

## 8. Gates before any subsequent fit

The present version stops after cohort construction and design manifests. A future developmental fit may proceed only after the following concrete conditions are recorded:

1. Reproducible cohort readback: input checksum, exact row identities, integer-count and effort checks, non-additive source representations, common-model rows, sensitivity rows, and complete exclusion reasons match the builder outputs.
2. Valid predictor and phylogenetic inputs: source-specific feature values and units, archive-key alignment, validated 29-key covariance, documented transformations, collinearity diagnostics, and no outcome-derived guild leakage.
3. Frozen evaluation support: every fold has explicit train/test membership and passes or fails the unchanged 5-landscape/8-key/5-genus and 2-test-key floors. Failed folds remain visible, including dominant-source failures; success counts are not inflated by omitting them.
4. Prior and computational support: final priors and model parameterization are recorded before fitting; prior predictive checks are completed; subsequent fits must report convergence, effective sample information, numerical pathologies, posterior predictive adequacy, and sensitivity of weak variance components. Computational success alone does not pass an ecological interpretation gate.

A subsequent fit remains developmental unless the upstream source/taxonomic admission and ecological interpretation requirements are separately resolved. Ecological promotion of a forest mechanism requires evidence beyond temporally unmatched, coarse landscape context. Operational or 3D-SDM promotion requires its own independent evaluation and target definition. No new source admission, causal effect, or operational performance is established by this specification.

## 9. Concrete outputs required next

The v0.9 package should include the core and alternative cohort rows; a complete row-level admission/reason table; panel and repeated-taxon support; the source-specific feature table and exact phylogenetic index; common-model roster hashes; sensitivity roster hashes; and the three fold manifests with failed-fold reasons. The preparation receipt must explicitly say `model_fitted: false` and `new_independent_holdout: 0`.

The next executable analysis step is the covariance/feature/prior validation required by Section 8, followed only then by the frozen developmental comparison. The source database, original taxonomy candidates, current main manuscript, and operational SDM remain unchanged by this design package.
