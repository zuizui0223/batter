# FG6 design review: source update first, roster expansion only if supported

2026-12-06 JST. Input-only design review after completed FG5. This reviewer did not fit models, tune methods, read new species' mapped responses, or modify FG4/FG5 files. FG4/FG5 outcomes are already known, so the next analysis remains exploratory even if its own specification is frozen before new calculations.

## 1. Recommended next calculation

Keep FG5's bounded fractional-logit model and ask whether the documented food-source update changes the canopy/understory predictive comparison. Separate this from any change in the species roster.

| Arm | Species | Food input | Role |
|---|---|---|---|
| A | Frozen FG5 six | Frozen FG4 food sets | Saved FG5 fractional-logit reference; no refit |
| B | Same six | All newly admitted, source-audited observations added under the original exclusions | Primary matched-cohort food-source sensitivity |
| C, only if the input gate passes | All eligible original and additional candidates | Same updated ledger as B | Expanded-cohort analysis, reported separately |

The essential comparison is A→B. It changes the food evidence while keeping species, environment, geography, folds, loss and penalty fixed. It does not isolate a single biological mechanism: own, opposing and background food predictors can all change when the ledger changes. Report each predictor change explicitly.

If C is feasible, calculate two summaries from the same C predictions: C over its complete cohort and C restricted to the original six. B→C restricted to six measures the effect of changed comparator/background pools. C restricted to six→C complete describes roster-composition change. No extra fit is required for these subset summaries. Do not attribute a simple B→C complete difference entirely to newly added species.

If no extra species clears the source gate, finish B and report that the macro comparison remains six species. Do not drop a difficult fold, round a resolution rate up, borrow a congener's label, or relax the old gate to manufacture an expansion.

## 2. Admission rules before new scoring

Preserve the original thresholds: every admitted species must have at least three accepted food taxa with native-area support and at least 80% of unique eligible original plant names resolved in every geographically eligible fold. Each guild needs at least three species and two genera. Use one common species set across both geographic frames. These are data-support gates, not evidence for a biological effect; the resolution percentage is not diet completeness.

Retain all actual positive named feeding observations in the resolution denominator, including unresolved names. An unselected authored name has no accepted plant ID or admitted native-range vector, but is not erased from the denominator. A source cell with zero observations, such as the erroneous NeoFrugivory Sturnira-tildae/Rubus link, is not a positive feeding observation and is excluded with its documentary correction preserved.

Preserve all existing unsafe-reference exclusions, classification-source exclusions, held-region whole-reference exclusions and source-scoped bat-concept holds. Canonicalize new references by the primary study, rather than counting a database import or an alternate citation string as another independent source. A reference with any held-region site is removed for both training and held resource construction. Exclude the reference as a whole, not just its row from the held region.

The candidate roster must come from published, species-level labels with an auditable operational taxon match. All18 Delaval CF/UF labels were retained in FG4's source roster. The two unusual printed UF labels must not now be excluded solely because they seem ecologically surprising: retain the published labels with their flags unless a concrete taxon/source conflict triggers a uniformly stated input rule. An ecological-provenance caveat applying to all Delaval labels must not be selectively imposed on only those two species. Do not transfer old French Guianan Artibeus jamaicensis to A. planirostris or another modern concept without a documented source-level bridge.

Additional accepted food taxa need native-area extraction from the same frozen WCVP snapshot and exact identifier audit. Apply no geography-based homonym choice. Keep the native-only definition unchanged. Munster's positive A. lituratus–Rubus rosifolius feeding observation is retained even though the fixed snapshot treats Brazilian Rubus occurrences as introduced; that is a limitation of the native-checklist proxy, not a reason to delete the observation or treat the proxy as measured local food availability.

Freeze the final ledger, unresolved-name denominator table, source-to-region mapping, taxon-concept ledger, candidate support rectangle, accepted roster and all food sets before scoring. Report exclusions as well as admissions. If a targeted nomenclatural investigation is needed, examine all preidentified unresolved candidates uniformly and finish it before new outcomes; do not choose which identity to resolve using model performance.

## 3. Current input-only assessment

Existing reviewed intake supports Munster2011 Table2 as one new primary study from Salto Morato, Paraná, Brazil, broad group84. It has51 positive named bat–plant links across7 bats and11 plant names. Ten plant names are author-resolved; the seven P. gaudichaudianum links remain unresolved under the prior audit. Other NeoFrugivory direct-primary candidates are candidates, not automatically analysis-ready observations. The 1,752 explicitly NeoBat-derived rows and secondary-compilation rows must not be presented as new independent evidence.

Because the new verified study is entirely in84, adding it cannot change food support in a held84 fold. New taxa cannot be admitted on that study alone.

The food auditor's preliminary source-only calculation reports that Sturnira tildae reaches11 resolved names among14 eligible names in held82, or78.57%, and therefore still fails the80% gate. Other folds reach80% or83.3%. The unresolved held82 names are the new P. gaudichaudianum and existing Solanum asperum/S. grandiflorum. These preliminary support numbers were supplied by the food auditor; this design reviewer did not independently recompute them. The final support ledger, rather than this preliminary note, should govern admission.

The roster auditor identifies S. tildae as the clearest potential extension: an explicit understory label with an exact mapped taxon key would add a third understory genus. It would expand a six-species/four-genus panel to seven species/five genera if all support gates pass. It would not create a within-genus canopy–understory comparison. No validated opposite-guild congener has been identified, so genus–guild confounding remains even in that expanded panel.

## 4. Fixed statistical comparison

Carry forward FG5's CF13, seven predictor sets, fraction response including0/1, training-only scaling and constant-column rule, unpenalized intercept, mean fractional-logit loss, and fixed slope penalty0.05. Retain the audited Newton implementation, its documented rounding-scale guard and all numerical certificate thresholds. No penalty search, link comparison or new foliage thresholds are needed to answer this source-coverage question.

Use the same25-area core and30-area broad frames, identical held groups and existing area/parent counts. Maintain equal area→species→fold weighting. Keep the response units and old source-qualified species keys unchanged. Existing saved responses can be reused; open a newly admitted species' response only after the final cohort/specification is fixed. Do not imply complete outcome blindness: FG5's six species and their results are already known.

Primary within-guild gain remains `MSE(opposing)−MSE(own)`, with relative gain calculated from the aggregated comparator MSE. For A→B report both the change in this primary gain and the change in each underlying own/opposing MSE; a change in the contrast alone does not establish better absolute prediction. Also report primary gain by fold, number of positive folds and the range of leave-one-fold means. Retain the separately signed canopy-minus-understory contrast.

Use the already declared descriptive consistency conditions without changing the threshold in light of FG5: positive mean, at least two-thirds positive folds and all leave-one-fold means positive in both frames. A new food-input arm can meet or fail this condition, but it cannot retrospectively turn FG5's failed both-bounded-treatment flag into a success. Do not call a single fixed-model FG6 result robust across methods.

Keep the original secondary contrasts and fractional cross-entropy subordinate to primary MSE. Upper-half foliage remains a proxy axis, not a measurement of actual fruit heights or foraging heights. No naive area/species p-values, guild-label permutations, evolutionary replication claims, or causal guild effect follows from this design.

If an added species produces an all-zero/all-one training response, preserve FG5's finite-intercept gate and report the failure explicitly. Do not delete its fold or introduce a better-scoring fallback. The matched-six B arm can still be completed if independently supported, while C is reported as not estimable under the frozen specification.

## 5. Minimal implementation and handoff

1. Complete and hash the input-only support audit; choose B alone or B plus C using those gates.
2. Commit a concrete FG6 specification and immutable inputs before scoring.
3. Reuse saved FG5 predictions for A. For any exactly unchanged model/design in B, reuse the prior result or prove the equality as an implementation check; do not repeatedly refit old analyses merely to regenerate a baseline.
4. Fit the changed input arms once, save every prediction and diagnostic, and independently reconstruct all scores and accepted food sets.
5. Report source sensitivity and roster limits alongside FG5, preserving negative results. Stop after answering this comparison; further method searches are outside FG6.

Reviewed local sources: `fg4_work/FG4_EXPANDED_GUILD_MACRO_PROTOCOL.md`, `fg4_work/FG4_EXPANDED_GUILD_MACRO_DECISION.md`, `fg5_work/FG5_BOUNDED_RESPONSE_PROTOCOL.md`, `fg4_work/neofrugivory_audit/README.md`, `fg4_work/munster2011/README.md`, `fg4_work/munster2011_wcvp/README.md`, and `fg4_work/guild_sources/DELAVAL2005_GUILD_DEFINITION_AUDIT.md`. No new external biological sources were added by this review.
