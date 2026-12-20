# BatVerticalDB macro-synthesis reset (2026-12-20 JST)

## Purpose
Treat the manuscript as a primary-data synthesis of harmonised published observations, not a competition among prediction methods. Keep three separate columns: observed association and uncertainty, heterogeneity/generalisation, and prospective predictive utility. The third is reserved primarily for the final 3D SDM. Do not overwrite former verdicts. Reanalysis is exploratory (outcomes already seen); changing the gate is not a new confirmation.

## Executed initial association audit
Frozen v13 design ZIP SHA256 41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2; 729 input rows. Exact available tree names, 20 reconciled phylogenies, v42 ratio, functional bandwidth/AR/mass (AR falls back to archive AR). Valid paired counts, effort ratio >0, no absolute-effort conflict, >=5 records. Trait-specific samples; >=3 species per panel; ties use average ranks. Orthogonal panel contrasts remove panel intercepts; REML Gaussian rank regression uses independent species and phylogenetic species effects and forest-specific random slope. Effects per SD of log trait (within analysis, species equal scaling); approximate t intervals with forest count minus one df; no adjustment for the already explored tests, no causal interpretation. Forest-slope variance can be at boundary. Mean covariance primary; separate 20-tree sensitivity not replication.

| Trait / sample | beta | approximate 95% CI | species / forests |
|---|---:|---|---|
| D3/D5 all | .191 | .093,.289 | 47/18 |
| D3/D5 capture | .176 | .063,.289 | 46/17 |
| Band all | -.107 | -.231,.016 | 50/22 |
| Band capture | -.080 | -.242,.082 | 28/16 |
| Band acoustic | -.172 | -.327,-.017 | 27/8 |
| AR all | .082 | -.009,.172 | 62/23 |
| AR capture | .164 | .051,.277 | 40/17 |
| AR acoustic | .012 | -.187,.210 | 29/8 |
| Mass all | .035 | -.052,.122 | 94/26 |

These are rank units, not the old pooled Spearman rho. Separate univariable cohorts cannot establish trait-specific incremental effects or method interaction. Rank uncertainty due to finite counts, shared campaigns, archive zero status, capture/detection geometry, measurement error and diet dependence are incompletely modelled. Capture/acoustic estimates are not a formal contrast, and source-native bandwidth is not validated as a perfectly comparable measure across call protocols. Do not claim AR or bandwidth universally significant; no evidence of a mass trend is not equivalence. The previously reported v43 adjusted D3/D5 association is complementary, not independent.

Diet gap: use Bray-Curtis diet distance (10 supplied diet components) and absolute effort-corrected upper-use gap, not the earlier correlation-excess estimand. Panel contrasts, additive species and phylogenetic species-pair incidence covariance, repeated unordered pair effect and forest slope. All: 1,869 comparisons (1,027 distinct pairs), 87 species, 25 forests; +.0113 [-.0229,.0456] fraction gap per SD diet distance. Capture: +.0111 [-.0232,.0454]. >=10 records: +.0309 [-.0252,.0871]. Direction positive, but uncertain; not evidence of no food resource effect. Species-specific diet composition is not local resource height. Shared counts across dyads induce dependence not fully captured by additive covariance.

Reproduce (repository root): OPENBLAS_NUM_THREADS=1 python association_review/review.py ; OPENBLAS_NUM_THREADS=2 python association_review/diet_gap.py. Python 3 + numpy, pandas, scipy. This is an exploratory audit, not the final model.

## Ledger revision
Do not collapse 227 earlier candidates, 24 DB delta rows, 175 reported rows or lexical result counts into independent effects. The 175-row user-reported summary has not been reconciled to a source TSV. The 2026-12-13 pinned census has 431 refs; new snapshot is 441 refs, 437 unique tips, 10 new refs and 3 changed existing tips. No deleted refs. The delta index is filename screening of changed tip trees, including inherited files; not completed scientific adjudication. Keep original IDs and legacy verdicts. All outcome candidates, including negative ones, remain.

## Database construction and analysis workflow
1. Source registry: DOI/archive URL, dataset/version/hash, licence/access, sampling campaign, forest/site/coordinates, dates, methods, strata definition, unit, denominator type, original table/row, extraction method, taxon concept, transformations, uncertainty and exclusion reason. Papers and datasets are not interchangeable; aliases and repeated publications/campaigns deduplicate.
2. Native long tables: retain raw layer count/effort, first vs total captures, recordings vs individuals, explicit vs unknown zeros; store original layers/heights and effort separately. Separate modules for trait specimen (individual, sex, measurements/source), species diet occurrence or quantitative diet (food taxon/site/date/denominator), local vertical resource (height/time), GEDI footprint profiles, GPS trajectory, manipulative experiments, horizontal occurrences. Never replace a missing denominator or local resource observation with a species mean. Map names with recorded confidence. Observational, experimental and model-derived evidence stay distinguishable.
3. Generate harmonised analytic views by estimand and admissibility: rank, effort-corrected upper use, pair gap, repeated within-species shift, functional composition; source-campaign dependence; deduplicate pooled/disaggregated overlapping records rather than sum them. Use IPD-model when compatible, otherwise study-level effect size + sampling variance + covariance or clustered multilevel meta-analysis. One underlying campaign used repeatedly does not become independent evidence. Nonharmonisable experiments can enter a separate mechanistic evidence module, not a pooled coefficient.
4. Inference: freeze eligible effect families and include all tested main hypotheses, including nulls. Report effect size, uncertainty, heterogeneity, study/forest/species coverage, source/taxon sensitivity, and measurement limitation. Use a phylogenetic mixed model with count likelihood and effort offset where defensible, overdispersion/measurement sensitivity; analyse capture and acoustic observation processes separately or estimate formal method interaction, use comparable matched cohort. Earlier exploratory findings cannot be made confirmatory post hoc. Multiple comparison handling defined per question family, not ad hoc rescue. Meaningful absence requires a justified equivalence margin. Causal mechanisms require direct observation or suitable experiments.
5. 3D SDM last: estimate horizontal suitability and conditional vertical allocation, plus local composition without equating suitability with abundance. Use untouched or grouped held-out data, frozen model and benchmark, calibration, uncertainty and functional endpoints. Report relative usage, not absolute altitude or biomass unless supported.

## Priority queue
- A rank conservation, trait association: primary study/campaign records, phylogenetic hierarchical count model, common trait cohort, observation-method interaction and source exclusions.
- B pair gap/stability and temporal variation: pair dependency, non-overlapping campaigns, count noise/effort; retain v28 near/far gap, v45/v46 continuous stability, earlier rank recurrence and true nulls.
- C forest structure/resources: harmonise GEDI, dated diet and simultaneous layer resource data only where compatible; distinguish species dietary affinity vs site/time consumption vs resource availability. Flight experiment and GPS as separate mechanisms/individual module, not independent forest rank validation.
- D functional configuration: fixed roster vs composition vs within-species allocation; separately estimate centroid, dispersion, overlap, functional diversity and observation support.
- E final layered SDM prediction: existing 12/20 held-forest experiments are predictive evidence, not filters for A-D.

Next: reconcile exact 175-row ledger against source-pinned 227/24, adjudicate all changed branches and older corpus by estimand, and populate the source/campaign registry before expanding results. No new positive count reported from the incomplete review.
