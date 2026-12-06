# Trait differences across phylogenetic depths — analysis fixed before new outcomes

Date: 2026-12-06 JST. This is a new, hypothesis-directed analysis of previously examined data, not an independent preregistration or an analysis of unseen observations. The published/source data and earlier project findings are already known. No depth statistic from this implementation has been computed at the time of this protocol's first commit.

## 1. Question and limits

Do observed vertical capture allocation and wing aspect ratio have greater concentrations of standardized phylogenetic contrasts at old nodes than peak echolocation frequency, on the **same species and trees**?

The two primary directional contrasts are `D_height - D_voice` and `D_wing - D_voice`. Their results cannot date changes to speciation events, establish an early burst, estimate speciation rates, prove adaptive radiation, demonstrate reproductive isolation, or identify sensory drive. No such conclusions are licensed by this test. Large distances between old species are expected under ordinary Brownian motion (BM).

Known evidence that motivated the test: old-pair vertical differences, geographical call-trait variation, and existing sister-pair coverage. These are **not** already established temporal order. The latest 39-species reconstruction retains a negative call-by-relative-vegetation association but does not establish a significant wing main effect. The earlier wording that all 11 young pairs had similar wings is not supported by its original coverage audit. The reported 83% invariance has not been traced to an unambiguous estimator and is not an input or premise here.

## 2. Inputs, roster, and observation model

Pin the eight files and upstream commit in `inputs/source_lock.json`. Reuse the existing 20 PHYLACINE draws and archived branch paths. Reconstruct/check each pruned tree against its pairwise MRCA ages; do not choose trees according to outcomes. Resolve family from exact species in existing taxonomy tables, or an unambiguous genus-to-family mapping in those tables; preserve the resolution flag. Do not use family resolution to impute morphological or diet values.

Primary cohort: capture, species matched to the trees, at least five captures per forest-condition-species row, positive reported Conenna AR and peak frequency. Exclude PedrasGrandes because its layer sampling is noncontemporaneous. Do not require vegetation or mass availability, do not substitute imputed traits, and do not mix acoustic observations with captures. Use the largest connected component of the panel-species graph, decided by number of species and lexical tie-breaking. Stop if fewer than 20 species, fewer than two families, or no finite depth variation remain. Publish omissions and coverage.

The coverage-only census is 49 species, 14 forests, 15 forest-condition panels, 173 rows, and 7,129 captures. Generalization is to this predominantly Neotropical roster, not the whole order Chiroptera.

Height is **relative upper-layer capture allocation**, not physical flight height. Estimate it without phylogenetic or morphological predictors. Row response is `log((high+0.5)/(low+0.5)) - log(effort_ratio)`, with sampling variance `1/(high+0.5)+1/(low+0.5)`. Fit a Gaussian working model with panel fixed intercepts and sum-zero species fixed effects. Add independent row heterogeneity tau-squared to the sampling variance, estimate tau-squared by REML on [0,100], include boundary zero, and stop if the upper bound is selected. Require full column rank; never use arbitrary pseudoinverse offsets across disconnected components. Save the full species-effect covariance, not just diagonal SEs. It is conditional on fitted tau-squared and the working approximation. There is no count cap, no phylogenetic shrinkage, and no treatment of the old common random-effect SD as a species SE.

Wing is natural-log AR; voice is natural-log reported peak frequency. No different call features are substituted. Report source definitions and the absence of species-level SEs. Diet is kept missing where unreported.

## 3. Primary statistic and reference model

For each internal node, calculate Felsenstein standardized independent contrasts (PIC) from actual branch lengths, not raw sister differences. Let node age/root age be a, with 0 at the present and 1 at the sampled root. For trait k, define `D_k = sum(a * PIC_k^2) / sum(PIC_k^2)`. D is a dimensionless concentration of contrast energy; the companion age in Ma is descriptive and is **not the estimated time when a trait changed**.

The zero-error trait baseline is conditional: height covariance is propagated, while AR/PF errors are initially set to zero because no SEs are supplied. Fit the full three-trait rate matrix jointly in PIC space with covariance `Sigma (Kronecker) I + blockdiag(C V_height C', C V_AR C', C V_PF C')`. Parameterize `Sigma = L L'` with a six-parameter Cholesky factor and use a Gaussian likelihood with zero contrast mean. Preserve two deterministic starting values, boundary diagnostics, and the projected likelihood gradient. No fitted cross-trait correlation is clipped or projected after estimation. Standardize each contrast column only for numerical optimization, then transform the fitted rate matrix back to its original units.

Simulate 4,999 joint multivariate BM contrast vectors per tree, retaining trait covariance and the full height-error covariance. Add the declared AR/PF error covariance in sensitivity scenarios. Seed = 20261206, with deterministic substreams by tree and scenario. The Monte Carlo p is `(1 + count(simulated difference >= observed difference))/5000`. It is a **parametric, plug-in, model-conditional test**, not an exact permutation test. The BM null does not represent all possible common evolutionary processes.

The reference tree is the smallest existing draw index (25), chosen without using traits. Give its two p-values with Holm correction. Also report effects and p-values separately for all 20 draws. A strict cross-tree conclusion uses `max(p_tree)` for each of the two comparisons, then Holm correction over those two maximum values. Do not compare the median observed statistic with a mixture of tree-specific nulls, average p-values, treat 20 trees as 20 independent observations, or interpret their range as a 95% confidence interval.

Support for the complete two-part depth ordering requires both positive contrasts and both cross-tree Holm values <= .05, plus the stated limitations from error and influence checks. Failure is insufficient support for this ordering, not evidence against all staged-radiation models.

## 4. Fixed sensitivity and support analyses

1. **Unknown trait error:** use lognormal measurement CVs 5%, 10%, 20%, first for AR alone, then PF alone, then both together; log-scale variance is `log(1+CV^2)`. These are hypothetical errors of the reported species means, not measured SEs or individual-level within-species CVs. Keep the observed traits fixed and incorporate the assumed errors in fitted rates and simulated nulls. Report if the latent BM rate reaches zero. No sensitivity result replaces the primary result.
2. **Influential nodes/clades:** remove the root contrast; analyze within-family contrasts only (nodes whose descendant tips belong to a single family); analyze Phyllostomidae alone. The first two restrict contrasts; the last prunes the common roster. Require >=10 contrasts for sensitivity inference. Also describe the largest single node contribution for each trait, without selecting another primary statistic.
3. **Observation support and allometry:** restrict to species recorded in at least two forests; separately use species with positive mass. Refit the same height estimator within each restricted cohort and require a full-rank design. On the mass-complete subset first retain unadjusted traits, then residualize all three traits on intercept and log mass by OLS. Fit the BM reference to unadjusted contrasts and apply the same fixed residualization operator to the observed and simulated tip traits, transforming both latent and measurement covariance. This avoids treating residualized contrasts as independent. These are sensitivity analyses, not causal removal of body size.
4. **Diet supplement:** on members of the same cohort with known `det_fruit`, classify `fruit_majority = det_fruit > 50`. Fit a binary symmetric Mk model independently on each tree, with uniform root prior and a second observed-tip-frequency root prior. Use rate bounds [1e-6,10] per Myr and report boundary fits. Draw 999 conditional stochastic maps/tree/prior. Report event counts, event-age distribution, and root-state uncertainty. This is a limited fruit-dominance transition analysis, **not** the timing of all dietary adaptations. Its event ages must not be ranked against continuous-trait D to declare a four-stage sequence.

All sensitivities are secondary; all outcomes, including null or opposing effects, are saved. Do not open new datasets, change the trait definitions, add favorable thresholds, or fit a sequence of alternative radiation models to rescue a preferred story.

## 5. Verification and deliverables

Before empirical depth results: independently check PIC against a covariance whitening identity, known small trees, and synthetic BM simulations; check the height normal equations and covariance against an independent linear algebra calculation; verify input hashes and graph/rank support. Preserve protocol and code freeze commits. If a bug requires changing numerical implementation, document what changed and whether outcomes had already been seen.

Output: complete species table and height covariance, tree-specific D and both tests, null summaries/draws, full sensitivity matrix, diet maps/summary, a PDF/SVG figure and caption, and a Japanese results note with a revised manuscript claim. Record software versions and input/code/output hashes. Existing successful analyses are not rerun or overwritten. Changes remain on a separate analysis branch; do not merge or submit a paper.

### Method references

- Felsenstein (1985), doi:10.1086/284325 — phylogenetic independent contrasts.
- Ives, Midford & Garland (2007), doi:10.1080/10635150701313830 — within-species variation and comparative measurement error.
- Harmon et al. (2010), doi:10.1111/j.1558-5646.2010.01025.x — the early-burst hypothesis is a distinct rate model.
- Silvestro et al. (2015), doi:10.1111/2041-210X.12337 — error can distort inferred evolutionary processes.
- Huelsenbeck, Nielsen & Bollback (2003), doi:10.1080/10635150390192780 — stochastic mapping of categorical traits.

## Pre-fit implementation amendment

After the input/protocol commit `c81d742b`, independent methods review recommended replacing separate marginal rate fits and PSD correction with the joint Gaussian likelihood above. This change was made before any empirical height fit or depth statistic was computed. The null process, two comparisons, species roster, uncertainty scenarios, and decision rule are unchanged. The restricted-cohort height fits and allometry covariance transform are made explicit here. The stochastic-mapping reference DOI is corrected. This amendment and the complete model/run code are committed before first empirical execution.
