# MR12 — local candidate-pool restriction and fixed-candidate resource loss

2026-12-06 JST. Frozen before new area-specific maxima, restriction-gap or full-local joint-optimum outcomes. Parent MR11 result commit 02cc8400d994e0f9d42994d241844f4bc6debd83.

## 1. Question, inputs and inherited comparisons

MR11 described a single best candidate conditional on the candidate pool common to every source area in a focal-species × TDWG L2 cohort. MR12 asks how much documented-resource score is lost when the original area-specific candidate pools are restricted to that common pool, and then one candidate is fixed inside it.

Reuse the exact MR11 source cohorts, source areas, candidate pools, masks, original weights and all four subsets × two analysis-weight orders. Do not rerun MR11 or earlier models/nulls, replace its old outputs, drop a source area, or promote a formerly noninformative K cohort because a newly expanded pool varies. The source denominator is 78 New World and 29 Old World cohorts in each of the resource and wing domains; both domains retain identical resource-defined geography.

Inputs recovered and hash-verified from MR11 bundle SHA256 d8abb7b9b45e9ea179d245d0d9ef571778901f9aac2bc035a0f667c50b21ca8a:
- pair_area_audit.csv SHA256 bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821.
- area_summary.csv SHA256 d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3.
- mr11_cohort_support.csv SHA256 e33ad9e297bac4b1f6ecaa792726bbe87776904f430ecca6f8585a09b20cb302.
- mr11_area_support.csv SHA256 e0540cd0536fc06f801f3761538f01485de2f6915da44543b97358608045099d.
- mr11_metric_cohorts.csv SHA256 341563f10080f987f55391ff32ee3285b0fb4e227080ad984bbaaec56737c1ea.
- mr11_metric_area_scores.csv SHA256 7d2604b228fa42e740509fb7794d59b2419465db360704e0ed2fb1159d9675f1.
- mr11_candidate_metrics.csv SHA256 4c1f7997aff171cbaff6e36fe848cc10841285b7da5e9ad7eea3788c42eed3a0.
- mr11_summary.csv SHA256 37d5452d20837f88f4ae6be04bf1c45dc10f38f266fb3bd800a6e1ff134a7d82.
- mr11_alternative_area_scores.csv SHA256 cd82fc2b6954fe14e74c6c4513086fb1b334b2adb15d975131e6b2921836a35e.
Retain the provenance and exact input bytes. The parent summary, cohort, area and candidate scores are read directly, not refitted.

## 2. Candidate sets, scores and missingness

For a fixed cohort and source area r, A_r contains all originally eligible partner species in the frozen pair-area table: both_nonempty=true, and wing_supported=true additionally in the wing domain. Source geography remains the full resource-defined MR11 set even if a wing A_r is empty. C is the inherited common partner set and must equal intersection_r A_r.

Primary score K is shared local recorded food count divided by focal local recorded food count. Secondary Jaccard is shared count divided by local union count. For K, new area-specific top sets use integer shared counts; for J, use the same 12-decimal tie convention as MR11. Preserve tied maximizers as sets. Full local means all eligible partners in the frozen A_r, not all species present in nature or an unconstrained species pool.

Use original source resource scores for A_r. Check that every saved MR11 common-candidate area record is present with identical integer counts and numerically equal scores. Verify focal count invariance across expanded partners and fixed reference sizes within an L2 cohort. Exact reference food-ID identity remains inherited from B61B construction; compact inputs expose sizes and local counts.

Keep every source cohort and source area in audits:
- If C is empty, a single common candidate is infeasible. Restriction, fixing and total losses are undefined (NA), not zero or one.
- If any A_r is empty, that area's maximum and the complete-cohort mean of area maxima are NA. Do not reweight over the remaining areas.
- C with one candidate permits algebraic scores, but it remains outside MR11's primary rankable/informative support.
- No score-based changes to the inherited subsets or weights are allowed.

Audit the candidate IDs/area incidences outside C. For partners in the union of A_r but absent in some source area, retain the frozen-input eligibility reason: no original candidate pair row, absent local resource support, or missing wing support, as applicable. These are data/opportunity eligibility labels, not proof of ecological absence or a causal distribution mechanism.

## 3. Exact additive decomposition of mean score loss

Let mA_r=max score over A_r, and mC_r be the saved MR11 maximum over C. Let F* be the saved MR11 best fixed-candidate mean score. All source areas have equal positive weights within a cohort.

Compute:
P = mean_r(mA_r - mC_r): loss from restricting area-specific candidate pools to the common pool.
I = saved MR11 minimum_mean_loss = mean_r(mC_r) - F*: loss from fixing one candidate within the common pool.
T = mean_r(mA_r) - F* = P + I: total loss of the best fixed common candidate relative to each area's original local optimum.

Report mA, mC and F* as actual scores alongside P, I and T. Small losses do not establish high coverage. These are deterministic in-sample score differences and optimality bounds, not observed choices, resource delivery, fitness or compensation.

The change in benchmark is candidate-independent, so the mean-loss minimizing candidate SET and F* remain exactly those saved by MR11. Inherit the saved set instead of selecting anew after floating-point rounding. For every common candidate, save its inherited mean score, old mean loss and new mean total loss; verify its new mean loss equals old mean loss + P. Save the pointwise identity mA_r-score_rj=(mA_r-mC_r)+(mC_r-score_rj). Do not apply the additive decomposition to maxima or minimax objectives. No new minimax analysis, materiality threshold, learned selection policy or portfolio optimization is added.

## 4. Joint-optimum transitions and summaries

For each area, save the full-local top set over A_r and its overlap with C. Save the intersection of full-local top sets across ALL source areas only when every A_r is nonempty. For each nonempty common-pool cohort, distinguish:
1. a joint optimum under both common and original local pools;
2. a joint optimum only after restricting the pools to C;
3. no joint optimum even within C.

These are descriptive set relationships, not causal transition probabilities. Full-local joint existence cannot occur without a saved MR11 joint optimum. Within old-joint cohorts, loss of full-local joint optimality is equivalent to P>1e-12. For complete nonempty-C cohorts, full-local joint existence is equivalent to T=0 within numerical tolerance.

The PRIMARY summary matrix is exactly the inherited 64 MR11 cells: domain × lineage × metric × subset × weighting. Subsets are informative, representative, all_areas_informative and common_informative; weights are focal_first and geography_first. Use saved per-cohort analysis weights without recomputing them. Preserve all parent counts and retained source/rankable masses. Within-cohort area weights stay 1/n_source_areas.

For each cell report weighted mA, mC, F*, P, I, T; weighted proportions of the three joint states; common-joint and full-local-joint proportions; weight with positive P; mean fraction of areas with positive restriction gaps; and support/partner-count context. If reporting P's share of total loss, use weighted P divided by weighted T, undefined when the denominator is zero; do not average unstable per-cohort ratios.

If reporting the fraction of old-joint mass losing full-local joint optimality, use inherited weighted lost mass divided by inherited old-joint mass. Do not re-equalize focal species on the selected old-joint cases. Do not pool lineages or interpret cross-domain differences as wing effects. Compare score definitions only on common_informative support and do not interpret K and J loss units as identical.

## 5. Verification, artifacts and boundaries

Verify all input hashes; all214 source cohorts and762 source cohort-area rows; original A_r/C identities; the4,134 full alternative-area rows and3,021 inherited common rows; missingness; source scores; unchanged minimizing mean-choice sets; local/cohort/weighted mean identities; nonnegativity; fixed weights; joint relationships; and parent-summary equality for every inherited quantity. Conduct independent numerical recomputation and code/semantic review. Preserve zero and unsupported results.

Save full source/support and exclusion audits, full alternative-area scores, common-candidate pointwise decomposition, area maxima/top sets/gaps, cohort decomposition and joint states, candidate mean-loss records, all64 summaries, per-focal summaries, figures, code, frozen protocol, decision, verification, independent audit, exact inputs and a hash-verified archive.

The eligibility restriction combines frozen geographic/opportunity and recorded-resource support, with an extra measured-wing requirement in the secondary domain. Do not call P a pure distribution effect. The analysis does not demonstrate actual resource substitution, compensation, causal coexistence, vertical niche use or out-of-area predictive validity. No earlier failed support gate is reopened. Save on analysis/macro-resource-profile-20261206; do not merge main.
