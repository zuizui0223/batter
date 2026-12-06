# MR11 — one documented resource-covering alternative across multiple areas

2026-12-06 JST. Frozen before new multi-area ranking, joint-optimum or regret outcomes. Parent MR10 result commit 64733d15b984ba1afffdffed42273cc99fd5e01c. Question: when the focal species, external reference diet, geographic comparison set and candidate species pool are fixed, is there a single candidate that attains the local documented-resource optimum in every area? If not, what is the minimum score loss from fixing one candidate?

## 1. Scope, inputs and source denominators

Use exact B61B inputs recovered from MR10 bundle SHA256 4128164b6152d1bfe44c2f3602110675312bfd22cdc40fc62c6bbf1f4bcfd580:
- pair_area_audit.csv SHA256 bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821.
- area_summary.csv SHA256 d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3.

Verify hashes and inherited provenance. Analyze within TDWG L2 groups only, where reference diets are fixed. Do not extend MR4 two-group reference exclusions to a multi-group analysis. No successful prior analysis, model or permutation null is rerun.

For each lineage, L2 group and focal species, define the SOURCE AREAS as ALL areas in which the focal participates in at least one B61B pair with both_nonempty=true. Source cohorts include one-area cohorts. This is the frozen recorded-resource-supported geographic set, not the focal's entire distribution. There are 78 New World and 29 Old World source cohorts. Do not drop areas to rescue a common candidate pool or informative score pattern.

Primary resource domain: alternatives are the intersection of partner sets across all source areas.
Secondary wing domain: preserve exactly the same source cohorts and source areas as the resource domain, then require wing_supported=true for a partner pair in every source area. Missing wing data can leave the pool empty; retain those source cohorts and their original weight. This differs from an independently chosen wing-geography domain. Domain comparisons still change candidate pools and do not isolate morphology effects.

Preserve zero/one common-alternative cohorts, fewer-than-three-area cohorts, area-level partner counts and unsupported wing areas. Verify focal local resource counts are partner-invariant and external list sizes are area-invariant inside an L2 cohort. Within-group exact reference-ID identity is inherited from the frozen construction; compact B61B inputs provide counts rather than the full ID strings.

## 2. Fixed-pool scores, support and ties

Primary coverage K(i→j,r)=shared_local_count(i,j,r)/focal_local_count(i,r). Secondary Jaccard is shared_local_count/local_union_count. Use the same common candidate pool C in EVERY area. All local maxima, regret baselines and pairwise diagnostics must be computed inside C; never substitute a maximum over area-specific noncommon alternatives.

K endpoint top sets use integer shared counts because the focal denominator is identical across partners in an area. Jaccard top ties use scores rounded to 12 decimal places. Save actual counts, candidate scores and area maxima: a small regret does not imply high absolute coverage. Broad or well-recorded candidate diets can be favored, and recording effort/list degree are not controlled.

A source cohort is structurally rankable when it has at least 3 source areas and at least 2 common alternatives. A metric-informative cohort additionally has at least 3 areas in which candidate scores vary. Keep ALL source areas, including flat areas, in the joint-set intersection and equal-area loss calculations. Audit all-zero, flat-positive and varying areas separately. No-common-pool scores remain missing. All-flat or two-informative-area cohorts are not evidence of multi-area stability.

Partial top ties remain sets. For each cohort, store every area top set T_r and their intersection. A joint optimum exists iff intersection_r T_r is nonempty. Distinguish unchanged top sets, changing top sets with a joint optimum, no joint optimum with at least one disjoint area pair, and no joint optimum although all area pairs have intersecting top sets. The last diagnostic must use the SAME MR11 common pool; MR10 pair-specific pools are not comparable denominators.

## 3. Cost of fixing one candidate

Let m_r=max over j in C of score(r,j), and loss(r,j)=m_r-score(r,j), using all source areas with equal positive area weights.

Save candidate-level mean loss and maximum loss, and compute separately:
- minimum_mean_loss = min over j of mean over r of loss(r,j);
- minimum_worst_loss = min over j of max over r of loss(r,j).

Retain all minimizing candidates for EACH objective using 12-decimal objective ties. The two objectives can choose different candidate sets. Save the mean score and minimum/maximum score of every candidate, the mean/minimum/maximum area optimum, and the cross-objective loss ranges for minimizing sets. Do not report results from different objective-optimal candidates as a single implemented choice.

These values are in-sample lower bounds on the score cost of a fixed candidate in the observed comparison set, not a learned policy's out-of-area accuracy, observed behavioral choices or actual compensation. No leave-area-out selection, portfolio optimization, new materiality threshold or p-value is introduced.

Check that joint-optimum existence is equivalent to zero minimum_mean_loss and zero minimum_worst_loss (numerical tolerance 1e-12). All-pair intersection without a joint intersection is impossible with only 2 common candidates; use this as an invariant. Also check 0<=minimum_mean_loss<=minimum_worst_loss<=1 and mean-fixed-optimum score = mean area optimum - minimum_mean_loss.

For the secondary wing domain, retain the fixed wing-distance minimizer set in C; flag an all-tied wing-distance pool. Save overlap with the joint resource optimum and mean/worst loss for each wing-nearest candidate, without a predictive-validity or morphology-effect claim.

## 4. Weighting and prespecified sensitivities

Unit: focal species × L2 group. Repeated species, groups and areas are not independent replicates. No pooling across lineages.

Original candidate weight: equal focal species, then equal source L2 cohorts for that focal, before all support exclusions. Resource and wing original denominators are identical. Report retained original weight and retained structurally-rankable weight.

Primary analysis reweights supported cohorts to equal focal species, then equal represented L2 groups per focal. Geography-first sensitivity uses equal represented L2 group, then equal focal species inside it. Within each cohort, all source areas retain equal weight.

Prespecified subsets:
1. informative: structural support and at least 3 score-varying areas;
2. representative: informative plus at least 3 common candidates and at least 3 focal local recorded resources in EVERY source area;
3. all_areas_informative: informative and every source area score-varying;
4. common_informative: fixed intersection of K-informative and Jaccard-informative source cohorts.

Compute each subset using both weighting orders and both metrics, keeping unsupported cells missing. Do not lower thresholds when support is thin. K remains primary even if Jaccard supports more cohorts. Interpret score-definition comparisons on the common cohort subset only, preserving each cohort's complete fixed geography and common candidate pool.

## 5. Outputs, verification and inference boundaries

Save source-cohort and area support audits; alternative-by-area counts/scores; metric-specific area top sets; per-candidate multi-area scores and losses; all metric cohort records with exclusion masks, joint sets and selected weights; summary CSV/JSON; focal-species summaries; two figures as appropriate; exact inputs; code; protocol; decision; verification; independent numerical audit; reproducible archive and manifest.

Verify frozen source counts, integer/union bounds and Jaccard replay, source geography invariance between domains, fixed pools across areas, denominator/reference-size invariance, ties and objective identities, missingness, weight closure and artifact hashes. Conduct independent design/code review and numerical recalculation.

This analysis describes geography of documented native-checklist resource coverage and identity similarity. It does not establish realized local consumption, resource limitation, fitness, abundance compensation, seed dispersal equivalence, vertical use or a causal mechanism. It does not reopen any prior failed support gate. Save on analysis/macro-resource-profile-20261206; do not merge main.
