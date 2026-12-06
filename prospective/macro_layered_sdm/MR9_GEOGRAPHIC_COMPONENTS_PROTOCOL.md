# MR9 — sources of geographic differences in matched wing and resource disparity

2026-12-06 JST. Frozen before new component outcomes. Parent MR8 result commit: 44a827e5812860c0a9e6d0fa8809dbb6e4ca4462. Main question: how do regional mean pair distances change through (i) recorded resource context for shared species pairs, (ii) relative mapped co-range weights among those pairs, and (iii) nonshared pair membership, food eligibility and changes in the common opportunity mass? This is an exact descriptive decomposition, not a causal attribution, a new SDM, or a reopened inference gate. It decomposes raw mean distances separately, not MR8 percentile-rank gaps.

## 1. Frozen inputs

Reuse the exact MR8 bundle, SHA256 b640b5a12d0ea309856faafa6a147dd6c4629ce0202edfa0c957e9e9363cc535. All member bytes and required input hashes must be verified. Required members and SHA256:

- outputs/pair_area_audit.csv: bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821.
- outputs/matched_pair_area.csv: d049b5cf0a153860b426af4d071f5cc76f7497742a4e37dd04ab4dedf8117666.
- outputs/area_summary.csv: d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3.
- outputs/fixed_list_contrast_audit.csv: b4f2d7eae36878d1ad0aba4c2957307c306c35e9403312ef1ecf88431f7126a8.
- inputs/mr4.zip: 8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb.

A compact reproducibility input folder may contain these exact member bytes with their basenames and an explicit provenance manifest. No new species, trait imputation, diet links, geometry joins or prior model/null fits. Wings remain the fixed two-axis standardized-log RMS distance. Resource distance remains 1 minus documented regional Jaccard, undefined when either food list is empty.

## 2. Primary domain: within the same broad reference-exclusion group

For each lineage separately, enumerate all unordered pairs of MR8 matched TDWG L3 areas within the same L2 group. Therefore the underlying external diet lists and source exclusion are constant. Verify that full-list counts/overlap and species-pair wing distance are invariant within pair x L2. All candidate area pairs remain in the audit.

Support-only audit before scoring: New World 50 candidate area pairs, all with common matched pairs; Old World 57 candidates, 4 with no common pair. Common-pair counts are often small in Old World. Do not lower the frozen source support standards or replace no-common comparisons with zeros.

For area A or B let S_A,S_B be its original MR8 matched species-pair rosters and p_A,p_B be original co_parent_count weights normalized within that area. Original mean distance D_A=sum(p_A*d_A), and likewise B. For common pair set C=S_A intersect S_B:

- alpha_A=sum_C(p_A), alpha_B=sum_C(p_B); alpha_bar=(alpha_A+alpha_B)/2.
- q_A=p_A/alpha_A and q_B=p_B/alpha_B on C, each summing to1.
- M_A=sum_C(q_A*d_A), M_B=sum_C(q_B*d_B).

Use the mass-aware symmetric decomposition for each metric:

context = alpha_bar * sum_C[(q_A+q_B)/2 * (d_B-d_A)]

weight = alpha_bar * sum_C[(d_A+d_B)/2 * (q_B-q_A)]

composition = (D_B-D_A) - alpha_bar*(M_B-M_A).

Then context+weight+composition = D_B-D_A exactly. Independently replay composition as (E_B-E_A)+((M_A+M_B)/2)*(alpha_B-alpha_A), where E_A/B are the original-weight contributions of noncommon pairs. Composition includes noncommon membership/food eligibility AND changed common opportunity mass; it is not pure species turnover. The shared-pair component is scaled by its average original mass, not expanded to100% of the assemblage.

For wings, context must equal0 by construction. If both rosters are identical, composition must equal0. When conditional weights are identical, weight must equal0. Swap A/B and require all signed components to reverse. Add a constant to both endpoint distances and require component invariance. Keep metric units separate.

If C is empty, save the original D values and difference but leave all decomposition components undefined. If C has one pair, decomposition is defined but weight is structurally0; flag this explicitly. Save alpha_A/B, common pair/species counts, original/shared co-parent counts and n_eff at both endpoints. n_eff is a weight-concentration index, not independent sample size.

## 3. Membership audit, weights and bounded interpretation

For each matched pair absent from the other endpoint's matched roster, consult the full frozen candidate audit:
(a) opposite candidate absent: no common mapped range cell under the frozen source criteria;
(b) opposite candidate exists but either local documented food list is empty: food-eligibility loss;
(c) any unexplained wing-support change or otherwise inconsistent state: stop with an error.
These are recorded opportunities, not actual local extinctions or dietary switching. Repeated endpoint rows are not unique losses.

Candidate comparison weights give equal L2 groups, then equal candidate area pairs within each group. Retain these for coverage. Primary component summaries reweight the evaluable set to equal represented L2 groups and equal evaluable area pairs; report its original candidate-weight retention separately. Preserve the exact candidate/evaluable/sensitivity weights in output. Equal area-pair weighting without L2 balancing is a labeled sensitivity.

For each metric, report mean absolute context, weight, composition and observed regional difference; the fraction of total absolute component magnitude occupied by each component is only an accounting magnitude, not explained variance or a share of a causal effect. Report cancellation as1 - weighted_mean(abs(total difference))/weighted_mean(sum(abs(components))) where the denominator is positive. Also save row-wise cancellation. Distinguish a unique largest absolute component, tied largest components and all-zero cases; do not infer mechanism dominance.

Representativeness sensitivity is fixed at >=5 common pairs, >=4 common bats and alpha_A>=0.5, alpha_B>=0.5. Reweight this subset by equal represented L2 group then area pair, report original coverage and number of groups; empty means NO_SUPPORTED_SENSITIVITY, never relax thresholds. Report the subset with identical pair rosters and weights separately as a controlled descriptive check. Support-only counts for this last subset: New World4 area pairs in2 groups, Old World11 area pairs (all one-pair rosters). It does not establish broad replication.

## 4. Separate archived-window cross-group supplement

Reuse all archived MR4 cross-L2 candidate comparison rows in MR8. Verify their keys, co1/co2, flags and J1/J2 against the pinned MR4 archive, including common-list identity/counts where eligible. Use the MR8 retained endpoint/list/both-food mask without expanding it.

For each lineage x broad-group-pair x L3-area-pair, use the exact same retained species pairs at both endpoints and normalize the ORIGINAL MR4 co1/co2 weights over those pairs. Compute context and weight by the symmetric two-factor formulas above with alpha_bar=1. Their sum equals the difference of common-pair regional means. No full-MR8 composition is estimated. Wings remain fixed per pair. Save area pairs with no retained pair as unsupported candidates.

This supplement uses joint target-group exclusions AND the older MR4 geographic window and weights. It is not a decomposition of the full B61B/MR8 map. Report separately. Before outcomes, retained support is New World291 area pairs /15 group pairs /28 unique bat pairs, Old World30 area pairs /2 group pairs /4 bat pairs.

Candidate coverage weights give equal original broad-group pairs then original area pairs. Evaluable summaries reweight to equal represented broad-group pairs then retained area pairs. Report >=5 common pairs / >=4 bats as a fixed descriptive support sensitivity; no common-mass threshold applies because its entire estimand is the shared roster. Empty subsets remain empty.

## 5. Output and verification

Save all candidate/support/contrast rows, component summaries by group and lineage, unshared-pair reasons, result JSON, figures, frozen inputs, executable code, requirements, decision and verification records. Preserve every unsupported and zero-valued case. No p-values, regressions, permutation nulls, standard errors or independent-sample claims.

Meaningful checks include frozen hashes, archived MR8 mean replay, MR4 source/mask replay, weight closure, three-component and alternative-formula closure, swap antisymmetry, distance-origin invariance, the fixed-wing zero context, equal-roster zero composition, equal-weight zero weight, source-list invariance and all attrition accounting. Independently check calculations and inspect the resulting figure.

This advances the geographic interpretation of trait versus recorded-resource disparity. It cannot infer measured food functional equivalence, observed feeding, competition, causal resource filtering, or vertical niche use. All earlier support decisions remain unchanged; save on the existing analysis branch without merging main.
