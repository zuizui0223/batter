# DSEL6: method review before category decomposition

Status: mathematical and design review completed before the new diagnostic specification was committed. No DSEL6 code or category-level numerical output was read. No category decomposition or new numerical summary was computed. Only the draft protocol, saved DSEL5 table schemas and the draft input inventory were inspected.

The saved DSEL5 result commit is `8b5d39e7b61980b9ffbced548cd8015c5bb239f9`. This diagnostic is explicitly post hoc because the DSEL5 aggregate reversal is already known.

## Verdict and required clarifications

The proposed squared-residual component, gain direction, overlap identity and shared top-eight ranking are mathematically sound. The draft already protects the main ecological interpretation and preserves the complete category universe.

Two implementation-sensitive definitions should be explicit before freezing:

1. For a species or colony summary, normalize the saved global target weights within that group. A weighted sum using the unchanged global weights would yield that group's contribution to the grand mean, not its mean loss/gain. With group A, use `w_i(A) = w_i / sum_{j in A} w_j` for contexts in A. The overall species-balanced summary uses the saved weights as supplied because they sum to one.
2. Compute positive/negative budgets from the already aggregated category gains and before forming the display-only Other row: `P_A = sum_k max(G_Ak,0)` and `N_A = sum_k max(-G_Ak,0)`. Then net gain is `P_A-N_A`, and absolute gain is `P_A+N_A`. Do not substitute averages of context-level positive/negative parts; positive-part formation and averaging do not commute.

For each zero budget, the corresponding shares must remain undefined. The arithmetic identity tolerance must not be silently broadened or converted into an outcome-based exclusion threshold.

## Mathematical accounting

For normalized nonnegative observed and predicted compositions,

`L_ik(m) = 0.5 * (sqrt(d_ik)-sqrt(p_imk))^2`.

Summing over the entire category universe yields the saved squared Hellinger loss. This requires the saved complete vectors; missing category rows must not be silently converted into zero or renormalized. Zero-valued observed components themselves are valid and must remain present.

For comparator B,

`g_ik(B) = L_ik(B) - L_ik(MATCHED)`

`= sqrt(d_ik) * (sqrt(p_i,MATCHED,k)-sqrt(p_i,B,k)) + 0.5*(p_i,B,k-p_i,MATCHED,k)`.

The first term is the alternative overlap allocation. The second term sums to zero across categories because both model probabilities sum to one. Consequently both allocations recover the same total gain while allocating it differently across categories. When observed mass is zero, overlap gain is zero while the squared-residual allocation can still penalize unequal predicted mass. This is a valid feature of the chosen accounting, not evidence about a causal prey effect.

### Special symmetry of the two-species SWAPPED comparison

The MATCHED and SWAPPED predictors exchange the same two species-conditioned probability vectors. Therefore, under the fixed equal weighting of the two species, the term `0.5*(p_B-p_MATCHED)` cancels **for each category** in the overall MATCHED-versus-SWAPPED summary. Its squared-residual and overlap allocations must coincide there by construction. They need not coincide within a species or colony, and this category-wise cancellation does not generally hold for the POOL comparison or the unequal-species-mass equal-colony aggregate.

Agreement in this symmetric overall SWAPPED case is an algebraic consequence, not another robustness result or independent validation.

## Aggregation and display safeguards

First compute losses and gains at the original target-context/category level, then apply the fixed date → colony → species hierarchy. Hellinger loss of a mean composition is not mean Hellinger loss. In the smaller-extract setting, use its already saved colony-date response; do not calculate individual-extract losses and average them as a replacement.

The final shared figure ranking is

`S_k = (abs(G_auritus,k) + abs(G_austriacus,k)) / 2`,

using the species means for primary MATCHED versus POOL. Sort this score descending, with lexical category keys for ties. It is neither a mean of ranks nor the absolute value of the species-balanced net gain. This choice exposes categories whose contributions reverse between species rather than hiding them through cancellation.

For the separate per-species/comparator top-ten tables, rank the absolute species-specific mean gain, using the fixed primary allocation and deterministic lexical ties. Keep the complete tables authoritative. Ranks are descriptions of an outcome-exposed dataset, not variable-selection criteria or evidence of inferential significance.

For the ninth figure row, sum omitted category **contributions**. Do not first combine their observed and predicted probabilities and then recompute a Hellinger component: such coarsening generally changes the loss. Its signed Other gain may hide substantial favorable and unfavorable contributions; all-category positive/negative budgets must be calculated before that grouping. Observed or predicted composition columns may separately sum omitted mass, but their collapsed probabilities must not be used to redefine the loss contribution.

## Source/target compositions and unseen categories

The primary descriptive source composition is an arithmetic mean of saved normalized source contexts, with equal rounds and equal source colonies within each species. The corresponding target mean uses equal dates and equal target colonies within each species. These are distinct from the saved Hellinger-centroid predictions and must remain separately labelled. Any overall descriptive target composition must declare whether species-balanced or equal-colony weights are used.

A category absent from all selected source training contexts has the same smoothing-only probability in MATCHED, SWAPPED and POOL. Thus its gain in the two learned-model contrasts is zero, even if its absolute loss is appreciable. Distinguish this condition from absence from the full German taxonomy dictionary. U is not one of these learned models and does not generally have that same probability.

The nine saved settings have different response support or taxonomy in some cases. Keep their exact category dictionaries and target weights. Order-level and coarsened-category ranks are not the same units as primary family ranks. The 22-context smaller-extract view cannot be interpreted as a pure sample-unit effect by comparing its mean directly with the full 75-context primary mean. An already aligned comparison must use the archived matched 22-context reference and its matched weights; otherwise keep the settings as separate descriptive views.

## Ecological interpretation

Category gain is a mathematical allocation of a difference between two fixed predictive losses. It is not the effect of removing a taxon or intervening on diet: the compositions are closed, so changing one component changes the rest. It is not a measure of prey abundance, biomass, field availability, or biological importance.

The source and target already differ in region, season, primers, extraction/pooling units and some taxonomy labels. The diagnostic may identify where the recorded disagreement is concentrated, but cannot determine whether prey supply, intrinsic specialization, laboratory response, taxonomy or another mechanism caused it. The two decomposition formulas make attribution non-uniqueness visible. Full favorable and unfavorable tables avoid selecting only an appealing ecological story.

## Proposed independent verification scope after freeze

The independent primary reconstruction should use only pinned saved DSEL5 vectors and metadata, without importing or reading the main DSEL6 implementation. It should verify 75 contexts × 4 models × 352 categories, recovering all 300 primary H2 scores, and 75 × 2 comparators × 352 gain cells. Then independently reconstruct colony, species and both overall weighting summaries, budgets, overlap identities, unseen-category zero contrasts, top-ten tables and the shared top-eight plus Other display values.

All-nine-setting identities performed by the main implementation are useful implementation checks but must be labelled separately from the independent primary-only review. No new fit, significance test, confidence interval, taxonomy change or DSEL5 success-gate retest is needed.
