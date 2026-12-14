# DSEL6: post hoc accounting of the DSEL5 transfer reversal

Date: 2026-12-14 JST. This is a descriptive diagnostic specified after the DSEL5 aggregate results were known. It is not an untouched validation, a new predictive test, or a causal mechanism experiment. The source result commit is `8b5d39e7b61980b9ffbced548cd8015c5bb239f9`; DSEL5 numerical outputs and its original protocol remain unchanged.

## Question and boundary

Locate which dietary categories contribute to the saved MATCHED-versus-POOL and MATCHED-versus-SWAPPED Hellinger loss contrasts, separately for the two target species and seven primary colonies. Distinguish target components absent from German training from mismatches among categories that German training did detect. Report both favorable and unfavorable components, not just selected families that support one interpretation.

Use only saved DSEL5 predictions, compositions, membership/weight information and scores. Do not fit models, tune smoothing, select new response exclusions, change taxonomy, change target dates, compute new p-values or confidence intervals, or retest the DSEL5 claim gates. Subsequent documentation may discuss hypotheses but cannot attribute the reversal to prey supply, intrinsic dietary specialization, assay bias, individual memory, or flight height.

## Inputs and scope

`config.json` pins the exact SHA256 and byte count of every required saved DSEL5 input. Read every setting already present in the frozen DSEL5 outputs: the primary family analysis and its eight declared sensitivity settings. There is no tenth setting, no new response transformation, and no refitting. The aligned 22-context benchmark is already archived in DSEL5 and is not a new endpoint here.

Primary attribution uses the complete 352-category family-name universe. Other settings keep their own exact category dictionaries. In particular, order aggregation and three paired-family groups change the category meaning; do not treat their ranks as if they were the same unmodified families. Eight settings have seven target colonies, whereas the smaller-extract setting has only two.

## Category loss and gain

For an observed, normalized composition d and saved normalized prediction p, define the primary additive component

`L_k(d,p) = 0.5 * (sqrt(d_k) - sqrt(p_k))**2`.

Its sum is exactly the squared Hellinger loss used in DSEL5: `sum_k L_k = 1 - sum_k sqrt(d_k*p_k)`, up to numerical rounding. Compute this component for every observed target context, every category, and each of the four saved models. Zero observations and zero predictions are valid; do not filter these components.

For comparator B in {POOL, SWAPPED}, define

`gain_k = L_k(d,p_B) - L_k(d,p_MATCHED)`.

Positive means that category favors MATCHED, and negative favors the comparator. The sum must recover the saved context contrast. These are additive mathematical attributions under the chosen distance representation, not causal effects or independent statistical evidence.

Also preserve the alternative overlap allocation

`overlap_gain_k = sqrt(d_k) * (sqrt(p_MATCHED,k) - sqrt(p_B,k))`.

The relation is `gain_k = overlap_gain_k + 0.5*(p_B,k - p_MATCHED,k)`. The allocation differs by a category-specific term whose total is zero. Verify and expose this relation. Use the squared-residual component as the declared primary allocation; do not switch allocations after inspecting which gives the preferred narrative. Rankings and even category-level signs need not agree. The full alternative table provides transparency, not a second independent validation.

## Aggregation

Calculate category losses and contrasts at the target-context level before averaging. Averaging compositions and then calculating their loss is not equivalent and must not replace this procedure.

Reuse the original target weights. Dates have equal weight within each target colony, colonies have equal weight within each species, and the two species have equal overall weight. For every species or colony mean, divide the weighted sum by the sum of original global target weights within that group; an unnormalized within-group weighted sum is not its mean. Report all colony, species and species-balanced overall category summaries. Report the existing equal-colony overall weighting as a clearly labelled secondary descriptive aggregate because DSEL5 already showed its sign reversal. Never replace the primary weighting.

For each aggregation and comparator, first obtain the mean category gains G_k, then calculate the signed net `sum(G_k)`, positive budget `P=sum(max(G_k,0))`, negative budget `N=sum(max(-G_k,0))`, and absolute budget `P+N`. Calculate these budgets from all separate categories before the figure's Other aggregation. This is not the mean of context-wise positive/negative budgets. A category's share of favorable or unfavorable gain uses the matching positive or negative budget as its denominator. If a budget is zero, its shares are undefined. Do not divide selected contributions by a near-zero signed net and describe the result as a fraction of an ecological mechanism. For descriptive counts of positive, negative or neutral colony-level signs, use the fixed 1e-12 tolerance; keep unrounded gains in all numerical sums and rankings.

For the species-balanced overall MATCHED-versus-SWAPPED contrast, the two source-species predictions exchange roles. Their probability-offset terms therefore cancel category by category, so the two attribution allocations are mathematically identical at that aggregate. Verify this identity but do not present it as separate evidence of robustness. It need not hold for individual species or the secondary equal-colony aggregate.

## Descriptive compositions

For the primary setting only, provide a family table with:

1. The German training composition, averaged from saved raw normalized context compositions with equal rounds within colony and equal colonies within the same source species.
2. The target observed composition, averaged with equal dates within colony and equal colonies within the target species.
3. The exact saved MATCHED, POOL and SWAPPED probabilities.
4. Mean category losses, both contrast allocations, and target-colony consistency of the signs.

The arithmetic source/target composition summaries are descriptive. Saved predictions were constructed through mean square-root profiles and smoothing, so they need not equal arithmetic means. Neither type is prey biomass, read abundance, individual dietary specialization, or local environmental availability.

For categories not detected in any German training context, all three learned models have the same smoothing-only probability. Verify that these categories can contribute absolute error but have zero gain in both learned-model contrasts within numerical tolerance. Retain their target mass and absolute-loss contributions; do not remove or renormalize them. Distinguish absence from selected training contexts from absence from the complete original German taxonomy dictionary.

## Ranking and presentation

All categories are retained in output tables. For concise per-species/comparator tables show ten categories ordered by absolute mean primary gain, with lexical category key as the tie-breaker. Rankings describe the observed dataset and are not selection rules for future models.

The main figure displays the primary MATCHED-versus-POOL comparison only. Select eight shared category rows by `S_k = (abs(mean_gain_auritus,k) + abs(mean_gain_austriacus,k))/2`, descending, with lexical ties, and show both species in separate panels. This averages the two absolute gains before ranking; it does not average within-species ranks. Add a ninth `All other categories` row equal to the signed sum of the omitted categories for that species. Its aggregation can hide cancellation, so the complete positive/negative budgets and all-category tables remain authoritative. The displayed rows must sum back to the species-level contrast.

Document whether the leading squared-residual contributors have the same direction under the overlap allocation. If they do not, describe that dependence explicitly. No top-category rank stability claim is made across settings with different taxonomic resolutions.

## Verification and completion

The main implementation must verify the frozen input hashes, nonnegative normalized profiles/predictions, unique complete joins, recovery of all saved category-summed H2 scores and both contrasts in all nine settings, preservation of aggregation weights, decomposition identities, and the zero contrast for training-unseen categories. Tolerance for arithmetic identities is absolute `1e-12`; use a clear recorded failure rather than silently broadening tolerance.

An independent implementation, written without reading/importing the main diagnostic code, reconstructs the primary category losses and both contrasts from pinned DSEL5 inputs. It compares complete primary category allocations, memberships/weights, colony/species/overall summaries, positive/negative budgets and the display ranking. It also checks the alternative overlap relation. Its PASS scope is primary only, not all sensitivity settings or a biological explanation.

Archive code, specification, input identities, complete compressed contributions, compact summaries, validation receipts, figure and Japanese result report. Mark this as a completed descriptive follow-up to DSEL5. Stop after these fixed accounting tasks; a favorable family pattern does not reopen fitting or change DSEL5's failed broad-transfer gates.
