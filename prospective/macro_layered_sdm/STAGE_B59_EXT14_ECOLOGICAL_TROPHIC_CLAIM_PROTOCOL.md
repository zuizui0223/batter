# EXT14 — What the archived trophic responses establish ecologically

2026-12-06 JST. **Post-outcome source-and-claim readout, not a new ecological hypothesis test.** The B58E estimates and intervals were read before this specification. Fixing the extraction rules records the scope; it does not make these results prospective or independent.

## 1. Purpose

The user redirected this project from prediction-score improvement to ecological explanation. Close EXT12/13 as supporting evidence about wing-trait completion and prediction. Examine one consequential ecological claim made from older results: whether foliage complexity favors plant feeding and opposes invertebrate feeding, with the two responses canceling in total richness.

This claim has three distinct requirements: a pointwise arithmetic cancellation, established opposing directions, and an explanation of the complete richness response. The saved evidence must be assessed separately for each requirement. A fourth, mechanistic claim about food supply versus physical flight-space constraint requires measurements beyond these coefficients.

## 2. Pinned sources and data availability

B58E original successful artifact `15970036152`, source run `47607681357`, archive SHA256 `21239b35813c27bc69813f263398b0e9f650f85fe17e262db934feb6471e4465`. Verify bytes and CRC. The archive has exactly four members: `result.json`, `diet_only.json`, `plant_family_null.csv`, `plant_genus_null.csv`.

The original diet-bootstrap arrays were generated internally but not archived. `result.json` and `diet_only.json` retain point estimates and marginal 95% intervals. The two CSVs contain the separate conditional plant-composition permutation nulls. They are not richness-component bootstrap samples. `plant_joint` is a summary of the Ar-by-family allocation, not joint bootstrap draws. The first failed B58E run is not a source of an omitted component-draw archive.

Consequently, no interval is reconstructed for plant minus invertebrate, their sum, a remaining-component sum, or a simultaneous opposite-direction contrast. Do not assume independent components, use total-richness draws as component draws, multiply tail probabilities, or substitute a newly chosen uncertainty estimator. The original fit, bootstrap and permutations are not rerun.

Copy the original code/protocol and source-admission receipts. Retain B58B, B58D/E/H, B60B and EXT12/13 scopes in an ecological evidence ledger, with immutable source links. A source-only check may explain the different full-roster and conditional Europe support; it must not fit or rescore an environmental relationship.

## 3. Exact quantities to read out

The original full-roster response is Y=log(1+S). A known diet component g receives Y times its summed species diet fraction divided by S; unknown-classification species receive Y times their count divided by S. The four components sum to Y. Diet fractions are the original normalized plant/vertebrate/invertebrate source scores, not observed consumption rates or integer guild richness. The regression uses the same original design and a common total-response SD for every component. Thus coefficients are additive allocations to the total-richness association, not separately standardized guild sensitivities.

Extract all five saved coefficients (total, plant, vertebrate, invertebrate, unknown), their original marginal intervals, and support for each of six windows and the equal-window mean: 35 rows. Use full stored precision and retain every sign.

For each window and globally calculate only these point quantities:

- plant plus invertebrate;
- plant minus invertebrate;
- vertebrate plus unknown;
- all four component sum and its residual from the saved total;
- a literal sign label distinguishing plant-positive/invertebrate-negative, both positive, both negative, reverse opposition, and exact zero.

All derived contrast confidence limits and joint-direction uncertainty must be null with status `JOINT_DRAWS_NOT_ARCHIVED`. Literal sign labels describe estimates, not established ecological responses. Unknown is a recording status, not a biological strategy, and cannot be assigned to a resource or flight-space pathway.

Separately extract the conditional known-species plant score association: four components (total, family reference, genus within family, species within genus), four admitted windows and their equal-window mean: 20 rows. Preserve original coefficients, marginal intervals, family/genus null summaries and source support exclusions. The known-count/coverage gate and response SD differ from the full-roster analysis. Do not subtract coefficients between these two outcomes or infer a stronger effect from one interval excluding zero and the other not doing so.

## 4. Verification and deliverables

Verify archive/member hashes and CRC, equality between the shared result/diet-only summaries, exact category names, row counts, original support totals, hierarchy closure, regional means and all point-contrast closure (absolute tolerance 1e-12). A separate reader must verify exported rows directly against original JSON and confirm that derived uncertainty remains undefined. No new resampling or fitting is part of verification.

Deliver full and conditional tables, explicit point contrasts, source/support receipts, machine-readable claims and a two-panel figure with original marginal intervals. The figure must state the different cohorts and response units. Show unknown classification and regional exceptions; do not plot invented error bars for derived contrasts. Save an ecological main-question/evidence document and a replacement Results paragraph grounded in the retained observations.

## 5. Decision boundary

Do not treat a total interval crossing zero as equivalence to zero or evidence of compensation. A positive plant-minus-invertebrate point contrast does not establish a positive plant response and a negative invertebrate response. Marginal intervals do not identify their joint uncertainty. Retain the exploratory conditional plant-composition association with its original region, taxonomic and data-source limits. No conclusion of local coexistence, competitive replacement, actual vertical niche separation, or a causal resource-versus-flight-space pathway follows.

EXT14 is complete when the ecological claim, evidence, missing identification and manuscript wording are aligned and saved. It does not reopen failed primary hypotheses or create another prediction-improvement stage. Work remains on `prospective/dual-role-foliage-external-20261206`, with no main merge.
