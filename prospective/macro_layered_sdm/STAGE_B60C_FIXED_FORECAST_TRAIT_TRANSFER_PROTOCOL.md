# B60C — Fixed-forecast regional trait transfer

Status: scoring plan frozen after a support-only census and before any new B60C error, improvement, or trait-diversity value was calculated. Date: 2026-12-06 (Asia/Tokyo).

## Question and prior scope

Does adding strict externally documented fruit resources to the already saved B58H held-level2 predictions improve regional mapped wing-trait diversity? The sole focal comparison is CF versus CFR. Both retain the B58H controls and foliage-entropy term; CFR adds strict resource fraction. No old model is refit, retuned, or reselected, and no new interaction data enter the endpoint.

B58H already established a species-level raw-MSE improvement for its varying-eligibility fruit cohort (14 species, 58 held areas, 11 held level2 groups). Its strict identity null did not establish a species-specific resource mechanism, and its conditional foliage effect was unsupported. B58R studied geographically restricted documented resource sharing, with a primary support stop at six informative groups. B60C is a new aggregation benchmark of the same saved predictions and mapped outcomes, not independent validation of those previous findings.

## Immutable inputs

Repository: `zuizui0223/batter`; work branch: `prospective/macro-foliage-richness-20261206`; incoming decision commit: `621ab7ce3a3275ef84cf67eb5cfed461c3f6e229`.

Use B58V artifact `15977111477` (41,876,971 bytes), SHA-256 `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1`. Verify archive hash, ZIP CRC, unique expected member basenames, and these member SHA-256 values before analysis:

| Member | SHA-256 |
|---|---|
| fruit_held_area_forecasts.csv.gz | 502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437 |
| nectar_secondary_held_area_forecasts.csv.gz | b7df0d68116970a40f189ac7559094d624ad68e080b2449951551c9a66acf8a1 |
| source_taxon_catalogue.csv | 4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c |
| result.json | 2bbca223bae655da275078ab4d1c9dfdca0831d2afdd585b14e887144c0eb802 |

The B58V receipt links forecasts to B58H artifact `15972125669`, SHA-256 `ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937`. Original fruit and nectar raw MSE values must be replayed as provenance checks, preserving the original hierarchy of equal groups, equal eligible species within group, and equal areas within species-group.

## Fixed support and decision gate

Normalize catalogue names only by lowercase, underscore-to-space, and outer whitespace removal. Require unique exact joins; no synonyms, imputation, or outcome-dependent taxon selection.

The fruit composition roster is the intersection of species represented in every one of the 58 held areas: 12 species, 11 level2 groups. The missing taxa relative to the 14-species cohort are Carollia castanea and Vampyriscus nymphaea, whose held predictions are missing in group 80. Retain all 58 areas with this identical 12-species roster. Do not instead discard group 80 to retain 14 species.

The wing roster is the subset with finite positive measured AR and WL_N_m2: eight species, five genera:

- Artibeus jamaicensis
- Artibeus lituratus
- Carollia brevicauda
- Carollia perspicillata
- Chiroderma villosum
- Glossophaga soricina
- Sturnira lilium
- Sturnira ludovici

Support inspection found 27 areas in six groups (79, 80, 82, 83, 84, 85) with at least two observed wing-roster species; 31 other areas have zero wing-roster weight. No fruit-cohort species has complete EO/CD. The broad transfer claim requires at least eight held geographic groups with at least two observed species of nonidentical measured wing traits; this retains B58R's geographic minimum. **The primary transfer claim is therefore SUPPORT_STOP before scores are seen.** All numerical B60C comparisons are descriptive; a favorable error change cannot override this decision. Eight measured taxa are the conditional endpoint population, not the diversity of all fruit-using bats.

Nectar is a support-only receipt: the all-area intersection has seven taxa in 44 areas/10 groups; five have measured wings, with 20 nonempty areas in six groups (19 multi-species areas). No nectar effect scores, fruit-versus-nectar contrasts, alternative trait domains, or replacement cohorts are calculated in B60C.

## Fixed prediction processing

Saved CF/CFR values are unconstrained ridge predictions and include values below zero and above one. For every new aggregate endpoint use the identical deterministic projection `clip(raw_prediction, 0, 1)`. Apply no fitted calibration, threshold, pseudocount, smoothing, or transformation search. Keep observed mapped fractions unchanged after checking their [0,1] bounds.

Save, by model and roster, the below-zero and above-one counts, proportions, and total amounts removed/added by projection. Retain raw forecasts and original B58H raw-MSE provenance separately. Projected weights are not claimed to be calibrated occurrence probabilities.

Observed zero-total areas have undefined normalized composition and Q; retain them in the mass endpoint and the zero-weight diagnostic, with explicit flags. If either model has zero projected total in an observed-nonempty area of a given roster, that normalized endpoint is PREDICTION_DEGENERACY and its overall comparative score is null. Save area values and failures, but do not selectively drop failed forecasts or replace them with uniform weights. A singleton observed assemblage has Q=0 and is retained descriptively; it does not count toward the informative-group support gate.

## One focal endpoint and two explanatory diagnostics

### Focal endpoint: regional range-weighted measured wing Rao Q

Natural-log transform AR and WL_N_m2. Standardize each axis with the population mean and population SD (ddof=0) across all 264 complete positive wing taxa in the immutable source catalogue, not the eight selected taxa. Save all scaling constants and trait rows. Define `d_ij = mean_k((z_ik-z_jk)^2)` across the two axes. Keep diagonal zero.

For each area normalize mapped fractions (observed) or projected forecasts (CF/CFR) within the fixed eight-species roster: `p_i = w_i/sum(w)`. Define `Q = sum_i sum_j p_i*p_j*d_ij`. This equals twice the mean per-axis weighted variance. The error is `(Q_model-Q_observed)^2`.

This endpoint describes the regional distribution of measured traits weighted by marginal range fractions. It is neither mean cell-level Q nor local coexistence: marginal area fractions do not identify joint occupancy. No division by `1-sum(p^2)` is applied, and no pair, genus, reference or individual is treated as an extra replicate.

### Diagnostic 1: fixed-roster mapped mass

For all 58 areas and the fixed 12-species composition roster, compare `M=sum_i w_i` with squared error `(M_model-M_observed)^2`. Observed M is the mean mapped richness of this fixed subset across the quality parent cells underlying an area. It is not abundance, detection-corrected richness, or total community richness. Report both raw and projected mass values; the new mass comparison uses the projected values only.

### Diagnostic 2: normalized composition

For observed-nonempty areas of the same 12-species roster, compare squared Hellinger distance `0.5*sum_i((sqrt(p_model_i)-sqrt(p_observed_i))^2)`. Use the zero-predicted-total failure rule above. Do not label this taxonomic-composition diagnostic an independent confirmatory endpoint.

Report observed/CF/CFR wing-roster mass coverage relative to the fixed 12-species roster in each area. Also report species coverage (8/12 and 8/14) and, only where all 14 predictions are available, mass coverage relative to the available full cohort with its separate denominator. Never blend the varying 12/14 roster into an endpoint.

## Aggregation and diagnostic attribution

Within an eligible level2 group, give eligible areas equal weight. Give groups equal weight. For each endpoint save CF and CFR group errors, their difference (CF minus CFR; positive favors resources), the overall group-mean difference, relative error reduction if the CF error is positive, positive-group count, and the range of means after deleting one group. This deletion range is a sensitivity diagnostic, not a confidence interval.

For the fixed 12-species roster, additionally decompose raw and projected species MSE (mean across species, then areas, then all 11 groups) into contributions from observed-roster-empty versus nonempty areas. Keep the original group denominator in each contribution so the two contributions sum exactly to the corresponding full error and gain. Conditional stratum summaries may be included with explicit denominators. This quantifies the contribution from mapped-empty versus nonempty geography; normalized composition and wing-Q diagnostics separately assess relative species and trait weights. It creates no additional success claim.

No p-values, bootstrap confidence intervals, label shuffles, model fitting, new randomness, multiple-testing claims, or alternative endpoint selection. Overlapping crossfit training sets and shared coarse botanical sources further limit independence even among held groups.

## Required outputs and verification

1. Support census and roster/trait/scale tables; immutable source and code receipts.
2. Unrounded per-species processed forecasts, per-area endpoints and flags, group errors, projection and coverage audits, zero/nonzero MSE decomposition.
3. Machine-readable result with primary SUPPORT_STOP, all descriptive gains or failures, explicit no local/vertical/causal/independent-FHD inference.
4. A separate replay from source forecasts that independently implements scalar trait distances and endpoint aggregation, checks the variance identity, and verifies original B58H raw MSE. It must not import the main analysis module.
5. A short result decision documenting which aggregate quantities improve or worsen and why the broad FD claim remains unavailable. Save protocol, runnable code, workflow, review and decision on the existing work branch; no merge or main change.

The existing B60A/B60B measured-wing/acoustic decisions are closed. B60C cannot rescue their failed adoption gates or calibrate a hypothetical vertical kernel.
