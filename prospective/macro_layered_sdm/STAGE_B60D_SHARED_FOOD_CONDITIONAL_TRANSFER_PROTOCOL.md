# B60D — Regional trait prediction conditional on shared documented food

Frozen before new B60D aggregate error values are computed. Date: 2026-12-06 (Asia/Tokyo). Incoming B60C decision commit: `3ea21c3e98c2db927e55ba111805b054d95b4c26`. Existing work branch: `prospective/macro-foliage-richness-20261206` in `zuizui0223/batter`.

## 1. Question, model definitions and limits

B60C found descriptive reductions in mapped-mass, normalized-composition and measured-wing-Q errors when adding each bat's strict external food fraction to CF. Does this aggregate predictive improvement persist when the model already includes a shared documented-food background?

Use ONLY saved B58H held-level2 forecasts. The focal comparison is `CF_background` (B) versus `CF_both_R_background` (BR). This adds the species-specific strict resource fraction while retaining the shared resource predictor. A single diagnostic comparison is `CF_background` versus `CFR` (R): replace the shared resource representation with the species-specific representation. CF and CFR B60C aggregate values are replayed as a provenance check and context, not retested as a new finding.

The background is **not all regional flora**. In each original B58H held fold, it is the fraction of the union of documented food plants from all qualifying bats that has a native occurrence in the botanical area. The union includes the focal bat's documented food plants and is formed from the original 14-species cohort's qualifying species. It is a common predictor across bats within that fold; its fitted coefficient can differ by species. Do not rebuild this union after the downstream composition roster is restricted to 12 species or the wing roster to eight.

B58H excluded every interaction reference having any site in the held level2 group, plus unsafe references, before building both the own-food list and the union. The same external lists apply to train and test areas within a fold. The archived models share the same training/test areas, eligible species, original environmental/forest covariates including foliage entropy, and fixed ridge penalty .05. B and R nominally add one resource column each; training-constant columns are dropped by the original ridge implementation, so realized complexity is not asserted to be identical. BR nominally adds both resource columns. Held predictions provide the comparison for this additional predictor; B60D performs no fitting or tuning.

B58H already compared species-level raw MSE and did not support its strict portfolio-identity null. B60D tests a new regional aggregation of those predictions. Even a favorable BR increment supports only conditional descriptive prediction in the fixed subset. It does not establish species-specific food identity as a causal mechanism, erase shared literature/phylogeny/degree confounding, or provide independent FHD, local coexistence, abundance, or vertical-use evidence.

## 2. Immutable inputs and unchanged support

Verify ZIP SHA-256, byte size, CRC, unique member basenames and member hashes.

| Input | Artifact | Bytes | SHA-256 |
|---|---:|---:|---|
| B58V atlas | 15977111477 | 41876971 | 61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1 |
| B60C completed benchmark | 15986602221 | 124417 | 6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223 |

B58V required members:

- `fruit_held_area_forecasts.csv.gz`: `502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437`.
- `source_taxon_catalogue.csv`: `4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c`.
- `result.json`: `2bbca223bae655da275078ab4d1c9dfdca0831d2afdd585b14e887144c0eb802`.

B60C `result.json`: `cddd7513004cdee9b64c8a7905b61cb522346065645e75cdd84e80956fb7fd6f`. Verify all 17 B60C output-manifest entries. Preserve B60C's exact rosters, areas, trait scale, projection and endpoint definitions, as specified in protocol commit `f07893a726bbcd9923d6681cec49bf853646dce7` and source commit `b176710ed713d596dd9c6ecedc4f067318484cb2`.

The fixed composition roster contains 12 species represented in every held area: 58 botanical areas in 11 level2 groups, 696 species-area values. Eight species in five genera have complete positive measured AR and WL_N_m2: Artibeus jamaicensis, A. lituratus, Carollia brevicauda, C. perspicillata, Chiroderma villosum, Glossophaga soricina, Sturnira lilium and S. ludovici. They contribute 464 species-area values. Composition and wing endpoints have positive observed weight in 27 areas of six groups (79, 80, 82, 83, 84, 85); all 27 have at least two nonidentical observed wing-trait species. The other 31 observed-empty areas remain in the mass endpoint.

**Primary broad conditional-transfer claim remains SUPPORT_STOP before scoring: six informative groups < B60C's unchanged minimum of eight.** No support gate, taxon roster or area selection is relaxed. No nectar endpoints, additional traits, alternative model columns, or replacement cohorts enter B60D.

## 3. Fixed arithmetic and two comparisons

Use four saved forecast columns: CF, CFR, CF_background, CF_both_R_background. Check finite paired values on all original saved rows and exact agreement of mapped fractions/keys with B60C. Preserve raw predictions and apply `clip(raw,0,1)` identically to each model for all new endpoints. No calibration, threshold, pseudocount, smoothing, random draws or model refitting.

All endpoint calculations retain B60C's definitions:

1. **Focal endpoint:** regional measured-wing Rao Q on the fixed eight-species roster. Natural-log AR/WL; population mean and SD over all 264 complete source wing taxa. `d_ij=mean_k((z_ik-z_jk)^2)`. Normalize the nonnegative mapped/forecast weights within the roster; `Q=sum_i sum_j p_i*p_j*d_ij`. Compare `(Q_model-Q_observed)^2`.
2. **Mass diagnostic:** squared error in `sum_i w_i` for the fixed 12 species, in all 58 areas. The observed sum is mapped mean subset richness over the original quality parent cells, not abundance or full-community richness.
3. **Composition diagnostic:** squared Hellinger distance `0.5*sum_i((sqrt(p_model_i)-sqrt(p_observed_i))^2)` for the fixed 12 species in observed-nonempty areas.

Observed-zero total makes composition/Q undefined, not zero. If either model in a comparison has zero projected total in an observed-nonempty area of that roster, the entire comparative summary for that endpoint is PREDICTION_DEGENERACY with null overall gain. Retain failure rows, do not omit one model's failures, and do not substitute uniform weights. The unaffected comparison may still be reported if it has no failures. This comparison-specific rule uses the same B60C zero-total principle.

Calculate each model's area losses once. Within each endpoint, average eligible areas equally within a level2 group, then weight eligible groups equally. Save group errors and, for each fixed comparison B→BR (focal) and B→R (diagnostic), the mean gain, relative reduction against B, improving-group count, and the range of means after deleting one group. A positive gain favors the second model. Deletion ranges are sensitivity diagnostics, not confidence intervals. Preserve all improvements and deteriorations; neither comparison may replace the other as focal after results are seen.

Additionally replay B60C CF→CFR summaries, group and area values within 1e-11, using the authoritative archived outputs. The no-refit raw B58H checks for CF/CFR must retain the original equal-group, equal-eligible-species, equal-area hierarchy. B58H's already reported B/BR full-cohort raw MSE (.063491657 and .055018627, rounded to nine decimals) may be checked at rounding tolerance only; the new fixed-roster aggregate errors do not replace those original values.

## 4. Prespecified explanatory audits

For each model and the fixed12/fixed8/available-original rosters, retain clipping counts, fractions and added/removed mass. Save observed and model wing-weight coverage of the fixed12 roster and the separately complete14 roster, with separate denominators, matching B60C. No coverage-based filtering follows the calculation.

For B→BR and B→R, decompose both raw and projected fixed12 species MSE into contributions from observed-roster-empty versus nonempty geography. Average species within area, then areas within group, then all 11 groups; keep the full group-area denominator in each stratum contribution so empty plus nonempty equals the full gain. This locates the geographic source of prediction changes. It does not by itself distinguish total mapped mass adjustment from redistribution among species; the normalized endpoints assess relative composition separately.

Ratios of stratum gain to total gain, if reported, are signed descriptive ratios and can lie outside [0,1]; when the full gain is zero the ratio is undefined. Do not call a percentage a positive contribution if the corresponding gain is negative. No independent tests, portfolio permutations, taxon-level pseudo-replicates, significance thresholds, bootstrap intervals or data-driven subdivisions are added.

## 5. Deliverables, independent check and closure

Save the protocol, runnable main script/workflow, all processed forecast and per-area/group/contrast rows, clipping/coverage/decomposition audits, source/scale/support receipts and machine-readable decision. The decision retains the pre-score broad SUPPORT_STOP regardless of descriptive directions and identifies the difference between adding the own-food fraction conditional on the shared union and replacing the shared union.

A separate implementation must start from the immutable archived forecast/trait inputs, independently derive the exact support and log-trait distances, use scalar pair sums plus the variance identity, and verify all new endpoint/contrast/decomposition values and B60C replay. It must not import the main B60D analysis module or fit any model. Check authoritative CI outputs and their manifest. Preserve result JSON, area/group contrasts, independent audit and a substantive ecological decision in the repository, alongside the complete Actions artifact.

Close this single aggregate-specificity question after the fixed comparisons and independent verification. Existing B58H identity-null and foliage conclusions, and B60A/B60B decisions, remain their own results; B60D does not provide their missing evidence. No merge or main-branch change.
