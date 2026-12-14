# DSEL4 independent primary-method review

Status: PASS. Independent source reconstruction and comparison with the main implementation completed.

This review implements the frozen primary protocol at commit `0e9e45c0e23088cf298ab9b3046ce1706d1953fa` directly from the three pinned inputs. It does not import or read the main analysis code. It verifies a retrospective reuse of the Hartke matrix, not new independent confirmation. No new sensitivity, endpoint, threshold, or model was introduced.

## Verified data support

- All three SHA256 values match the frozen config.
- Source matrix: 603 rows including both streams, 3,623 taxon columns. Restricting by metadata gives 233 guano samples, including 213 EP.
- Primary common rounds 3–7 contain 185 EP; all are positive after retaining the full category dictionary. Twenty colony-rounds meet the minimum-five-positive-EP gate.
- All 335 `Class|Order|Family` keys are retained. The two Asaphes taxa remain in `Insecta|Hymenoptera|UNASSIGNED`.
- Eight target contexts are the four colonies × rounds 6 and 7. WI round 6 contains nine positive EP samples.
- No insect-trap records, resource values, or invented zero traps enter this review. WI has valid measured diet for this diet-only task.

## Verified donor and weight construction

For round 6, every history-based donor uses rounds 3, 4, and 5; for round 7 it uses rounds 3, 4, 5, and 6. LAST uses only the final eligible past round. U has no donor or training observations. Target/current and future samples never enter training.

The source-reconstructed profiles first average detected taxon counts across positive EP samples within each colony-round, then close the mean to sum one. Each colony history averages the square roots of those compositions with equal round weights. Multiple-colony predictors then average those colony vectors equally, square the result, and close it. Smoothing uses epsilon 0.02 after this centroid construction.

SELF and SAME each contain one colony with identical historical rounds. OTHER contains two colonies, preserving the protocol's donor-support qualification. SPECIES_POOL and GLOBAL_POOL may include the target colony's past, never the current response. Colony-level loss averages target rounds equally; overall loss averages the four colony means equally.

All actual donor sets, round sets, and numerical weights are written to `independent_primary_donor_windows.csv`. All EP memberships and 20 context support counts are retained separately.

## WI round 6 independent check

| Model | H2 | TV |
|---|---:|---:|
| SELF | 0.30137706239280404 | 0.5549028776335155 |
| SAME | 0.46401583668988866 | 0.6819194631280869 |
| OTHER | 0.5450420925371396 | 0.8191421533152757 |
| SPECIES_POOL | 0.34480723488866827 | 0.6153207615962804 |
| GLOBAL_POOL | 0.4284209696726844 | 0.7352450008258099 |
| LAST | 0.35705931876705055 | 0.5749288849868305 |
| U | 0.797810274128306 | 0.955223880597015 |

The full 335-category predictions and observed composition are in `independent_WI6_predictions.csv`. As a direct verification of the same primary specification, all 56 primary model-context losses were also reconstructed and aggregated independently; there are no additional scientific tests in that check.

## Interpretation constraint from the frozen gate

The independent reconstruction gives a lower overall H2 for SELF than SAME, but NP reverses: SELF approximately 0.441508 versus SAME 0.422092. Consequently the frozen requirement of improvement in all four colony means is not satisfied for a broad local-history claim. The main-output comparison passed; this reversal is preserved.

SAME has lower primary H2 than OTHER in each colony mean. This remains a descriptive association across four colonies and two species-pairs. The shared geography, seasonal context, retrospectively chosen question, and reuse of the prior matrix prevent claims of causal species effects, isolated habitat effects, individual memory or specialization, or a vertical mechanism.

All comparisons passed at absolute tolerance 1e-12: the 335-category WI6 observed/predicted vectors for seven models; all 56 primary losses; 28 colony means, 14 species means and seven overall means; all 56 donor-window sets; all 288 donor-context memberships and weights; all eight target memberships; and all 185 primary EP IDs. The primary review is complete. See main_comparison_receipt.json for exact numerical differences and output hashes.
