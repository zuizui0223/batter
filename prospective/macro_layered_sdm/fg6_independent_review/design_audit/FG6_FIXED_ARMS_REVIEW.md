# Review of the concrete FG6 arm design

2026-12-06 JST. **PASS**, conditional on the final input-only support and taxon gates. This review precedes any new FG6 ecological fit or score. No new outcome was examined by this reviewer.

## Fixed comparisons

| Arm/summary | Food input and cohort | Purpose |
|---|---|---|
| A | Saved FG5 fractional-logit predictions, original six species and old food sets | Immutable baseline; no refit |
| B | Original six species, admitted Munster observations, prior Solanum holds retained | New-study update on matched species |
| C | Original six species, same Munster update plus the source-scoped BPR158 S. asperum Rich. mapping | Added operational author reassessment on matched species |
| D full | Seven eligible species including S. tildae, same updated ledger as C | Primary expanded-panel comparison |
| D common six | Existing six species' subset of the actual D predictions and seven-species resource pools | Derived control; no extra fit |

A→B describes the new-study update. B→C describes the source-author reassessment. C→D common six describes the changed resource/background/comparator pools. D common six→D full describes roster-composition change. This separates the previously bundled changes without altering the model or choosing a favorable result.

The primary expanded-panel question remains whether the understory own-food gain is descriptively consistent across the frozen geographic frames. Do not promote B, C or the derived subset to primary status because it looks more favorable. Preserve all arms and all negative results.

## Required interpretation and calculation details

1. Use identical CF13, geography, folds, seven model predictor roles, fractional-logit loss, fixed penalty, standardization, solver implementation and numerical gates across newly fitted arms. Any reusable fit must have the same response, ordered train/held keys, full predictor matrix, scaling rule, penalty and executed solver version. Keep its prior provenance rather than claiming another independent fit.
2. D common six must retain the original D seven-species pools and predictions. Rebuilding six-species pools would collapse it back toward C and defeat the control.
3. The sequential changes can be shown algebraically in absolute primary gain units: `gain_Dfull − gain_A = (gain_B−gain_A) + (gain_C−gain_B) + (gain_Dcommon−gain_C) + (gain_Dfull−gain_Dcommon)`. This is a descriptive decomposition of analysis changes, not a causal biological mediation. Do not sum percentage improvements, whose denominators change between arms.
4. Retain the fixed species-equal weighting within guilds even though the expanded panel has3 canopy and4 understory species. Do not switch to genus-equal weighting as an unplanned rescue. Report individual species gains as descriptive context because a guild mean need not imply that every species improves.
5. The new understory genus improves representation but does not remove genus–guild confounding. The existing and updated arms share most data, and core/broad frames overlap. No new independent confirmation, evolutionary replication, naive p-values or isolated causal guild effect follows.

## Identity-policy decision acknowledged

The parent fixed the BPR158 S. asperum Rich. mapping to BPI2408/BPI2409, applying it to both bat rows as a historical authored operational taxon under the FG4 standard. The FG3 reassessment must be explicit; no new voucher identification is claimed. S. grandiflorum's old compatibility hold is retained with its nomenclatural match acknowledged, and P. gaudichaudianum remains unselected under the incomplete-author rule. These choices were settled before outcomes and are discussed in `BPR158_OPERATIONAL_IDENTITY_REVIEW.md`.

The final support audit, not the original preliminary 11/14 S. tildae figure, must govern D eligibility after this scoped reassessment. Never erase the original strict-update failure or rewrite the older FG3–FG5 decisions.
