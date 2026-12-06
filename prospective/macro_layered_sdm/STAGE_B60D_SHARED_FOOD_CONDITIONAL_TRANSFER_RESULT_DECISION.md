# B60D — Shared documented food and regional trait prediction: result and decision

Completed 2026-12-06 (Asia/Tokyo). **Broad conditional trait-transfer claim: SUPPORT_STOP**, fixed before scoring because only six informative geographic groups are available against the unchanged minimum of eight. All new scores below are descriptive; no model refitting, new random draws, p-values or confidence intervals.

## 1. Ecological result and current decision

Adding each species' strict documented-food fraction to a model already containing the shared food-plant background reduces normalized regional species-composition error by **6.7957%**, with improvement in **5/6 groups**. Regional measured-wing-Q error decreases by **5.4008%**, with improvement in only **3/6 groups**. The conditional species-composition gain is more geographically consistent in direction than the conditional wing-diversity gain.

There is an important baseline distinction. Both models containing the shared food background have larger wing-Q errors than the original model without a resource predictor. The joint model improves on the background-only model but does not recover the smaller error of the species-food-only model used in B60C. Therefore the results do not support adding all available food predictors indiscriminately to a regional FD model.

The narrow retained interpretation is that species-specific food geography contains additional predictive information about relative species composition beyond the shared documented-food union, within this fixed fruit-using cohort. A causal resource-identity mechanism, generally improved functional diversity prediction, local coexistence, or vertical niche response is not established. B58H's unsupported strict identity null remains a separate result.

## 2. Exactly what was compared

Use only archived B58H held-level2 forecasts; no forecast was recalculated by fitting a model. All four models retain the same original environmental and forest predictors, including foliage entropy. The food predictors are fractions of native botanical-area occurrence, not food abundance or local food measurements.

| Abbreviation | Saved column | Added food predictor(s) |
|---|---|---|
| CF | CF | None |
| B | CF_background | Fraction of the shared documented-food union present in the area |
| R | CFR | Fraction of the focal bat's own documented food list present in the area |
| BR | CF_both_R_background | Both shared-union and own-list fractions |

The shared background is not all regional flora. For each original fold, its plant union comprises all food plants of all qualifying bats in B58H's original 14-species cohort, including the focal species. The original whole-held-group interaction-reference exclusion applies to both predictors. The union was not rebuilt for the downstream fixed12 or fixed8 subsets. B and R nominally add one column each and BR adds two; original training-constant columns can be dropped, so exact realized model complexity is not claimed to match.

The **focal comparison is B→BR**, the conditional addition of the species-specific fraction. The **prespecified diagnostic is B→R**, replacement of shared food representation by species-specific food representation. The diagnostic is not substituted for the focal result. CF→R values are reproduced from completed B60C for provenance and context only.

B60C support and arithmetic are unchanged: 12 species in all 58 areas/11 held groups; eight measured-wing species in five genera; 27 observed-nonempty areas in six informative groups (79, 80, 82, 83, 84, 85). All 31 mapped-empty areas remain in the mass endpoint. Natural-log AR and WL_N_m2 use population means/SDs across all 264 complete measured-wing taxa. Q uses the double weighted sum of mean squared standardized trait distances. Forecast weights are projected by the fixed rule `clip(raw,0,1)`, then normalized within each fixed roster where required.

Errors are averaged over eligible areas within a group, then equally over groups. Composition and Q use the same 27 nonempty areas; mass uses all 58 areas. No model has zero projected total in an observed-nonempty area, so no normalized comparison encounters prediction degeneracy.

### Full saved error matrix

The rows are different model representations, not different support sets. The three columns use different error scales, so their magnitudes and reduction percentages do not quantify comparable ecological importance.

| Model | Fixed12 mapped-mass squared error | Fixed12 squared Hellinger composition error | Fixed8 regional wing-Q squared error |
|---|---:|---:|---:|
| CF, no resource predictor | 3.672058058499688 | 0.1188778733150581 | 0.003927436441298626 |
| B, shared food background | 2.292531667018416 | 0.11627715777682403 | 0.004413293914470963 |
| R, species-specific food | 2.132416671549831 | 0.10702460552293162 | 0.003583199932833904 |
| BR, shared plus species-specific food | 2.085158496947945 | 0.10837525689888423 | 0.004174939742996476 |

R has the smallest observed wing-Q error among these four saved representations, while BR has the smallest mass error. This descriptive ranking is not a new model-selection test or permission to adopt a global FD model. The comparison questions and support stop remain as frozen.

## 3. Fixed contrasts, geographic consistency and attribution

### Focal: own food added after shared food (B→BR)

| Endpoint | Mean gain (B error minus BR error) | Relative error reduction | Improving groups | Mean gain after deleting one group |
|---|---:|---:|---:|---:|
| Mapped mass | 0.20737317007047124 | 9.0456% | 8/11 | -0.14165069309911676 to 0.3835040594245271 |
| Species composition | 0.007901900877939792 | 6.7957% | 5/6 | 0.003842217835885106 to 0.014238303109205161 |
| Measured-wing Q | 0.00023835417147448723 | 5.4008% | 3/6 | 0.000059581851699904096 to 0.00031467819337665587 |

Composition improves in groups 80, 82, 83, 84 and 85; it worsens in 79. Wing Q improves in 80, 84 and 85; it worsens in 79, 82 and 83. Mean composition and wing-Q gains remain positive when any one group is omitted, but the wing direction is not shared by a majority of groups.

The mapped-mass gain changes sign when group 85 is omitted. Its favorable full mean is therefore sensitive to that group despite improvements in 8/11 groups. Deletion ranges quantify this influence and are not confidence intervals.

### Diagnostic: own food replaces shared food (B→R)

| Endpoint | Mean gain (B error minus R error) | Relative error reduction | Improving groups | Mean gain after deleting one group |
|---|---:|---:|---:|---:|
| Mapped mass | 0.16011499546858543 | 6.9842% | 7/11 | 0.04117141683375682 to 0.20256435194080152 |
| Species composition | 0.009252552253892425 | 7.9573% | 4/6 | 0.0025265811257992347 to 0.015955324264477874 |
| Measured-wing Q | 0.0008300939816370594 | 18.8089% | 4/6 | 0.00006820778963951367 to 0.001030554833545218 |

The larger wing-Q reduction in this replacement contrast must not be presented as the conditional B→BR gain. It addresses a different fixed representation comparison, and neither comparison resolves portfolio identity independently of other species-related information.

### Fixed12 species-MSE decomposition

The following contributions retain all 11 groups and each group's full area denominator. Empty plus nonempty therefore adds exactly to the total error gain. They refer to species-MSE, not the mass, Hellinger or Q gains above.

| Comparison / forecast treatment | All-geography gain | Mapped-empty gain | Nonempty gain | Empty share / nonempty share |
|---|---:|---:|---:|---:|
| Focal B→BR, projected | 0.008987254958186398 | 0.004635448760465571 | 0.004351806197720826 | 51.5780% / 48.4220% |
| Focal B→BR, raw | 0.009985414650773135 | 0.005805742463270764 | 0.004179672187502369 | 58.1422% / 41.8578% |
| Diagnostic B→R, projected | 0.008064725858597004 | 0.0022206029236529036 | 0.0058441229349441015 | 27.5348% / 72.4652% |
| Diagnostic B→R, raw | 0.0086739712644338 | 0.002933694124493048 | 0.005740277139940753 | 33.8218% / 66.1782% |

Thus the conditional increment is split almost equally between mapped-empty and nonempty geography after projection. The 72.5% nonempty share belongs specifically to the replacement diagnostic. Neither geographic decomposition alone identifies species redistribution; that is assessed by the separate normalized-composition endpoint.

Projection is material and was fixed before scoring. For the 696 fixed12 species-area values, B has 209 values below zero and 23 above one; BR has 205 below zero and 20 above one. For the 464 wing-roster values, corresponding counts are B 127/20 and BR 125/19. All four models' clipping amounts, coverage fractions and raw/projected values are retained in the artifact. No post-score threshold or roster change was introduced.

## 4. Execution and independent verification

All changes are on `prospective/macro-foliage-richness-20261206`.

- Protocol commit: `e21685e95c50f134d6677264ab67fc2b9a72b03a`; SHA-256 `aa8d71694b536c8863ff7de18b278e7ae129b109d201fddbce8ed924a0de080a`.
- Analysis commit: `be618c554eb925801ce9497784e6ccb55b9468bb`; SHA-256 `51433d406485d93d17262e0b69c8f879df3a1bbc44fc9a975bd42b865c57b141`.
- Workflow commit: `792840763d90b9f02747aba41792599b14f0a160`.
- [Actions run 47648508399](https://github.com/zuizui0223/batter/actions/runs/47648508399), job `146078944533`: first attempt SUCCESS.
- [Artifact 15986724165](https://github.com/zuizui0223/batter/actions/runs/47648508399/artifacts/15986724165): 208,148 bytes, 21 files; ZIP SHA-256 `4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8`.
- Authoritative CI result SHA-256: `4e9c0a0e8bf8679e02f2490d761b228382f298e429a272a49f9c10d15d49c17b`.
- Independent replay source SHA-256: `da058e5d5e96f9e91ac788cdc054d2ecfa287f5b59834f1bb65628eb10b28c38`.

Inputs: B58V artifact `15977111477`, SHA-256 `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1`; completed B60C artifact `15986602221`, SHA-256 `6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223`. All archive/member hashes, ZIP CRCs, 20 B60D manifest entries and 17 B60C manifest entries pass.

The main implementation reproduces 22,006 B60C values, including 18,106 numeric values, with maximum absolute difference 1.3877787807814457e-17. Its original B58H full-cohort raw-MSE checks retain the original group→species→area hierarchy: CF 0.07663399414871137, R 0.05584535537254107, B 0.06349165668121602, BR 0.0550186265449699. The latter two match their previously reported nine-decimal values within rounding tolerance. These are provenance checks, not new species-level findings.

The independent implementation imports no B60D main module and uses standard-library scalar pair sums. It verifies **66,897 values, of which 44,975 are numeric**, including 58 area rows, 132 model×group rows, 66 contrast×group rows, 264 model-decomposition rows and 132 contrast-decomposition rows. It also checks trait standardization, projection, coverage, all contrast summaries, B58H hierarchy and full prior B60C replay. Maximum absolute difference is 1.4210854715202004e-14; maximum scaled difference is 3.948773614155012e-15. The independent Q/variance-identity residual is 8.326672684688674e-17. All checks PASS.

Main decomposition additivity residual is at most 6.938893903907228e-18. Local and CI numerical results are identical; only the expected workflow-commit receipt differs. No endpoint or model was selected after observing these results.

## 5. Saved decision and limits

1. **Retain the conditional composition finding:** species-specific external food information adds descriptive predictive information beyond the shared documented-food background in this fixed cohort; 5/6 groups improve.
2. **Keep the wing result narrower:** the conditional mean improves by 5.4%, but only 3/6 groups improve, and BR still has a larger wing-Q error than CF and R. Do not promote the joint food model as a generally improved FD predictor.
3. **Retain the broad support stop:** six informative groups remain below the unchanged eight-group gate. Positive replacement or conditional results cannot replace missing geographic support or rehabilitate B58H's unsupported identity null.
4. **Close B60D:** the two fixed representation comparisons, full negative outcomes, independent review and per-area/group outputs are preserved. Additional comparisons among the same saved columns are not a source of new independent support.

The endpoint is regional trait composition weighted by mapped marginal range fractions. It is not mean cell-level FD, measured abundance, local coexistence or bat-height use. Botanical food occurrence is coarse, and fold training sets, references and phylogenetic information overlap. The shared union includes focal food, and differences in list sizes and geography remain possible explanations of predictive representation differences. No new FHD increment or causal mediation was tested; B60A/B60B decisions remain closed. No main merge.
