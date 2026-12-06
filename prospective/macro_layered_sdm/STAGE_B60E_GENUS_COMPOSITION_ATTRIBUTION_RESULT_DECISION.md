# B60E — Genus and congeneric allocation attribution of the saved composition gain

Completed 2026-12-06 (Asia/Tokyo). **Exact descriptive attribution: COMPUTED and independently verified. Broad transfer status remains SUPPORT_STOP.** This stage partitions the already-known B60D B→BR composition gain; it does not add an independent prediction result or a hypothesis test.

## 1. Ecological result and bounded interpretation

The known composition improvement mainly occurs in allocation among congeneric species. Of the net B→BR squared-Hellinger error reduction, **72.0428% is assigned to improved conditional species allocation within genera**, **19.5750% to improved genus proportions**, and **8.3822% to changed genus-overlap weights**. The support-transition component is zero. The conditional-profile component improves in five of the six held geographic groups and remains positive in the mean after deleting any one group.

This aggregate result is heterogeneous among genera. Artibeus and Carollia have positive conditional-profile contributions, while Glossophaga and Sturnira have negative mean contributions. Artibeus is the main positive contributor; its genus-proportion error actually becomes slightly worse, while its allocation among four congeneric species improves. Consequently, the composition gain cannot be described solely as improved prediction of broad genus proportions, nor as a universal improvement for all genera.

The retained statement is specific: **within this fixed fruit-using cohort and these saved forecasts, species-specific food geography improves the relative mapped allocation among some congeneric species beyond the shared documented-food background.** This is error attribution at a taxonomic resolution, not a causal resource-identity result, an evolutionary/phylogenetic control, local coexistence evidence or a demonstrated change in biological turnover.

## 2. Frozen support, prior result and exact partition

The sole contrast is B=`CF_background` versus BR=`CF_both_R_background`. Both retain the original B58H environmental/forest predictors, including foliage entropy. B includes the original fold-specific shared union of documented food plants; BR additionally includes the species-specific food fraction. No food list, union, fitted model, prediction, taxonomic roster or held area was changed.

All 12 fixed species occur as saved rows in 58 areas/11 groups. Normalized composition uses the original 27 observed-nonempty areas in six groups; the same 31 mapped-empty areas remain explicitly undefined. Predictions use the same fixed [0,1] projection and species normalization as B60D. Areas are averaged within held groups and the six group means receive equal weight.

| Genus | Fixed roster species | Common-positive area×genus units |
|---|---:|---:|
| Artibeus | 4 | 27 |
| Carollia | 2 | 24 |
| Chiroderma | 1 | 21 |
| Glossophaga | 2 | 27 |
| Leptonycteris | 1 | 2 |
| Sturnira | 2 | 27 |

Of 162 genus-area units, 128 have positive observed genus mass and positive predicted genus mass under both models; 34 have zero observed mass. No observed-positive genus is missing from either model. The four multispecies genera have 105 common-positive units, covering **90.3908% of observed normalized mapped weight** under the same area/group averaging. These units are not additional independent replicates. The two singleton genera have exactly zero within-genus and product-split contributions in the saved results.

The two-model error partition is:

| Model | Species-composition error | Genus-proportion error | Overlap-weighted within-genus error |
|---|---:|---:|---:|
| B | 0.11627715777682401 | 0.03608850394579132 | 0.0801886538310327 |
| BR | 0.10837525689888423 | 0.03454170622659614 | 0.0738335506722881 |
| Gain, B minus BR | 0.00790190087793978 | 0.0015467977191951688 | 0.006355103158744601 |

The total gain is the already reported **6.7957% relative reduction** from B60D. The 72.0%, 19.6% and 8.4% figures below describe its decomposition; they are not additional percentage reductions in prediction error or fractions of ecological variance explained.

For species weights p and q, with genus sums P and Q, the exact per-genus components are

`G_g = 0.5*(sqrt(P_g)-sqrt(Q_g))^2`

`W_g = sqrt(P_g*Q_g) - sum_{s in g}sqrt(p_s*q_s)`.

Their sums equal the species Hellinger error. Where both genus masses are positive, `W_g=a_g*h_g`, with overlap weight `a_g=sqrt(P_g*Q_g)` and conditional-profile Hellinger error h. The B→BR within gain is split symmetrically into

`0.5*(a_B+a_BR)*(h_B-h_BR)` and `0.5*(h_B+h_BR)*(a_B-a_BR)`.

This separates changes in conditional species-allocation error from changes in its overlap weight while preserving exact additivity. Undefined h values remain undefined; a zero product is not recorded as h=0. There are 68 undefined model×genus×area h values corresponding to the 34 observed-absent units.

## 3. Complete attribution and genus heterogeneity

### Four additive components of the known net gain

| Component | Mean gain | Signed share of total net gain | Positive / negative / zero groups | Range of means after deleting one group |
|---|---:|---:|---|---|
| Genus proportions | 0.0015467977191951688 | 19.5750% | 5 / 1 / 0 | 0.00041513765289679565 to 0.003291239608423243 |
| Conditional allocation among congeneric species | 0.005692746797138523 | 72.0428% | 5 / 1 / 0 | 0.0016551767542029908 to 0.01035464506865176 |
| Genus-overlap weight change | 0.0006623563616060878 | 8.3822% | 4 / 2 / 0 | 0.00032778360541095043 to 0.0008147106987446879 |
| Genus support transitions | 0 | 0% | 0 / 0 / 6 | 0 to 0 |

The within-genus subtotal combines profile and overlap components: gain 0.006355103158744601, **80.4250%** of the net total. It must not be equated with the pure conditional-profile contribution of 72.0428%.

Total, genus-proportion and conditional-profile gains are positive in groups 80, 82, 83, 84 and 85, and negative in 79. Overlap gains are positive in 79, 80, 82 and 85 and negative in 83 and 84. All three nonzero aggregate component means retain their positive sign after deleting any one group. These deletion ranges are sensitivity summaries, not confidence intervals, and no p-values were added.

### Conditional species-allocation component by multispecies genus

All rows retain the full27-area/six-group denominator, including zero contributions where the genus is observed-absent. They are not separately renormalized over occurrence areas.

| Genus | Mean conditional-profile gain | Signed share of total net gain | Positive / negative / zero groups | Range after deleting one group |
|---|---:|---:|---|---|
| Artibeus | +0.007798192794754337 | +98.6876% | 5 / 1 / 0 | +0.005056848614094881 to +0.009788742744236993 |
| Carollia | +0.0016091946028807657 | +20.3647% | 4 / 2 / 0 | +0.0007369378734391092 to +0.0022841729865371177 |
| Glossophaga | -0.003067875807720243 | -38.8245% | 3 / 3 / 0 | -0.00430078881817328 to +0.00020839969846316587 |
| Sturnira | -0.000646764792776336 | -8.1849% | 1 / 4 / 1 | -0.0008891819622005562 to -0.00011240650849696907 |

These four signed contributions sum to the net conditional-profile gain. Positive contributions can exceed the net gain because other genera worsen; they are not four positive proportions of a whole. Artibeus contributes more than the net conditional-profile gain, demonstrating concentration of the favorable result rather than uniformity across genera. No genus-removal model was fitted or selected.

Artibeus's separate genus-proportion gain is **-0.00015463788312893554**, with only two of six groups improving and a negative mean under every one-group deletion. Thus its favorable conditional-profile contribution is distinct from predicting more accurate total Artibeus weight. In contrast, Glossophaga has improved genus proportions (+0.0011990402990417284) but worsened conditional allocation among its two species. This distinction is visible in the saved errors and does not identify the biological cause of either direction.

For completeness, the singleton genera contribute only at genus-proportion resolution: Chiroderma +0.0007014165135127274 and Leptonycteris -0.0007487309365405434. Their within components remain zero; one species per genus cannot supply a within-genus comparison in this roster.

## 4. Execution and independent verification

All changes remain on `prospective/macro-foliage-richness-20261206`.

- Protocol commit: `a05439065d577bc5f6e148c13773f5a60a411187`; SHA-256 `6639baea4e86b667b4030470ac2775de812b2902e80e1d497042276eeb878cdb`.
- Analysis commit: `b0329e80b5b587ee24b7529d2837634cdb7572bb`; SHA-256 `6fc0a90706425703d9c19bd607250a952703155313335482189bcfab2a24b5de`.
- Workflow commit: `e182eccc8f6fa95c9fbfd3c065835717cbd3a88f`.
- [Actions run 47649808718](https://github.com/zuizui0223/batter/actions/runs/47649808718), job `146083000714`: first attempt SUCCESS.
- [Artifact 15987612986](https://github.com/zuizui0223/batter/actions/runs/47649808718/artifacts/15987612986): 102,586 bytes, 19 files; ZIP SHA-256 `ce7446378a3f04bd02b79fa935dd31b8648c6bbb2f65c9e4f829bc7b796cb8f4`.
- Authoritative CI result SHA-256: `024ac95bcf2f7b4a6db0769bdf4fd519fe1dcc28170a8d9ee236727768a69824`.
- Independent replay code SHA-256: `59718dc71f954729a26e38549f40a47016305215e763c495eaf632045c4a7da1`.

Inputs are B58V artifact15977111477 (SHA-256 `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1`) and completed B60D artifact15986724165 (SHA-256 `4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8`). Source ZIP/member hashes and CRCs, all 18 B60E output-manifest entries and all 20 B60D entries pass.

The main implementation replays **6,483 B60D values, including 6,017 numeric values**, with maximum absolute difference 1.1102230246251565e-16. It retains the original source/projection/normalization keys, per-area and group errors, and full focal composition contrast.

The separate implementation imports no main analysis module and uses standard-library scalar sums and independent CSV parsing. It checks **27,252 values, including 21,265 numeric values**, all 696 fixed12 forecast rows, 324 genus-model rows, 162 genus-gain rows, 27 area-component rows, six group rows, 36 genus-group rows, six genus summaries, undefined conditional h values, singleton behavior, coverage and signed shares. Maximum absolute difference is 1.7763568394002505e-15 and maximum scaled difference is 4.1841326429601957e-16. All comparisons PASS.

The largest saved chain/product/gain identity residual across aggregation levels is 1.5092094240998222e-16. The full four-component mean identity residual is 4.336808689942018e-19. Singleton within/product gain is exactly zero, support-transition gain is exactly zero, and no component clipping was used. The raw within-loss minimum is zero. Local and CI numerical results are identical; only the expected workflow-commit receipt differs.

## 5. Saved decision and scope

1. **Retain the descriptive resolution finding:** most of the known conditional composition gain is assigned to congeneric species allocation after separately accounting for genus proportions and overlap weights.
2. **Retain heterogeneity:** positive congeneric allocation is concentrated in Artibeus and Carollia; Glossophaga and Sturnira have adverse mean contributions. Do not generalize the positive direction to every genus.
3. **Keep the inferential boundary:** the 72.0% figure is a share of a known net error reduction, not a new 72% accuracy improvement, ecological variance explained, a significant genus-controlled effect, or independent food-identity evidence. The unsupported B58H identity null is not overturned.
4. **Close B60E:** exact accounting, full signed genus/group values, independent replay and decision are preserved. The broad result still has only six informative groups against the unchanged minimum of eight. Additional partitions of these same rows do not add independent geography.

The weights describe regional marginal mapped range proportions, not measured abundance or joint local occurrences. Genus labels are taxonomic categories rather than phylogenetic branch-length controls. No new wing-Q, foliage, height, nectar, causal or evolutionary test was performed. Model/area/taxon selection and main-branch state are unchanged.
