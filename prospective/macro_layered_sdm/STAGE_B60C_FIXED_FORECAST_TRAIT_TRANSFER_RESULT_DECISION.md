# B60C — Fixed-forecast regional wing-trait transfer: result and decision

Completed 2026-12-06 (Asia/Tokyo). **Primary broad transfer claim: SUPPORT_STOP.** The fixed saved-forecast benchmark shows descriptive improvement in all three prespecified aggregate errors, including wing Rao Q; six informative geographic groups remain below the frozen minimum of eight. No model was refit and no inferential p-value or confidence interval was calculated.

## Result that advances the ecological question

Strict externally documented fruit-resource information improves the regional mapped-mass prediction substantially, and improves normalized species composition and measured wing-trait diversity more modestly in this fixed subset. For the fixed 12-species cohort, **60.8549% of the projected species-MSE gain comes from geography with zero observed mapped weight**; the remaining 39.1451% comes from nonempty geography. The corresponding raw-forecast gain fraction is 65.3524%.

This decomposition locates where prediction improves; it does not by itself distinguish mass adjustment from species redistribution. The separate composition and wing-Q endpoints show favorable average changes among nonempty regions. These are conditional regional summaries from reused range maps and forecasts. They establish neither local coexistence nor a resource-mediated causal or vertical mechanism.

## Frozen comparison and support

CF and CFR are the saved B58H strict held-level2 predictions. CF includes the retained environmental/forest controls and foliage entropy; CFR additionally includes the strict resource fraction constructed after excluding every interaction reference touching the held group. The only new processing is a common `clip(raw,0,1)` followed by the aggregate definitions fixed in the protocol.

| Population / denominator | Species | Areas | Held level2 groups |
|---|---:|---:|---:|
| Original fruit predictions, varying eligible roster | 14 | 58 | 11 |
| Fixed composition roster represented in every held area | 12 | 58 | 11 |
| Fixed measured-wing roster | 8, from 5 genera | 58 | 11 |
| Nonempty composition and informative wing evaluation | 12 / 8 respectively | 27 | 6 |
| Observed-roster-empty areas, retained in mapped-mass endpoint | Same fixed rosters | 31 | Present in 6 groups, including mixed group 85 |

The eight measured-wing taxa are Artibeus jamaicensis, A. lituratus, Carollia brevicauda, C. perspicillata, Chiroderma villosum, Glossophaga soricina, Sturnira lilium, and S. ludovici. Carollia castanea and Vampyriscus nymphaea were excluded from the fixed composition roster because their saved predictions are incomplete in group 80. No species was selected by its prediction error.

Natural-log AR and WL_N_m2 were standardized with the complete immutable 264-species source, using population SD. Their means were 1.8626124993202806 and 2.278417998267712; SDs were 0.16210985101714137 and 0.5023034031866294. The distance is the mean squared standardized difference across the two axes; Q is the double weighted sum of this distance. It equals twice the mean per-axis weighted variance.

Wing taxa represent 8/12 fixed-cohort species and 8/14 original-cohort species. Among the 27 nonempty areas in six groups, their observed mapped-weight coverage of the fixed 12-species roster averages 84.6353%, with equal groups then equal areas. Relative to all 14 species, the separately available denominator covers only 22 nonempty areas in five groups and gives 79.9936%. These are different support sets and are not pooled.

Nectar remains support-only: seven complete-forecast species, five with measured wings, 44 areas/10 held groups, 20 observed-nonempty areas and 19 multi-species areas in six groups. No new nectar endpoint or fruit–nectar comparison was scored. Complete EO/CD support in these fruit and nectar prediction cohorts is zero.

## Prespecified descriptive aggregate errors

Within each eligible level2 group, areas receive equal weight; eligible groups then receive equal weight. Positive gain means CF error minus CFR error. Relative reduction is relative to CF within each endpoint; different error scales do not measure comparable amounts of ecological importance.

| Endpoint | CF error | CFR error | Relative reduction | Improving groups | Evaluated support |
|---|---:|---:|---:|---:|---|
| Mapped mass of fixed 12 species, squared error | 3.672058058499688 | 2.132416671549831 | 41.9286% | 7/11 | 58 areas, 11 groups |
| Fixed-12 normalized composition, squared Hellinger distance | 0.1188778733150581 | 0.10702460552293162 | 9.9710% | 4/6 | 27 areas, 6 groups |
| Fixed-8 regional measured-wing Rao Q, squared error | 0.003927436441298626 | 0.003583199932833904 | 8.7649% | 4/6 | 27 areas, 6 groups |

The focal wing-Q error decreases in groups 80, 83, 84 and 85, and increases in 79 and 82. Composition improves in 80, 82, 84 and 85, and worsens in 79 and 83. Thus the two endpoints do not improve in precisely the same geography.

Deleting each held group in turn preserves the positive mean gain for every endpoint:

| Endpoint | Full mean gain | Range of means after deleting one group |
|---|---:|---:|
| Mapped mass | 1.5396413869498569 | 0.40520172725198533 to 1.9013297322850824 |
| Composition | 0.011853267792126488 | 0.0029769738257067165 to 0.02081913040666245 |
| Wing Q | 0.00034423650846472235 | 0.00007129549016937493 to 0.00046432485131715133 |

These deletion ranges describe sensitivity to a held group and are not confidence intervals. Group 85 contributes the largest absolute mass and wing-Q errors and gains. No geographic replicate is created by counting extra species, species pairs, areas, or interaction records.

## Empty versus nonempty geography

The decomposition uses exactly the fixed 12-species roster and retains all 11 groups and each group's all-area denominator in both contributions. Each row's contributions therefore add to the full error without changing weights.

| Forecast treatment / stratum | CF MSE contribution | CFR MSE contribution | Gain contribution |
|---|---:|---:|---:|
| Projected, all geography | 0.07487877711639693 | 0.054573278188572466 | 0.02030549892782446 |
| Projected, mapped-empty | 0.024318072095220234 | 0.011961181575094775 | 0.012356890520125462 |
| Projected, nonempty | 0.05056070502117669 | 0.04261209661347769 | 0.007948608407699002 |
| Raw, all geography | 0.08238445138068284 | 0.05937720770027706 | 0.023007243680405784 |
| Raw, mapped-empty | 0.03023287156954976 | 0.015197081943607138 | 0.015035789625942623 |
| Raw, nonempty | 0.05215157981113308 | 0.044180125756669915 | 0.007971454054463162 |

The full fixed-roster projected species-MSE reduction is 27.1178%; its raw reduction is 27.9267%. These values use a different roster from the original 14-species, varying-eligibility B58H result and do not replace it.

## Projection and interpretation limits

The unbounded original predictions require material postprocessing: among the fixed-12 roster's 696 species-area values, CF has 178 values below zero and 34 above one; CFR has 201 below zero and 18 above one. In the wing roster's 464 values, corresponding counts are 111/32 for CF and 120/17 for CFR. The full per-roster counts, fractions, removed upper mass and added lower mass are saved in `projection_audit.csv`.

No observed-nonempty area has zero projected total under either model for either roster. Hence no normalized endpoint was lost to prediction degeneracy and no uniform or pseudocount replacement was needed. Observed-zero areas remain undefined for normalized composition and Q, and remain included in the mass and MSE decomposition outputs.

The aggregation describes **regional trait composition weighted by marginal mapped range fractions**. The sum of those fractions is the mean mapped richness of the fixed subset across underlying quality parent cells. Its normalized Q is not the average of cell-level Q: two taxa contributing to an area's Q need not occupy the same cell. The forecasts are not calibrated occurrence probabilities or abundance estimates. Botanical food occurrence is coarse and does not measure local available food, foraging height, or resource consumption.

The folds reuse overlapping training areas, references and botanical data. B58H's strict species-identity null remained unsupported; CF–CFR differences alone do not establish portfolio specificity. B60C adds no independent foliage-entropy test, no actual bat-height calibration, and no rescue of B60A/B60B decisions.

## Execution and independent verification

All repository changes are on `prospective/macro-foliage-richness-20261206`.

- Frozen protocol commit: `f07893a726bbcd9923d6681cec49bf853646dce7`, protocol SHA-256 `eabd997db0cda558dcc24a69bfd2bc4455d30f0812720b78ad3766ebef6486fc`.
- Frozen analysis commit: `b176710ed713d596dd9c6ecedc4f067318484cb2`, source SHA-256 `9584b4a722ae896ee6df4e716ccc9efab96f9885433c13a56cb31ee385183262`.
- Workflow commit: `1ae5c2c8f304727a345fa4a585cf29cf70259c23`.
- [Actions run 47646984684](https://github.com/zuizui0223/batter/actions/runs/47646984684), job `146074060523`: first attempt SUCCESS.
- [Artifact 15986602221](https://github.com/zuizui0223/batter/actions/runs/47646984684/artifacts/15986602221): 124,417 bytes, 18 files; ZIP SHA-256 `6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223`.
- Authoritative CI `result.json` SHA-256: `cddd7513004cdee9b64c8a7905b61cb522346065645e75cdd84e80956fb7fd6f`.

The source archive SHA, member SHA values, ZIP CRC and all 17 output-manifest entries pass. Original B58H raw MSE replays exactly in the main implementation: fruit CF 0.07663399414871137 → CFR 0.05584535537254107; nectar CF 0.0667021553377426 → CFR 0.05322923449802326. These are provenance checks, not newly scored nectar effects.

The independent replay imports no main-analysis code and uses standard-library scalar arithmetic, explicit taxon-pair loops, and independent CSV parsing. It verifies 26,652 values, including 18,805 numeric values, covering 58 area rows, 33 group rows, 66 decomposition rows, projection audits, coverage, source scales and the original hierarchy. Maximum absolute residual is 1.4210854715202004e-14; maximum scaled residual is 1.909024872911408e-15. The independent Q/variance identity residual is 8.326672684688674e-17. All comparisons PASS.

The main pair/variance identity residual is 8.326672684688674e-17 and decomposition additivity residual is 6.938893903907228e-18. Local and CI numerical results are identical; only the expected workflow-commit receipt differs. No random draws or model fits were performed.

## Saved decision

1. **Retain the descriptive finding:** strict-resource-augmented saved predictions improve regional mapped mass, normalized composition, and measured-wing Q within the fixed supported subsets.
2. **Retain the attribution:** approximately 61% of the fixed-roster projected species-MSE gain comes from mapped-empty geography; composition and Q require their separate nonempty-area checks.
3. **Do not adopt a broad FD-transfer claim:** only six informative held groups are available, below the eight-group rule fixed before scoring. No effect-sized threshold or alternative cohort was introduced after seeing results.
4. **Close B60C:** protocol, runnable analysis/workflow, authoritative result, per-area/group values, independent replay and decision are preserved. A future broad transfer test requires additional geographic support and measured-trait coverage; rearranging these same rows does not provide it.
