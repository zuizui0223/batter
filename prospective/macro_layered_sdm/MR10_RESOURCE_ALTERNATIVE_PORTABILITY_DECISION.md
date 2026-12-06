# MR10 decision — documented resource-covering alternatives

2026-12-06 JST. Protocol frozen at `9e4edfdaa8d8a3b4dd397fc4352c9298c59b02d7`; parent MR9 result `36a4874adcd38c80551e95eecf67556bcaf22370`.

## 1. Decision and current project state

MR10 is complete as a descriptive, fixed-pool analysis. Regional resource differences can change the top-alternative set, but a low frequency of disjoint coverage maximizers does **not** establish stable rankings or interchangeable biological functions. Under directed focal-resource coverage, set-valued ties often leave a shared optimal alternative in the two areas. Which tied alternative is selected matters materially to the recorded-resource loss.

The principal result is therefore about **existence of a shared best coverage alternative**, conditional on recorded resources, common candidate pools and score discrimination. It is not an all-region replacement ranking, a predictive model, or a demonstration that a species can compensate for another species' loss.

The evidence chain is now: MR8 exposes geographic patterns in paired wing/resource descriptions; MR9 separates resource context from changing pair composition and weighting; MR10 determines whether fixed-pool documented-resource maximizer sets change. These are distinct estimands and their numerical magnitudes are not interchangeable. All prior gates on morphology effects, functional equivalence and predictive validation remain closed where they previously failed.

## 2. Primary coverage result and the role of ties

For focal species i and alternative j, K is the number of locally listed, documented food taxa shared with j divided by the number listed for i. Both local lists must be nonempty. Candidate pools and external reference diets are fixed **inside each two-area comparison**. A unit requires at least two alternatives and varying scores among alternatives at both endpoints to be informative. All-zero or flat-positive cases are retained in the audit and are not counted as stable preferred choices.

The strict-switch event requires disjoint top sets. Best-case transfer loss selects the most favorable member of the source-area top set in the destination, then compares its score with the destination maximum. Uniform-tie loss selects tied source maximizers with equal probability. Both reported losses average the two transfer directions. These are score losses, not observed choice or fitness losses.

| Population | Candidate → ≥2 alternatives → informative | Focal species / strata | Original candidate weight retained | Strict switch | Best-case loss (pp) | Uniform-tie loss (pp) |
|---|---:|---:|---:|---:|---:|---:|
| Within / New World | 427 → 422 → 397 | 24 / 6 | 92.755% | 1.620% | 0.4968 | 3.6461 |
| Within / Old World | 204 → 132 → 125 | 5 / 3 | 44.122% | 3.636% | 0.4920 | 0.7003 |
| Archived cross / New World | 1,749 → 1,506 → 1,315 | 16 / 15 | 79.322% | 4.237% | 0.9953 | 4.0571 |
| Archived cross / Old World | 223 → 48 → 48 | 3 / 1 | 9.722% | 0.000% | 0.0000 | 0.0000 |

One case is a focal-species × area-pair comparison. Percentages use equal focal species, then equal represented broad group (within) or broad-group pair (cross) within each focal, then equal area comparisons. They are not raw event counts divided by rows. Strata are TDWG L2 groups or L2-group pairs. Cross-group results use the archived MR4 window with both broad target groups excluded from reference diets; this is a separate supplement, not an expansion to all B61B cross-group combinations.

In the New World within-group primary result, 11 of the 397 informative rows have disjoint top sets; their equal-focal weighted frequency is 1.620%. Another 93 rows change the top set while retaining at least one common maximizer; their weighted frequency is 30.745%. The remaining 293 rows have unchanged top sets. The source denominator is 427 candidate units, not only the surviving 397.

| Same 397 New World within-group cases | Unchanged top set | Changed, shared optimum remains | Disjoint top sets | Top tie at either endpoint |
|---|---:|---:|---:|---:|
| Primary focal coverage K | 67.634% | 30.745% | 1.620% | 43.921% |
| Secondary Jaccard | 67.512% | 2.766% | 29.722% | 5.266% |

The frequency of a completely unchanged top set is almost the same under K and Jaccard on this identical support. The large difference in strict switching is accompanied by many more tied K maximizers. Thus it is too broad to conclude that Jaccard rankings are generally less portable: the defensible result is that **Jaccard more often has no shared maximizer between areas on the fixed comparison support**. Jaccard answers a different question because an alternative's extra resources enlarge its denominator, whereas K does not penalize them.

For K in these same 397 cases, the conservative mean loss is 0.4968 percentage points, while the uniform-tie mean loss is 3.6461 points. The conservative value is a lower bound requiring favorable choice among ties; it must not be read as the performance of an arbitrary tied choice. A common maximizer in each pair also does not establish a single maximizer common to every area.

The preregistered descriptive threshold requiring at least 5 percentage points of K loss in **each** direction gives weighted event frequencies of 1.111% within New World and 3.888% in the archived New World cross-group supplement. The threshold was not ecologically calibrated and is not evidence of meaningful fitness or compensation effects.

## 3. Sensitivity, geographic support and concrete cases

The representative subset requires at least three common alternatives, at least three focal local recorded resources at each endpoint, and informative scores at both endpoints. The original thresholds were retained even when a subset is empty.

| Population | Cases / focal species / strata | Original candidate weight retained | Strict switch | Best-case loss (pp) |
|---|---:|---:|---:|---:|
| Within / New World | 317 / 21 / 6 | 62.259% | 1.058% | 0.1049 |
| Within / Old World | 64 / 5 / 2 | 27.946% | 0.000% | 0.0000 |
| Archived cross / New World | 1,025 / 14 / 15 | 54.482% | 6.034% | 1.3491 |
| Archived cross / Old World | 0 / 0 / 0 | 0.000% | unsupported | unsupported |

New World within-group strict switching remains uncommon in this subset (1.058%), while the best-case mean loss falls to 0.1049 points. This is a different subset and weighting support, not a same-unit causal adjustment. The cross-group representative subset has 6.034% strict switching and 1.3491 points mean best-case loss. Old World cross-group representative support is absent: its 48 informative cases contain only three focal species, one broad-group pair and exactly two alternatives each. Its observed zero switching cannot be generalized to the Old World.

Original-weight retention is consequential. The primary informative subsets retain 92.755% and 79.322% of New World source candidate weight within and across groups, respectively, but only 44.122% and 9.722% in the corresponding Old World scopes. New World K informative cases with only one or two local focal resources at either endpoint have 31.412% within-group and 31.966% cross-group analysis weight. They are flagged rather than hidden.

| Population | Equal-focal strict switch | Geography-first strict switch | Geography-first best-case loss (pp) |
|---|---:|---:|---:|
| Within / New World | 1.620% | 2.500% | 0.4022 |
| Within / Old World | 3.636% | 3.175% | 0.4295 |
| Archived cross / New World | 4.237% | 11.258% | 2.7570 |
| Archived cross / Old World | 0.000% | 0.000% | 0.0000 |

The geographic weighting changes the archived New World cross-group event rate from 4.237% to 11.258%. That sensitivity must remain visible: the result describes the chosen balance over species and geography, not a uniquely defined global switching probability. No confidence intervals or significance tests based on repeated rows are reported.

Illustrative recorded-resource cases, selected only to make the event definition concrete:

- For **Artibeus jamaicensis**, the common seven-alternative pool in Mexico Central versus Mexico Southeast has **Carollia perspicillata** as the central-area maximizer and **Artibeus lituratus** as the southeast-area maximizer. Transferring the central maximizer southeast loses 11.111 recorded-coverage points; transferring the southeast maximizer centrally loses 6.250 points. The focal local counts are 16 and 27. This case meets the representative criteria.
- For **Rhinophylla pumilio** in Brazil Southeast versus Brazil North, disjoint coverage maximizers occur with focal local counts 1 and 6. This case is explicitly excluded from the representative subset. A single local recorded food taxon makes coverage increments coarse; its large score change cannot be read as a large measured ecological effect.

All per-species results, both directional losses, top sets and alternative-level scores are preserved in the CSVs. Illustrative cases are not additional independent replicates or a selected inferential test.

## 4. Wing reference and boundaries of the conclusion

Measured-wing restriction is a secondary domain with smaller candidate pools. New World informative K support is 259 within-group cases from 10 focal species and 1,052 archived cross-group cases from 8 focal species. The fixed wing-distance minimizer set is saved with its overlap with each resource-maximizer set. This is an identity reference inside that domain's exact pool; its difference from the resource optimum is not independent predictive validation, and contrasts with the all-resource domain do not isolate a morphology effect.

The data describe documented feeding references intersected with native plant checklist opportunities. They do not directly observe actual local diet composition, vertical foraging, abundance, resource limitation, competitive displacement, persistence, recruitment, seed dispersal equivalence, or compensation after species loss. More broadly or more completely documented alternative diets can cover more focal taxa. The design does not control recording effort or list degree, and neither K nor Jaccard establishes measured functional equivalence of food items.

No new model, source-data search, permutation null, p-value, trait-effect test or weakened inference gate was introduced. Within-group reference identity is inherited from the frozen fixed-list construction and checked here through local-count/reference-size invariance; archived cross-group external food ID sets are checked directly across partners and areas within each group pair. Repeated species and geographic comparisons are dependent.

## 5. Saved outputs and reproducibility

The full reproducible package contains exact input bytes, the frozen protocol, main and rendering code, independent audit code/results, this decision, verification, all candidate/exclusion/directed-score/metric/species/summary tables, JSON and figures. See `MR10_README.md`, `MR10_RESOURCE_ALTERNATIVE_PORTABILITY_VERIFICATION.md` and `MR10_RESOURCE_ALTERNATIVE_PORTABILITY_BUNDLE.zip`. The 96-row `mr10_alternatives/summary.csv` retains both metrics, domains, lineages, scopes, weighting orders and prescribed subsets, including unsupported cells.

Scientific scoring and source exclusions were not changed after seeing outcomes. One area-audit bookkeeping field was corrected so that within-group endpoint-supported focal counts include zero-common-alternative units consistently with the candidate table; all scientific CSVs remained byte-identical. The semantic/code review passed, and independent numerical comparison is documented in the verification file. Work is saved on the existing analysis branch; main is not merged.
