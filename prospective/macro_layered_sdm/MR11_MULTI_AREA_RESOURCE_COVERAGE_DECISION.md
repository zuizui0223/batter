# MR11 decision — one fixed candidate across multiple supported areas

2026-12-06 JST. Frozen protocol commit: 3756b01bcc1e60e1d25926a0ace331ea0b776112. Parent MR10 result: 64733d15b984ba1afffdffed42273cc99fd5e01c.

## 1. Decision and place in the project

MR11 is complete as a descriptive multi-area extension of MR10. Among candidates supported in **every source area within an L2 cohort**, a single candidate attains each area's maximum recorded focal-resource coverage in 49 of 52 informative New World cohorts, corresponding to **93.0% under equal-focal weighting**. Old World support is only 8 cohorts from 5 focal species and 2 L2 groups; 7 have a joint maximizer, with 90.0% analysis weight.

This answers the MR10 logical gap directly: a shared maximizer in a pair of areas need not imply a shared maximizer over all areas. In the observed informative MR11 cohorts, no case has intersecting maximizer sets for every pair but an empty intersection across all areas. Every observed failure of a joint optimum is already visible as at least one disjoint area pair when that pair uses the same MR11 pool.

The conclusion is conditional on the **globally common pool inside each focal-species × L2 cohort**. Each area's benchmark maximum is computed in that pool, not in the full area-specific partner list. The common pool can be much smaller than the union of locally available partners. MR11 therefore does not establish that a single candidate matches every area's unrestricted best partner. Candidate pools and reference diets can also differ across cohorts; no single species is asserted to be optimal throughout a focal's complete distribution.

The current evidence chain is MR8 geographic description → MR9 separation of resource context and changing pair composition → MR10 paired-area maximizer portability with ties → MR11 multi-area consistency of a fixed candidate. No previous successful analysis was rerun, and no failed morphology, functional-equivalence or predictive-validity gate is reopened.

## 2. Main numerical result, absolute coverage and support

The source roster contains all 78 New World and 29 Old World focal-species × L2 cohorts with any resource-supported B61B pair. For each cohort, every source area is retained. Resource-domain common partners are the intersection of partner sets over these areas. The wing domain retains the exact same source cohorts and areas and narrows only the partner sets; missing wings can produce an empty pool.

Structural support requires at least 3 source areas and at least 2 common candidates. Metric informativeness additionally requires at least 3 areas where candidate scores vary. Flat areas remain in all intersections and loss averages. Primary K is shared local recorded food taxa divided by focal local recorded food taxa. Integer shared counts determine K top sets.

| Lineage | Source → rankable → informative cohorts | Focals / L2 groups | Joint-optimum cohorts, raw | Joint-optimum weight | Minimum mean loss (pp) | Mean cohort minimax loss (pp) |
|---|---:|---:|---:|---:|---:|---:|
| New World | 78 → 56 → 52 | 20 / 6 | 49 / 52 | 93.000% | 0.2856 | 1.0042 |
| Old World | 29 → 8 → 8 | 5 / 2 | 7 / 8 | 90.000% | 0.4087 | 2.0000 |

The percentages weight focal species equally, then represented L2 groups equally within each focal. They are not raw row percentages: 49/52 is 94.23%, whereas the registered weighted estimand is 93.00%. A cohort is not an independent replicate, and neither lineage is generalized to a global species population.

For each candidate, the area-specific loss is the maximum K within the common pool minus its own K. The minimum-mean objective minimizes the equal-area average loss; the minimax objective minimizes the largest area loss. They can select different species. The final column above averages each cohort's minimax value using cohort weights. It is **not** an upper bound of 1.0042 points for every New World cohort.

| Lineage | Mean local optimum K in common pool | Best fixed mean K | Original weight retained | Rankable weight retained |
|---|---:|---:|---:|---:|
| New World | 77.374% | 77.088% | 60.000% | 90.452% |
| Old World | 46.367% | 45.958% | 23.611% | 100.000% |

Zero regret means attaining the best score among the retained common candidates; it does not mean complete resource coverage. In the primary New World result, the locally selected common-pool optimum averages 77.374% coverage and the best fixed candidate averages 77.088%. In the Old World they are 46.367% and 45.958%. These are fractions of recorded resource taxa, not feeding frequency, energy intake, ecological performance or measured compensation.

The New World top-set composition is 56.167% fully unchanged sets, 36.833% changing sets that retain a joint maximizer, and 7.000% without a joint maximizer. Thus the 93.0% joint-optimum result is not evidence that the entire ranking or top set is stable. Candidate identities and every local top set are saved.

Original source-weight retention is 60.000% in the New World and 23.611% in the Old World. Among structurally rankable source weight, retention is 90.452% and 100.000%. These denominators are reported separately; rankable retention does not undo earlier geographic/common-pool attrition. New World cohorts having only one or two focal resources in at least one area carry 41.250% of the primary analysis weight.

## 3. Complete set of observed primary exceptions

All four informative resource-K cohorts without a joint maximizer are listed below. The companion exception figure displays all their common candidates and source areas; no failed cohort is omitted.

| Focal / L2 | Areas / common candidates | Minimum-mean candidate | Minimum mean loss (pp) | Minimax candidate | Minimum worst loss (pp) | Representative support |
|---|---:|---|---:|---|---:|---|
| artibeus lituratus / 82 | 4 / 8 | carollia perspicillata | 0.8621 | carollia perspicillata | 3.4483 | yes |
| carollia perspicillata / 84 | 5 / 5 | glossophaga soricina | 6.8664 | glossophaga soricina | 13.6364 | yes |
| rhinophylla pumilio / 84 | 4 / 8 | carollia brevicauda | 4.1667 | carollia brevicauda | 16.6667 | no |
| cynopterus sphinx / 40 | 8 / 2 | rousettus leschenaultii | 4.0865 | pteropus giganteus | 20.0000 | no |

For **Carollia perspicillata** across the five supported Brazilian areas, 5 candidates remain in the common pool. Glossophaga soricina minimizes both objectives. Its mean K is 23.299%, compared with 30.165% for area-specific maxima within the same pool, a 6.8664-point mean gap. Its largest area gap is 13.6364 points. Thus the small across-cohort average loss coexists with a tangible documented-resource mismatch in a particular focal-region cohort.

For **Cynopterus sphinx** across 8 supported areas in L2 group 40, only Pteropus giganteus and Rousettus leschenaultii remain common. Rousettus minimizes average loss (4.0865 points) but has a maximum area loss of 25.0 points. Pteropus minimizes maximum loss (20.0 points) while its mean loss is 5.3571 points. These are two distinct choices and cannot be combined into the performance of one species. Taxon names follow the frozen source nomenclature.

The Rhinophylla pumilio cohort includes a source area with only one recorded focal resource; it remains in the primary audit but fails the representative sensitivity. The Artibeus lituratus and Carollia perspicillata exceptions meet the representative criteria.

## 4. Prespecified sensitivities and interpretation

Representative support additionally requires at least 3 common candidates and at least 3 local focal recorded resources in **every** source area. No area was removed to meet these conditions.

| Lineage | Representative cohorts / focals / groups | Joint-optimum weight | Minimum mean loss (pp) | Mean cohort minimax loss (pp) | Original weight retained | Best fixed mean K |
|---|---:|---:|---:|---:|---:|---:|
| New World | 36 / 12 / 5 | 96.667% | 0.1288 | 0.2847 | 31.000% | 68.224% |
| Old World | 2 / 2 / 2 | 100.000% | 0.0000 | 0.0000 | 10.417% | 51.839% |

The representative New World result still has a joint optimum for 96.667% of analysis weight, but covers only 12 focal species and 31.000% of original source weight. Its best fixed mean coverage is 68.224%; this subset is not a same-cohort adjustment of the primary 77.088% value. Old World representative support consists of only two cohorts and cannot establish broad geographic stability.

Under geography-first weights, the primary joint-optimum proportions are 95.455% New World and 87.500% Old World. Requiring every area to be score-varying gives 51 New World cohorts with 92.632% joint-optimum weight and 7 Old World cohorts with 100%. The latter excludes the sole Old World no-joint cohort because two of its eight areas are flat. The primary analysis correctly retains that cohort and those flat areas.

| Identical New World support: 52 cohorts | Identical top sets | Changing sets with joint optimum | No joint optimum |
|---|---:|---:|---:|
| Primary coverage K | 56.167% | 36.833% | 7.000% |
| Secondary Jaccard | 58.250% | 5.000% | 36.750% |

The K/J comparison uses the exact same 52 New World cohorts, geographic sets and candidate pools. K joint-optimum weight is 93.000%, versus 63.250% for Jaccard. Yet fully unchanged top sets are 56.167% for K and 58.250% for Jaccard. The difference again involves tied choices retaining a common maximizer, not generally greater ranking stability under K. K rewards covering the focal's resources without penalizing extra resources of the candidate; Jaccard measures identity similarity using the union denominator. Their numerical score losses are not the same ecological quantity.

The wing-domain primary K result has 31 informative New World cohorts from 10 focal species and 5 groups, and 5 Old World cohorts from 4 focal species and 2 groups. Joint-optimum weights are 98% and 100%. The original geography and denominator are preserved, but candidate pools and selected support differ from the resource domain. These rates therefore do not isolate a wing-trait effect. Fixed nearest-wing candidate identities and their resource-score gaps are archived as a reference, without independent predictive validation.

The analysis concerns documented feeding references filtered by native plant checklist opportunities. It does not directly observe realized local diets, resource limitation, abundance, vertical use, fitness, recruitment or compensation after loss. Recording completeness, broad candidate diets and list degree can affect coverage. No observation-effort correction, materiality threshold, causal model, significance test, portfolio optimization or out-of-area prediction was added.

## 5. Saved state and reproducibility

The frozen protocol, exact inputs, main code, renderer, complete candidate/area/cohort/exclusion tables, 64 summary cells, 276 focal summaries, figures, independent recalculation, verification and manifest are saved together. The main implementation completed 37 internal check groups. A separate semantic/code review found no blocking discrepancy. Full independent numerical comparison and archive checks are recorded in MR11_MULTI_AREA_RESOURCE_COVERAGE_VERIFICATION.md.

Use MR11_README.md for reproduction and MR11_MULTI_AREA_RESOURCE_COVERAGE_BUNDLE.zip for the complete source and output package. Figures and readable summaries are also committed separately under mr11_multi_area. Work remains on the established analysis branch.
