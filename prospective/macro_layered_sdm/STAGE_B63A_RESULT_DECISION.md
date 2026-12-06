# B63A executed decision — observed regional diets expose incomplete singleton portfolios

2026-12-06 JST.

**Decision: HELD_REGION_DIET_PORTFOLIO_INCOMPLETENESS_CONFIRMED_ON_OBSERVED_SUPPORT.** Four of 31 New World singleton bat × L3 targets have qualifying held-out accepted diet records; all four contain additional plants listed as native in their target L3. They cover 19.8559% of the original B62 singleton exposure. The other 27 targets remain unvalidated. This is a reference-disjoint validation within the same compilation, not a new independent field dataset.

B62A/B scenario calculations remain correct for their documented graphs. Their singleton identities and hypothetical complete-food-loss fractions must not be promoted to actual indispensable foods, real dietary dependence, extinction vulnerability or conservation priority. The present audit does not recompute B62 risks.

## Execution and reproducibility

- Frozen protocol commit: [4477b1e549f126f42f4f7ac29831909a10caab22](https://github.com/zuizui0223/batter/commit/4477b1e549f126f42f4f7ac29831909a10caab22), before target-area held-out diet intersections.
- Code/workflow commit: [1ccaaa9eb46cafab841de1b1d18c15d052b14760](https://github.com/zuizui0223/batter/commit/1ccaaa9eb46cafab841de1b1d18c15d052b14760).
- [Run47643245145](https://github.com/zuizui0223/batter/actions/runs/47643245145), job146062205129: success.
- Artifact15984957610, b63a-held-region-observed-diet, 160894 bytes, SHA256 2150444421fda1d58da629ad9571d15948624d0ed2810d7de9c635297c11aa55.
- All nine remote output members are byte-identical to the local run.
- Verified all six pinned source archive hashes; the 1840-row strict raw extraction; all 283 archived New World area-bat external and local plant sets; all 368 B62B plant-identity loss values, including all 13 positive sole-plant identities; the original 1691/1446 primary cell rosters and singleton exposure sums.
- Seven targeted synthetic checks protect missing-data, duplicate-reference, native-scope and positive-record decomposition behavior.
- Separate reviewers found no source-join, reference-separation or weighting blocker. An independent implementation using the original ZIP tables and Python standard library reproduced all four singleton cases without importing the B63 code. Independent evidence-ledger aggregation reproduced all headline denominators and transfer coverage.

The unchanged source list gates are >=3 accepted plant IDs with native distribution information, >=80% original-name coverage, and >=2 external references. Whole references touching the focal L2 were excluded from prediction using all original interaction/site links. Validation requires a uniquely assigned focal L3 and original Precision=Precise. No fuzzy plant/bat matching, missing trait imputation, response-dependent threshold change or statistical effect fit occurred.

## 1. Singleton endpoint: every frozen candidate retained

The New World candidate universe contains 31 bat × L3 units, 11 nominal bat taxa, 19 L3 areas and five L2 groups. Qualifying accepted-plant records cover four units, two bat taxa, four L3 areas and two L2 groups, across ten source references. Both pairs of regions share their respective bat's external training list; they are not four independent broad-region replications.

| Bat | L3 | Frozen sole plant | Additional accepted plants observed | Of these, native in target L3 | Held-out references |
|---|---|---|---:|---:|---:|
| Sturnira lilium | BZL — Brazil Southeast | Solanum symmetricum | 26 | 24 | 6 |
| Sturnira lilium | BZS — Brazil South | Solanum symmetricum | 2 | 2 | 2 |
| Chiroderma villosum | COS — Costa Rica | Ficus crocata | 3 | 3 | 1 |
| Chiroderma villosum | PAN — Panama | Ficus crocata | 6 | 5 | 1 |

The 37 unit-plant links comprise 34 native-list links and three with no current checklist listing in that L3. These are 37 bat × region × plant links, not necessarily 37 different plant species. **All 37 are absent even from the full external plant list before native filtering.** Thus these singleton omissions are specifically gaps in geographic transfer of external diet records; relaxing the native filter alone cannot repair these four portfolios.

None of the four predicted sole plants is re-observed in the qualifying records. That absence is not evidence that the bat does not use the predicted plant. The positive additional native-use records establish incomplete regional portfolios; they do not establish simultaneous resource availability or substitution after plant loss.

### Original B62 exposure denominator

The original singleton exposure is 0.11532483920868569. The four observed units contribute 0.022898769266915017, giving 19.8558866% coverage of that exposure. This is the weight assigned to documented singleton portfolios in the B62 scenario, not a proportion of natural populations, individuals, true diets or real extinction risk. The remaining 80.1441% of singleton exposure is unvalidated.

All 27 other primary singleton units have no admissible observation in the precise-site scope. In the all-unique-site sensitivity, the same four units have accepted records; one additional unit has unresolved records only. Preserve both as unknown rather than treating missing observations as confirmation.

### Reference repetition and observation method

In the precise-site scope, two units have at least two held-out references, and both contain native alternatives. These are the same S. lilium in two Brazilian L3 regions within one L2 group. Only Brazil Southeast contains the same alternative accepted plant in multiple references; five alternative plants satisfy that criterion there. Brazil South's two plants each come from a different reference.

The 42 deduplicated unit-plant-reference evidence rows consist of 41 source rows labeled Feces collection and one Direct observation. Describe these as regional diet-use records, principally fecal evidence; do not claim every plant was observed being eaten at a measured feeding location. Full paper texts were not independently reassessed in B63A; the method and citations are the original NeoBat metadata.

Examples with exact raw identifiers:

| Area / bat | Source ID | Reference / site | Accepted native food plant |
|---|---|---|---|
| BZL / S. lilium | BPI0032 | BPR003 / BPA003 | Cecropia hololeuca |
| BZS / S. lilium | BPI1733 | BPR101 / BPA114 | Maclura tinctoria |
| BZS / S. lilium | BPI1844 | BPR110 / BPA133 | Solanum sanctae-catharinae |
| COS / C. villosum | BPI1567 | BPR089 / BPA102 | Ficus cahuitensis |
| PAN / C. villosum | BPI2463 | BPR166 / BPA197 | Ficus insipida |

Original source papers for these rows are respectively Aguiar & Marinho-Filho 2007; Mikich 2002; Muller & Reis 1992; Lopez & Vaughan 2007; and Wendeln, Runkle & Kalko 2000. Full citation strings, sites, original names, accepted IDs and raw IDs are preserved in B63A_SINGLETON_PRIMARY_EVIDENCE.csv.

## 2. Broader positive-portfolio context

This was a prespecified descriptive context, not a new fitted ecological effect. It uses all positive bat × L3 portfolios that enter B62 primary cells.

| Quantity | Precise-site primary | All unique-site sensitivity |
|---|---:|---:|
| All frozen units | 274 | 274 |
| Units with accepted held-out records | 47 | 59 |
| Bat taxa / L3 / L2 among these units | 14 / 13 / 5 | 15 / 16 / 6 |
| Original B62 exposure represented | 17.5058% | 24.0193% |
| Units with additional observed plants | 44 / 47 | 56 / 59 |
| Units with additional native plants | 42 / 47 | 53 / 59 |
| Mean observed-set coverage, native-filtered prediction | 17.0386% | 15.0641% |
| Mean observed-set coverage, full external list | 21.4297% | 20.3955% |

Coverage is calculated within each bat × L3 as the fraction of its observed accepted plant set included in the prediction, then averaged equally over testable units. It is not precision, complete true-diet recall, measured resource abundance, plant absence accuracy or a survival probability. Original-exposure conditional weighting in the primary gives 17.4310% and 19.3126%, respectively.

The primary's 279 distinct observed unit-plant links partition exactly:

| Prediction relationship | Links |
|---|---:|
| Included in native-filtered prediction | 46 |
| In full external list but excluded by native filter | 16 |
| Absent from full external list | 217 |
| Total | 279 |

Of the 217 absent-external links, 190 are native-listed in the focal L3, five current-but-not-native and 22 lack a current listing. Hence source-list transfer omissions also dominate this observed subset; the result is not explained only by introduced foods or by the native filter.

223 of 274 units have no admissible precise-site observations; four more have source records but no accepted species-level plant identification. These remain unvalidated. Two-reference sensitivity retains 20 testable units, all with native observed misses; this still describes a selected observed subset rather than global diet completeness.

## 3. Old World scope retained as unscored

The same frozen primary-cell reconstruction contains 107 Old World positive portfolios and two singleton units, belonging to two bats in one L3 / one L2, with singleton exposure 0.02098765432098765.

Existing Aziz/B59C source geography maps country-region labels to possible L2 groups. It does not provide source-confirmed local L3 assignments. Status remains NOT_SCORED_L3_GEOGRAPHY_UNRESOLVED. No country record was assigned to an L3 merely because it lies in a possible L2. No old/new rate comparison is made.

## 4. Consequence for the macroecology and 3D SDM project

Retain B59 mapped-range prediction results as their separate endpoint. B63 tests transfer of actual documented food-use links; prediction of a bat's mapped range and reconstruction of its realized regional diet are different targets.

Apply these admission decisions now:

1. B62 fixed-graph loss calculations: retain as conditional scenarios and source diagnostics.
2. B62 singletons, plant rankings and complete-list loss fractions: do not admit as empirically validated ecological dependency, extinction-risk, functional replacement or conservation-priority layers.
3. B63 positive regional diet links: retain with source/region/precision provenance for calibration support; unresolved and unobserved links remain unknown.
4. WCVP native/current presence: retain as botanical-region checklist membership; it does not establish resource occurrence within a range-grid cell, crop abundance or feeding access.
5. Three-dimensional resource access: remains unidentified without linked resource-presentation/height and bat-use evidence. Prior wing support stops remain unchanged.

The main goal is now a resource-use layer with explicitly supported regional links and documented uncertainty. The next evidence requirement is source-independent, spatially matched resource availability/presentation and repeated bat-use observations. Do not add further proxy-only deletion scenarios, lower trait support gates, or insert held-out food links back into a purportedly independent B62 prediction. A future model may use observed links for fitting only under a new, separately held-out validation design.

## Durable records

B63A_RESULT.json retains the complete machine-readable results and all nine output-member hashes. B63A_SINGLETON_PRIMARY_READOUT.csv retains all 31 targets, including the 27 unvalidated units. B63A_SINGLETON_PRIMARY_EVIDENCE.csv retains all 42 primary singleton unit-plant-reference rows and their raw provenance. B63A_RESOURCE_USE_GATE.json records the model-admission decisions. Full source admission and both-scope portfolio/evidence tables are in the pinned workflow artifact.

Main branch unchanged.

## B63B follow-up — 2026-12-06 JST

[B63B](STAGE_B63B_RESULT_DECISION.md) tested whether plant-genus lists identify the correct bat better than swapping lists within a held-out source/site. On90 pair-site rows/14 bats/26 sources/four L2 groups, genus coverage was75.5641% correct versus74.3520% swapped (difference+1.2121 percentage points). Two groups were positive,one zero,one negative; omitting group80 reverses the sign. Broad genus coverage alone is not admitted as a stable species-specific resource niche. The296 observed bat×region×food links are retained with original source provenance in B63B_SUPPORTED_REGIONAL_FOOD_LINKS.csv. B63A's dependency and height/access restrictions remain; B63B_RESOURCE_USE_GATE.json records the newer operational decision.

