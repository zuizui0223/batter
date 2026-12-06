# B63B executed decision — food-taxonomic coverage is high, bat-identity discrimination is weak

2026-12-06 JST.

**Decision: TAXONOMIC_COVERAGE_RETAINED_STABLE_SPECIES_NICHE_IDENTITY_NOT_ESTABLISHED.** Full external plant-genus lists cover 75.5641% of the observed foods in the primary paired comparison, but assigning the co-recorded bat's list instead covers 74.3520%. The correct-minus-swapped contrast is +1.2121 percentage points. It is positive in two held broad groups, zero in one and negative in one; omitting group80 reverses the overall sign. This does not establish a stable species-specific resource-niche layer.

The result is not evidence that real diets are identical, that no diet differences exist, or that bats can functionally replace one another. It evaluates incomplete positive diet records and set membership, not observed food preference, consumption frequency, local plant abundance, crop timing or feeding height.

## 1. Executed support and validation design

The new endpoint uses actual observed diets, rather than requiring B62 mapped multi-bat cells and a nonempty predicted local-native portfolio. The original predictor gates remain unchanged: >=3 accepted plant IDs with native-distribution information, >=80% original-name coverage, >=2 external accepted references after excluding all references touching the target L2.

Source eligibility gives 389 accepted original rows,15 bats,52 sites,51 references,14 L3 and6 L2;51 bat×L3 units. Of these, same-reference/same-SiteCode comparisons include **90 bat-pair/site rows,42 distinct bat pairs,14 species in7 nominal bat genera,26 sites,26 references,10 L3 and4 L2**. Other observed sites contribute only to the descriptive food-link layer, not invented co-sampling pairs.

Training uses all safe uniquely mapped source sites, including Not precise; held-out tests require Precision=Precise. Whole-reference geography is constructed from every raw interaction/site link. Bat and plant names retain the fixed strict mappings; no genus-only unresolved records were inserted into the genus response.

For each co-recorded pair a,b, the same observed food sets and same two external lists are used twice:
- correct: match each bat's food set to its own external list;
- swapped: match the same food sets to the other bat's external list.

Within a bat, each distinct recorded accepted plant species gets equal weight. The primary averages equally over L2, then reference, then site, then eligible bat pair. A large common genus pool can increase both correct and swapped coverage, so raw coarsening improvement is not sufficient evidence of bat-specific identity.

## 2. Primary result

| Food classification | Correct bat list | Swapped co-recorded bat list | Correct minus swapped |
|---|---:|---:|---:|
| Accepted plant species | 31.4220% | 30.3326% | +1.0894 pp |
| Accepted plant genus — PRIMARY | 75.5641% | 74.3520% | +1.2121 pp |
| Accepted plant family — descriptive | 83.8710% | 82.0051% | +1.8659 pp |

The original weights assign 16.5971% to positive genus contrasts,12.8663% to negative contrasts and70.5366% to exact-zero contrasts (numerical zero tolerance1e-12). These are weighted comparison shares, not proportions of all bats in nature. Raw pair-row counts are36 positive,20 negative,34 zero, and are not independent replicates.

Equal-reference weighting gives genus contrast +0.3033 pp; equal pair-site weighting gives +3.4666 pp. These are different estimands, not interchangeable estimates. Preserve the equal-L2 primary.

### Held-group result and sensitivity

L2 codes are the frozen WCVP/TDWG codes; no undocumented geographic label is assigned.

| Held L2 | Pair-site rows | References | Genus contrast |
|---|---:|---:|---:|
|79|1|1|0.0000 pp|
|80|23|7|+7.3323 pp|
|83|14|5|+1.3939 pp|
|84|52|13|−3.8777 pp|

Leave-one-L2 genus contrasts range from −0.8279 to +2.9088 pp. Excluding group80 yields the negative value. Group79 itself has only one pair/source, despite receiving equal group weight in the primary. Leave-one-reference contrasts remain positive, +0.1866 to +1.9647 pp; this does not repair the geographic instability.

There are four held broad groups, not90 independent replications. No p-value or iid confidence interval was computed. The earlier eight-group B58R retention-effect support stop remains unchanged and is not replaced by this new endpoint.

## 3. All frozen sensitivities retained

| Fixed sensitivity | Pair-site rows | Bats | References | L2 | Genus contrast |
|---|---:|---:|---:|---:|---:|
| Original B63A portfolio support |82|14|26|4|+0.7776 pp|
| Equal observed plant-genus weights |90|14|26|4|+0.7581 pp|
| Observed native plants only |89|14|25|4|+1.1809 pp|
| At least two observed accepted plants per bat |57|12|15|4|+2.2898 pp|
| Only plant species absent from BOTH external lists |72|12|20|4|+1.9995 pp|

In the novel-species secondary, correct genus coverage is69.9893% and swapped67.9898%. Leave-one-L2 contrasts are +0.1907 to +3.0961 pp. This is a small descriptive residual compatibility signal on its separate support, not a rescue of the geographically unstable primary result or evidence of actual functional replacement. The exact plant-species score is zero by construction in this subset.

Same nominal bat-genus comparisons:18 rows,7 distinct pairs,10 bats,12 references,3 L2; genus contrast −4.7544 pp. Different bat-genus comparisons:72 rows,35 pairs,14 bats,22 references,4 L2; +3.7149 pp. Because the support and weights differ, subtracting these is not a taxonomic/phylogenetic effect test. The same-genus result gives no basis for promoting a species-specific genus niche, and does not establish absence of true within-genus differentiation.

The plant-family contrast is also positive and larger than the genus contrast. No genus-specific signal independent of family was tested or established. Do not choose family as a new successful primary after seeing the results.

## 4. Actual regional food links retained as a usable evidence layer

Across all51 observed bat×L3 units,15 bats,14 L3 and6 L2, there are **296 distinct bat×region×accepted-food links**:

| Relationship to focal bat's full external list | Links |
|---|---:|
| Accepted plant species already in external list |62|
| Plant species absent, but its genus in external list |146|
| Plant genus absent, but its family in external list |21|
| Plant family absent |67|
|Total|296|

Of234 links involving a species absent from the external list,146 (62.3932%) involve a known genus. This demonstrates recorded use of different plant species within externally documented genera on this source support. It is not a count of234 distinct plant species or a measure of resource substitutability.

Equal-unit mean raw coverage is19.7489% for species,67.3587% for genera and75.0038% for families. These use51 bat×L3 units and equal-unit weighting, whereas the primary uses90 paired appearances and hierarchical weighting. They must not be compared as if they share one denominator. Raw coverage necessarily rises under coarsening; the paired primary above determines whether the correct bat label adds information.

B63B_SUPPORTED_REGIONAL_FOOD_LINKS.csv preserves all296 links with accepted names, plant genus/family, native/current checklist status, original reference/site/row IDs and transfer category. B63B_SOURCE_EVIDENCE.csv preserves their source-site detail and citation strings. These are positive observational records. Unrecorded links remain unknown; do not fill a global interaction matrix with zeros or infer within-grid-cell occurrence from the L3 aggregation.

## 5. Model-admission decision

- Keep the observed regional food links and source support as evidence for future calibration.
- Keep food-taxonomic coverage as descriptive information about the broad documented resource pool.
- Do not admit binary plant-genus or family list membership alone as a validated, geographically stable species-specific niche, functional redundancy, or resource-access layer.
- Keep B62 resource-loss calculations conditional on their incomplete fixed graphs; empirical indispensable-food, extinction-risk and conservation-ranking interpretations remain not admitted.
- Resource height/access, crop amount/phenology and substitution after loss remain unmeasured by these records. Prior wing/trait support stops are unchanged.

The completed work narrows the next evidence requirement: distinguishing species' realized resource use needs information beyond broad food taxonomy, with source-independent validation. The present data do not identify whether that additional information is food amount/season, measured fruit traits or access height. Do not select one mechanism from this small aggregate contrast, tune taxonomic ranks after the fact, or rerun loss scenarios as a substitute.

## Execution and integrity

- Protocol frozen before new outcome scoring: [fe4b6dafda0c33d118cf7582b8f593421c95d47c](https://github.com/zuizui0223/batter/commit/fe4b6dafda0c33d118cf7582b8f593421c95d47c).
- Initial code: ad404ee7b2591648604021d99dccabb48822877c; run47644653126 success; artifact15985637467 SHA2565e31c4dd5d74cdff7bb20b8fbf0228daf8b05d266a536a92803752b27b6c6d05.
- Review identified a latent output-handling defect: an empty fixed sensitivity would be omitted or cause KeyError. Actual data had support in all six variants, so initial estimates were valid. Commit512657111b928120fd58658758f392ee9d252208 preserves explicit NO_OBSERVED_SUPPORT for all frozen variants and adds a regression check; no scientific definition changed.
- Final [run47644880592](https://github.com/zuizui0223/batter/actions/runs/47644880592), job146067400104: success.
- Canonical artifact15985682256, b63b-regional-food-taxonomy-transfer,144912 bytes, SHA25692ed76966a3f1253639a2f89620d77072e93dc4e98612bc2a72885cd617eb453.
- All four source archive hashes, raw1840-row strict extraction, B63A369 accepted rows/47-unit exact metrics, source eligibility and90-pair support replayed.
- Eight synthetic checks cover reciprocal symmetry, absent-to-both-list species, common-pool cancellation, observed-genus weighting and empty-support reporting.
- The guard patch changed none of the12 CSV outputs; local result JSON changed only the check count from7 to8.
- Across local NumPy2.3.5 and workflow NumPy2.2.6 (both pandas2.2.3),11/13 files are byte-identical. One auxiliary genus-pair summary and result JSON contain floating-point differences <=8.881784197001252e-16; categorical data, primary metrics, memberships and source identities match. Canonical saved results use workflow bytes, with no rounding to conceal differences. B63B_VERIFICATION.json records each file.
- An independent raw-archive reconstruction, without importing analysis functions, reproduced all90×9 primary scores within1.67e-16 and the nested aggregate exactly to floating precision.
- Independent standard-library aggregation of saved comparisons reproduced all six variants × nine metrics within3.4e-16.

Durable files include the complete result JSON, primary pair table, all fixed group summaries,296 supported regional links, source evidence and the updated admission gate. Full raw admission, external lists and leave-source outputs remain in the pinned artifact. Main branch unchanged.

