# MR8 executed decision — matched wing and recorded-resource maps differ, with uneven support

2026-12-06 JST. **Completed: descriptive atlas, coverage audit, weighting sensitivity, and fixed-list geographic diagnostic.** No inferential support gate was reopened, no previous model/null was refitted, and no vertical SDM or actual-diet claim was added.

Protocol commit: 5604ac0e779f654b5848efa9019908b87a412640. Parent state: 422043d3c37c5c78eb9b3677cdc7c8eb16f6cce2. Execution used recovered, SHA256/CRC-verified B61B and MR4 archives locally; this is not a new GitHub Actions run. The bundle contains the exact inputs, code, outputs and a file manifest so reproduction does not depend on Actions artifact retention.

## 1. What was produced

Three maps are saved in PNG and editable SVG: paired within-lineage geographic ranks and their difference; raw wing/resource distances; and pair-count/opportunity coverage. CSV files retain all 1,620 candidate pair-area rows, the 521 matched rows, all 462 lineage-by-eligible-global-area support entries, 52 unique matched species pairs, the measured matched trait vectors, and all 5,226 original MR4 cross-group contrast rows with explicit attrition flags.

The geographic scope is the complete B61B mapped native grid, not the narrower environmental window used in MR3/MR4. Of 15,206 mapped-positive parent cells, 12,995 had unique TDWG L3 center assignments; 2,200 were unmapped and 11 ambiguous. The original minimum of five uniquely assigned positive cells leaves 12,888 cells in 231 L3 areas / 44 L2 groups. No gaps were filled.

Both map metrics use exactly the same species-pair rows and normalized common mapped-cell counts within each area. Wing distance is RMS Euclidean distance in the two frozen z(log AR), z(log wing loading) coordinates standardized over 264 measured bats. Resource distance is 1 minus the regional Jaccard overlap of documented external food plants that appear on the area's native checklist. Both nonempty lists are required; all 74 incomplete-food candidate rows retain undefined resource distance.

These are conditional matched-pair disparities, not full-community functional diversity or observed local resource use. Species composition and pair weights can change between areas. Wing values are species-fixed; external diet lists can change across held L2 groups. The pure fixed-list geographic comparison is therefore reported separately in Section 4.

## 2. Coverage is the main constraint

| Quantity | New World | Old World |
|---|---:|---:|
| All candidate species / unique pairs | 25 / 250 | 13 / 22 |
| Both-food species / unique pairs | 25 / 250 | 12 / 18 |
| Matched measured-wing species / unique pairs | 10 / 41 | 7 / 11 |
| Matched pair-area rows | 453 | 68 |
| Matched L3 areas / L2 groups | 27 / 6 | 27 / 6 |
| Original geographic opportunity retained | 48.6648% | 49.5698% |
| Measured-wing weight retained conditional on both food lists | 50.0801% | 49.8400% |
| Thin-display areas (<5 pairs or <4 bats) | 1 / 27 | 23 / 27 |
| One-pair areas | 1 / 27 | 14 / 27 |
| Median pair-weight concentration n_eff | 15.0 | 1.0 |

Original opportunity weights give equal L2 groups, equal candidate L3 areas within each group, then common mapped-cell counts. Coverage is measured before complete-case renormalization. Both-food retention alone is 97.1739% / 99.4578%; most remaining attrition is measured-wing support. These denominators are eligible external-diet co-range pair opportunities, not all bats, all interactions, all land, or all true communities.

Hatching is a display warning, not a new support gate. n_eff=(sum c)^2/sum(c^2) describes weight concentration; it is not an independent sample size. All original B61 wing inference gates remain false. Old World colored geography often repeats a single pair, so its apparent spatial extent is not strong replication.

## 3. Where the two geographic rankings differ

Ranks are calculated separately within each lineage's 27 matched areas, with average ties after 12-decimal numerical tie handling. The table expresses ranks on a 0–100 scale and differences in percentage points. These are geographic order differences, not effect sizes or differences between the original distance units.

| New World area | Matched pairs | Wing percentile | Resource percentile | Resource minus wing | Equal-pair sensitivity gap |
|---|---:|---:|---:|---:|---:|
| Costa Rica | 15 | 13.46 | 96.15 | +82.69 | +75.00 |
| Nicaragua | 15 | 13.46 | 92.31 | +78.85 | +67.31 |
| Honduras | 15 | 13.46 | 84.62 | +71.15 | +63.46 |
| Guatemala | 15 | 23.08 | 88.46 | +65.38 | +71.15 |
| Argentina Northeast | 6 | 61.54 | 3.85 | −57.69 | −61.54 |

The Central American areas above rank low in wing disparity and high in recorded-resource disparity on their identical matched supports. Argentina Northeast has the opposite rank ordering. This supports retaining separate cartographic axes rather than treating either map as an interchangeable representation of the other. It does not establish a mechanism for the discrepancy.

Five New World areas have absolute rank gaps of at least 50 points, all outside the thin-display category. Sensitivity to equal pair weights within each area is material: strict sign reversals occur in Mexico Southwest, Venezuela, Colombia and Peru (4/27 areas); Mexico Northwest moves from a zero gap to −73.08 points. Do not treat every local rank ordering as stable.

In the Old World, 23/27 areas are thin and 14 represent a single pair. The four non-thin areas are Cambodia, Myanmar, Thailand and Vietnam; all have lower resource ranks than wing ranks under the primary weighting. Myanmar's gap is −50.00 points and remains −50.00 under equal pair weighting, but these observations do not overcome lineage-wide support limitations. No cross-lineage effect comparison or significance test was performed.

The additional equal-unique-pair → equal-group → equal-area summary is preserved in result.json. It changes the target weighting so widespread repeated pairs cannot dominate. It is not an independent validation or an uncertainty interval.

## 4. Same species and same external lists: resource overlap still changes

The diagnostic reuses MR4's archived two-area comparisons. For each row, both target broad regions were excluded when constructing one common external food list per bat. Both endpoint pair-area keys must be present in the B61B matched atlas; both bats must retain food in both areas. Lists are identical within a comparison, not necessarily across all comparisons for a pair.

| Fixed-list cross-group diagnostic | New World | Old World |
|---|---:|---:|
| Retained contrast rows | 2,333 | 62 |
| Unique species pairs / bats | 28 / 8 | 4 / 5 |
| L3 areas / broad groups | 27 / 6 | 15 / 4 |
| Pairs with at least one nonzero overlap change | 26 / 28 | 4 / 4 |
| Equal-pair mean absolute Jaccard change | 0.0414293 | 0.0522455 |
| Equal-pair comparison weight with nonzero change | 72.8155% | 97.9167% |
| Weight with absolute change >=0.10 | 10.7561% | 10.4167% |
| Weight with zero/nonzero overlap switch | 8.7965% | 6.2500% |
| Wing-distance change at the two endpoints | exactly 0 | exactly 0 |
| Original candidate contrast weight retained | 18.5534% | 29.0123% |
| Original both-food contrast weight retained | 25.6881% | 80.0000% |

Primary diagnostic weights give each unique bat pair equal total weight, then equal eligible area comparisons for that pair. The geography-weighted secondary mean absolute change is 0.0871269 New World / 0.0479620 Old World, emphasizing the effect of target weighting.

This identifies a deterministic change in documented native-listed resource opportunity with species morphology fixed. It does not show actual dietary switching, adaptation, competition, or a causal niche mechanism. The Old World diagnostic contains only four species pairs. The MR4 geographic window differs from B61B's expanded grid; all candidate and endpoint losses are preserved instead of extending the archived contrast data.

## 5. Verification and project state

Input archive SHA256 and CRC, embedded pair/trait hashes, the pinned geometry blob, all source support counts, standardized coordinates, Jaccard integer identities, weight closure, coverage factorization, bounds, uniqueness and trait invariance passed. Independent code review checked estimands and attrition; independent calculations from the ZIP inputs reproduced all 54 area means and the full fixed-list endpoint masks/weighted summaries. Maximum discrepancies in independent area means were 3.8e-15 for wings and 6.7e-16 for resources. All three rendered maps were inspected.

The final outputs preserve numerical ties, exclude opposite-sign entries from directional example lists, and label zero-candidate areas NO_CANDIDATE_PAIR without assigning a cause. Complete metrics are absent where support is absent. There are no new p-values or fitted trait-resource effects.

**Decision: MATCHED_GEOGRAPHY_ATLAS_COMPLETE; RESOURCE_CONTEXT_AND_TRAIT_MAPS_REMAIN_DISTINCT_DESCRIPTIVE_AXES.** MR1–MR7 and B61 inferential decisions remain unchanged. This completes MR8's geographic comparison. Actual interaction, measured resource function and vertical use remain uncalibrated; this atlas does not supply those missing observations.

## Deliverables and source records

- MR8_MATCHED_GEOGRAPHY_ATLAS_BUNDLE.zip: exact inputs, all CSV/JSON, all six map files, protocol, decision, verification, code, requirements and manifest.
- MR8_MATCHED_GEOGRAPHY_ATLAS_RESULT.json: readable result mirror.
- mr8_atlas/area_summary.csv and mr8_atlas/mr8_matched_pair_atlas.png: directly viewable summary and primary map.
- mr8_matched_geography_atlas.py and render_mr8_atlas.py: executable source.
- MR8_MATCHED_GEOGRAPHY_ATLAS_VERIFICATION.md: independent numerical checks.
- B61B source archive: artifact15983379454 / run47640467073; source decision at ref9c0a246b25dcf1851839d10bb2384878934816de.
- MR4 source archive: artifact15981567638 / run47635414976; protocol/decision in the parent analysis branch.
- TDWG geometry: tdwg/wgsrpd commit52da7828aba9d461dd133c27b3bd7a4407161f54, geojson/level3.geojson.

The bundle manifest records exact byte hashes. All changes remain on analysis/macro-resource-profile-20261206.
