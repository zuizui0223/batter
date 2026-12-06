# EXT13 appendix: why the resource-composition candidate was not reopened

Session date: 2026-12-06, Asia/Tokyo. Reviewed macro branch: `prospective/macro-foliage-richness-20261206`, commit `b8ad1343c88a0c5296c724b5df4c698e0a5efc04`.

Parallel-work update reviewed at commit `4e530024d5cf8acbee2bdcdaf296ae06e517f4cf`: B60E is now complete. This update does not alter the source pins or geographic-support counts below.

## 1. Decision and scope

**Retain the resource candidate as completed/support-limited work. Do not reopen it by changing the beta-diversity endpoint or expanding the same food-list roster from 14/12 to 49/25 taxa.** EXT13's adopted primary work remains the decomposition of the fixed EXT12 prediction errors.

This appendix is a **source/support audit only**. It performs no model fit, prediction-effect calculation, new randomization, ecological association test or resource-model selection. The reproducible calculation reads mapped range membership, archived area assignments, archived cohort support and a fixed TDWG area-to-level2 dictionary. It does not read the archived forecast-model columns.

On the **original 58 held botanical areas and 11 held level2 groups**, even the entire **179-species Phyllostomidae family** has mapped presence in only **28 areas and six groups**. The historical fixed12 fruit cohort has 27 nonempty areas in the same six groups. The extra whole-family area is `CLC`, within already represented group 85. Thus no subset of these 179 taxa, including the historical 49 food-linked candidates, can meet the unchanged eight-group requirement on those original folds.

This is an upper bound on mapped geographic support, not an achieved 179-species fruit-resource data set. It does not exclude a genuinely different future source or geographic design.

## 2. Exact inputs and matching rules

The two original archives were already present from EXT12. The reproduction script verifies each full archive SHA256, ZIP CRC and every used-member SHA256 before reading data.

| Source | Original artifact | Local source | Archive SHA256 |
|---|---:|---|---|
| B54 ranges | 15909063358 | `ext12_work/inputs/15909063358.zip` | `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f` |
| B58V integrated atlas | 15977111477 | `ext12_work/inputs/15977111477.zip` | `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1` |

| Used member | Archive | Bytes | SHA256 |
|---|---|---:|---|
| `all_bat_range_cache.npz` | B54 | 102,223 | `dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8` |
| `parent_botanical_area_crosswalk.csv` | B58V | 120,577 | `ff0be4bab9fcaf52771cea5638477c4fdcbe2292d8f62bc0eb1b8b791bcf4d1e` |
| `fruit_held_area_forecasts.csv.gz` | B58V | 80,356 | `502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437` |

The last member supplies only `bat`, `area`, `level2` and `mapped_fraction`. The upper-bound calculation uses the full-family B54 membership matrix; it does not use any predicted value or forecast error.

**Name matching:** strip, casefold, replace underscores with spaces, collapse whitespace, then exact equality. No new synonyms, fuzzy matching or manual taxon substitutions are introduced. B54 contains 1,141 distinct normalized names. The conservative upper-bound roster is selected by exact stored family label `Phyllostomidae`, yielding 179 taxa. All 14 archived forecast taxon names match the range cache and this family. The complete58-area forecast cohort contains 12 species. Their names and all 179 normalized family names are saved in the JSON.

The original packed range matrix is unpacked using big-endian bit order and 51,120 cells. Area support uses the archived parent-center assignments; it does not redo spatial geometry or fill unmapped/ambiguous parents. The stored mapped fractions replay from this matrix and crosswalk with maximum absolute difference **1.1102230246251565e-16**.

**Geographic dictionary:** [TDWG WGSRPD level3 source](https://raw.githubusercontent.com/tdwg/wgsrpd/52da7828aba9d461dd133c27b3bd7a4407161f54/geojson/level3.geojson), commit `52da7828aba9d461dd133c27b3bd7a4407161f54`, Git blob `91104e5159e31f88154833a51d3b0d1c9271083f`, SHA256 `c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840`. The exact 1,846,370-byte source is retained as `resource_support_sources/level3.geojson`. Only `LEVEL3_COD`, `LEVEL2_COD` and `LEVEL3_NAM` are used. The dictionary contains 369 unique level3 codes.

Source provenance and the historical definitions are documented in the pinned [B58G loader](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/stage_b58g_resource_geography.py), [B58G protocol](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/STAGE_B58G_RESOURCE_GEOGRAPHY_PROTOCOL.md) and [B58V decision](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/STAGE_B58V_INTEGRATED_ATLAS_RESULT_DECISION.md).

## 3. Geographic ceiling and the five unused primary areas

The archived New World crosswalk has 1,759 rows: 1,645 unique assignments, 113 unmapped and one ambiguous. Unique assignments cover 84 botanical areas. The original minimum of five quality parents per area retains **63 areas, 1,602 parents and 15 level2 groups**. The historical held-group rule requires at least three retained areas per group, producing the 58-area/11-group forecast support.

| Original held level2 group | Held areas | Areas nonempty for all 179 family taxa | Maximum mapped species in one area |
|---|---:|---:|---:|
| 72 | 4 | 0 | 0 |
| 73 | 5 | 0 | 0 |
| 74 | 3 | 0 | 0 |
| 75 | 6 | 0 | 0 |
| 78 | 11 | 0 | 0 |
| 79 | 6 | 6 | 50 |
| 80 | 5 | 5 | 65 |
| 82 | 4 | 4 | 92 |
| 83 | 4 | 4 | 118 |
| 84 | 5 | 5 | 84 |
| 85 | 5 | 4 | 21 |
| **Total** | **58** | **28** | — |

The five entirely empty held groups are **72, 73, 74, 75 and 78**. Nonempty groups are **79, 80, 82, 83, 84 and 85**. Group numeric codes are retained; the dictionary does not supply level2 names used by this audit.

| Primary area outside original CV | Source name | Level2 | Parents | Whole-family species present | Primary areas in its level2 |
|---|---|---:|---:|---:|---:|
| BRC | British Columbia | 71 | 20 | 0 | 1 |
| CAL | California | 76 | 20 | 0 | 1 |
| DOM | Dominican Republic | 81 | 5 | 7 | 1 |
| NWM | New Mexico | 77 | 5 | 1 | 2 |
| TEX | Texas | 77 | 7 | 0 | 2 |

The names and group codes above come directly from the SHA-verified TDWG properties. Each of these four groups has fewer than three primary areas. Adding them to the original test folds would change the pre-existing held-group support rule; it is not an increase in support under the original design. Furthermore, the whole-family presence in DOM/NWM does not establish admissible externally documented fruit portfolios there. This audit did not test or relax either condition.

Pair generation does not change the geographic census. For example, the 351 unordered pairs obtainable from 27 areas remain observations built from the same six represented level2 groups, not 351 independent geographic replicates.

## 4. Why the roster and composition proposals duplicate completed work

The [B58F source decision](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/STAGE_B58F_SOURCE_DECISION.md) reports 49 exact range-matched fruit bats, 46 with native plant lists, and 25 meeting at least three plants plus 80% name coverage when all references are pooled. These are pre-holdout source counts. They do not themselves demonstrate post-holdout support.

The [B58R completed decision](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/STAGE_B58R_RESOURCE_SHARING_GEOGRAPHY_RESULT_DECISION.md) already documents the expanded analysis: **49 candidates, 25 qualifying co-mapped bats, 249 pairs, 1,460 pair-area rows, 27 areas and six level2 groups**. All seven arms stopped on the unchanged broad geographic-support condition. Its [implementation](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/stage_b58r_resource_sharing_geography.py) excludes unsafe references and every reference with any site in the held level2 group, requires at least three native plant IDs and 80% name coverage, and requires at least two external references for the expanded roster. These historical counts are transcribed, not rescored here. The exact F-preholdout25 and R-strict25 name lists were not compared, so their identity is not asserted.

Historical B58R pins:

- Source-support artifact `15973899031`: ZIP SHA256 `e3065273a8952c3497be65e8199e0420205d46c7a8ad0ece94b8a3da51bba5bc`; relevant members are `support_plan.json`, `primary_external_list_support.csv` and `primary_pair_support.csv`.
- Result artifact `15973943908`: ZIP SHA256 `e1bfbf37db508e7db1f975a7d28bd8bcea2ccea36373674edc6818487ff887b7`.

The [B60D decision](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/STAGE_B60D_SHARED_FOOD_CONDITIONAL_TRANSFER_RESULT_DECISION.md) already asks whether species-specific external food information transfers to regional composition after a shared food background. Its fixed12 cohort is supported in 27 nonempty areas/six groups; the broad eight-group gate remains stopped. Re-expressing the same saved predictions as a beta-distance error does not add a new source, roster or independent geography.

The subsequent [B60E decision](https://github.com/zuizui0223/batter/blob/4e530024d5cf8acbee2bdcdaf296ae06e517f4cf/prospective/macro_layered_sdm/STAGE_B60E_GENUS_COMPOSITION_ATTRIBUTION_RESULT_DECISION.md) completes an exact descriptive attribution of that same B60D squared-Hellinger gain. The main contribution is improved conditional allocation among congeneric species; the six-group SUPPORT_STOP remains. B60E uses saved food-conditioned composition forecasts for the fixed12 cohort and does not add a new prediction result. **EXT13 addresses different frozen forecast inputs and a different target:** the EXT12 held-species expected-wing-Rao-Q MSE gains, decomposed over species pairs and mean/covariance terms. It does not repeat the B60D/B60E food-conditioned Hellinger contrast. Shared underlying range/trait sources are acknowledged; this scope distinction is not a claim of independent new biological data. The exact B60E decision blob is `9f4d91ac4a499280951e160c5533c273881e86ce`.

There is also a source-definition issue with directly comparing archived strict resource-fraction columns. [B58H](https://github.com/zuizui0223/batter/blob/b8ad1343c88a0c5296c724b5df4c698e0a5efc04/prospective/macro_layered_sdm/STAGE_B58H_STRICT_RESOURCE_STRUCTURE_PROTOCOL.md) constructs a different external list for each held level2 fold. A cross-region difference between those columns can mix geographic resource differences with changing list membership and denominators. A future genuinely new source-supported composition analysis would need one fixed external plant universe for the comparison, appropriate whole-reference exclusion and sufficient geographic groups. That redesign was not performed here.

Mapped range overlap remains potential mapped support, not observed occupancy, abundance, local coexistence or height use. WCVP native records remain coarse checklist evidence, not measured local fruit supply or confirmed absence. The present audit changes none of those definitions or historical decisions.

## 5. Reproduction and verification

Run from the workspace root:

```bash
python3 ext13_work/reproduce_resource_support_audit.py
```

The script uses Python, NumPy and pandas, performs no network access, and writes `ext13_work/resource_support_audit.json`. Alternative input paths can be supplied with `--b54`, `--atlas`, `--geometry` and `--output`; all source/member pins remain enforced.

The JSON contains the complete 63-area support rows, all 11 held-group rows, five unused-area rows, 179-name upper-bound roster, original and complete forecast rosters, exact source paths/hashes, historical expansion provenance, matching rules, scope limitations and the script's own SHA256. Archive/member hashes, CRC, mapped-fraction replay, group mapping and fixed support counts all pass. No Git operation was performed.
