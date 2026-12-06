# B60A executed decision — no confirmed wing–sensory complementarity

2026-12-06 JST. Status: **analysis complete; primary randomization executable; complementarity not supported; provenance-restricted inference stops for insufficient support.**

日本語要旨：同じ粗い採餌分類を持つ分布重複種について、科の組み合わせごとの違いを差し引いても、翼の差と音響形質の差の対応は正だった（r = 0.428324、両側置換 p = 0.0585）。翼が似た種ほど音響形質が異なるという予想を支持しない。翼が近い種ペアにも音響形質の違いは残るが、その記述値を補完関係やニッチ分割の証拠に読み替えない。音響データの出典文字列まで揃えた検定は標本不足。

## 1. Execution and fixed question

This stage follows B59U and returns to measured macro traits. It does not refit earlier capture models, change earlier failed decisions, or infer measured height. The frozen question concerns **potential assemblages defined by range overlap**, not observed local coexistence: within pairs with identical recorded stratum and three diet fractions, are relatively wing-similar species more acoustically dissimilar after conditioning on unordered family pair and the exact coarse profile?

- [Frozen protocol, commit 0cec4c8](https://github.com/zuizui0223/batter/blob/0cec4c83e7b3e43f336e8dea384384ea284221ce/prospective/macro_layered_sdm/STAGE_B60A_WING_SENSORY_COMPLEMENTARITY_PROTOCOL.md).
- [Analysis, commit 46123c1](https://github.com/zuizui0223/batter/blob/46123c15770cab449ebe1518c7eeaecb696a51f2/prospective/macro_layered_sdm/stage_b60a_wing_sensory_complementarity.py).
- [Workflow, commit 21f0f15](https://github.com/zuizui0223/batter/blob/21f0f15edb2006560996f4bc83e01f3ac9603180/.github/workflows/macro-layered-b60a-wing-sensory.yml).
- [Run 47641365408](https://github.com/zuizui0223/batter/actions/runs/47641365408), job 146056301409: **SUCCESS**, first attempt. The original analysis was not changed or rerun after seeing its effects.
- [Artifact 15984291731](https://github.com/zuizui0223/batter/actions/runs/47641365408/artifacts/15984291731), `b60a-matched-wing-sensory-FD`, 325,595 bytes; SHA256 `aa3859809cfa68cc96dc73bd3e2f7c4601925b31c2f638b34ab0225e5c083bd2`. Downloaded bytes match the GitHub digest; ZIP CRC passes. Current artifact expiration is 2027-01-05 10:59:57 UTC (19:59:57 JST).

Work remains on `prospective/macro-foliage-richness-20261206`. This decision does not merge or change main.

## 2. Sources, support, and estimand

The immutable input receipts, including each member hash, are in artifact `result.json`. The workflow verified all four archive SHA256 values and ZIP CRCs before calculation:

| Input | Artifact | SHA256 |
|---|---:|---|
| B57 measured wing/sensory traits and original matched cells | 15911971675 | `8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213` |
| B55 reported coarse strategy | 15911455028 | `320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a` |
| B54 range cache | 15909063358 | `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f` |
| Verified B58V native atlas | 15977111477 | `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1` |

Wing axes are measured aspect ratio and wing loading; acoustic axes are compiled reported frequency (peak or characteristic frequency) and call duration. Each axis uses its frozen full-source log standardization, separately on 264 complete wing taxa and 105 complete acoustic taxa. Their intersection contains 68 taxa; 60 also have reported coarse strategy. These 60 taxa span 12 family × coarse-profile blocks and 54 exact acoustic reference strings. Source completeness is not random or representative of all bats.

The primary reproduces B57's exact **2,134 cells and 42 active taxa**, requiring at least five jointly known taxa per cell, at least 25% of mapped richness covered, and at least 100 cells and ten aligned 8 × 8 blocks per admitted region. Africa contributes 262 cells/23 blocks, Europe 836/25, and North America 1,036/29. East Asia's 22 candidate cells, South America's 92, and Australasia's zero fail the fixed primary regional gate. These labels denote the original geographic windows, not complete continental outlines.

Weights give equal total mass to regions, then blocks within regions, then cells within blocks. Weighted joint-trait coverage is **46.2909284%** of mapped species richness in these selected cells. That is not global coverage. There are **271 positive-weight mapped species pairs** in total. Restricting to identical coarse profiles retains **197 pairs involving 40 species**, with 15 family-pair/profile strata, 12 of which have variation in both distances. The distinction among 42 active mapped taxa, 40 same-code pair endpoints, and 41 movable donor taxa is intentional: donor exchangeability is defined by the full active block roster.

For distinct species i and j, pair mass is `Gij = sum_cell 2 * w_cell * I_i * I_j / k_cell^2`. Both distances are squared Euclidean distances in the two standardized log axes. Primary covariance and r center each distance within its family-pair/profile stratum using Gij. Thus the result is a geographically weighted association between **trait differences**, not a regression of species' trait levels and not a relationship with measured altitude. The 2,134 cells and 197 pairs are not independent trait replicates.

## 3. Primary result and fixed diagnostics

| Quantity | Result |
|---|---:|
| Same-code conditional covariance | 1.573208312358 |
| Same-code conditional r | **+0.428323995891** |
| Same-code unconditioned r | +0.161439227684 |
| All pairs, family-pair-conditioned r | +0.391203402664 |
| Same-code within-family conditional r | +0.435389017247 |
| Same-code between-family conditional r | +0.434341387671 |
| Movable family × profile blocks / taxa | 6 / 41 |
| Nonzero centered pair coefficients / nondegenerate pair strata | 194 / 12 |
| Frozen draws / distinct statistics | 1,999 / 1,999 |
| Two-sided primary randomization p | **0.0585** |

The whole acoustic two-vector is reassigned once per draw within active family × coarse-profile blocks, using one global assignment across regions. Ranges, wing traits, coarse strategy, and the within-block acoustic repertoire remain fixed. The exact covariance expectation is zero to numerical precision (3.05e-16). The stored null has mean -0.003277318978, SD 0.796103736567, and a central 95% randomization interval of [-1.623161656746, 1.667733559976]. This interval describes the randomization distribution, **not a confidence interval for r**. There are 116 null draws at least as extreme as the observation, so `(116 + 1) / (1999 + 1) = 0.0585`.

The observed direction is concordant: larger wing differences tend to accompany larger acoustic differences within the specified strata. It is opposite to the predeclared negative association expected under this operational complementarity question. The two-sided p does not establish a departure at the conventional 0.05 level; no one-sided test, extra draws, threshold change, or alternative primary was substituted. This is neither proof of no relationship nor evidence for species' realized functional redundancy.

The additional exact-reference-string restriction leaves only **three movable blocks and seven taxa**, below the frozen minima of four blocks and 20 taxa. Its status is **SUPPORT_STOP**, with no p value or simulated reference-restricted null file. Its exact randomization expectation is 1.507759945260, which need not be zero under these finer blocks. This expectation is not an estimated fraction of biological signal explained by provenance. The failed support prevents a provenance-robust inference; identical reference strings would not itself ensure identical recording methods.

### Regional and marginal readouts

| Primary region | Cells | Conditional r | Wing-near share of same-code pair mass | Wing-near share of same-code acoustic Q | Mean acoustic distance, near / all same-code |
|---|---:|---:|---:|---:|---:|
| Africa | 262 | +0.305116 | 40.8528% | 38.5622% | 0.943930 |
| Europe | 836 | +0.424933 | 40.2290% | 47.5884% | 1.182938 |
| North America | 1,036 | +0.595161 | 17.7058% | 12.4632% | 0.703903 |
| Equal-region aggregate | 2,134 | +0.428324 | 31.5449% | 37.6884% | 1.194754 |

Regional r values use within-region stratum centering; the aggregate is recomputed from aggregate pair masses rather than averaged from regional r. Aggregate Q shares are ratios of equal-region Q contributions, not arithmetic means of regional percentages. Omitting Africa, Europe, or North America yields r = +0.472611, +0.461345, or +0.369154 respectively. These checks preserve the positive sign but are descriptive and share taxa and sources; they are not independent confirmations.

Against the full wing distance, frequency-only distance has conditional r = +0.449573 and duration-only distance +0.139250. Against full acoustic distance, aspect-ratio-only distance has r = +0.303119 and wing-loading-only distance +0.434065. No additional p values are assigned to these marginal readouts.

### Fixed support sensitivities

| Arm | Cells | Active taxa | Admitted regions | Weighted trait coverage | Conditional r |
|---|---:|---:|---:|---:|---:|
| Primary | 2,134 | 42 | 3 | 46.29% | +0.428324 |
| Minimum three taxa, no coverage cutoff | 7,754 | 59 | 6 | 31.07% | +0.362399 |
| Minimum five taxa, no coverage cutoff | 4,982 | 55 | 5 | 31.29% | +0.340895 |
| Minimum 50% coverage | 1,293 | 25 | 2 | 59.55% | +0.467755 |
| Exact IUCN name | 2,134 | 42 | 3 | 46.29% | +0.428324 |
| No taxonomic split flag | 2,134 | 42 | 3 | 46.29% | +0.428324 |
| Forest-quality intersection of primary | 674 | 38 | 3 | 45.46% | +0.442365 |
| Equal cell within region | 2,134 | 42 | 3 | 47.53% | +0.437530 |

The exact-name and no-split arms retain the exact primary identities; they provide no new independent support. The forest arm is the predeclared intersection, retaining Africa's 36, Europe's 250, and North America's 388 primary forest-quality cells without imposing a new regional selection. All secondary arms are descriptive; their expanded or restricted spatial support changes the estimand and cannot replace the primary test.

## 4. Acoustic differences retained among wing-near pairs

The frozen wing-near cutoff is each taxonomic class's lower quartile of wing distance across all same-code pairs in the **60-taxon source roster**, before geographical weighting. Acoustic-high is its acoustic-distance upper quartile. These are reference thresholds, not biological boundaries:

| Class | Source pairs | Wing lower quartile | Acoustic upper quartile |
|---|---:|---:|---:|
| Different families (BF) | 747 | 0.875859729566 | 8.375581242565 |
| Same family, different genera (BG) | 401 | 0.403019674670 | 2.921142822278 |
| Same genus (WG) | 87 | 0.231506652921 | 1.072261525748 |

The 197 mapped same-code pairs carry **71.7626% of all matched distinct-pair mass** and **63.0158% of all matched acoustic Q**. Within those same-code pairs, 65 wing-near pairs carry 31.5449% of pair mass and 37.6884% of acoustic Q, giving an average acoustic-distance ratio of 1.194754 relative to all same-code pairs. The latter Q share equals **23.7496% of all matched acoustic Q**, a different denominator. Among wing-near pair mass, 27.8990% also exceeds the fixed acoustic-high cutoff.

| Same-code taxonomic class | Mapped pairs / wing-near pairs | Near share of pair mass | Near share of acoustic Q | Near / all mean acoustic distance | Acoustic-high share of near pair mass |
|---|---:|---:|---:|---:|---:|
| BF | 105 / 33 | 39.3037% | 43.9690% | 1.118698 | 45.3218% |
| BG | 74 / 27 | 28.4584% | 21.7807% | 0.765354 | 12.0253% |
| WG | 18 / 5 | 17.4008% | 8.3912% | 0.482231 | 0% |

These Q partitions and the conditional covariance answer different questions. A positive within-stratum association can coexist with a nonzero or elevated pooled acoustic contribution from wing-near pairs. Here the pooled excess is not consistent across regions or taxonomic classes: it is below the opportunity share in Africa and North America, and below the opportunity share within BG and WG classes. Therefore the 37.7% pooled readout cannot establish a general complementarity mechanism. Coarse code equality also does not establish the same actual prey, foraging space, acoustic environment, or vertical niche.

## 5. Verification, deliverables, and decision

Source counts, taxonomy, original B57 cell identities, coverages and trait scales passed their frozen checks. Pair-based and moment-based Rao Q agree; 40 deterministic cells were replayed by explicit distinct-pair summation. Maximum recorded numerical discrepancy is 6.22e-15. The GeoTIFF write/read check passes for all values, band descriptions, and EPSG:6933. Full raster dimensions are 142 × 360.

An independent reviewer found no blocking mathematical or implementation defect. Separate calculations from the exported species and pair tables reproduce the primary covariance/r, support counts, frozen quartiles and acoustic-Q fractions; replaying the stored 1,999 draws reproduces p = 0.0585. Maximum discrepancy in this separate exported-table replay is 1.42e-13. This replay verifies the reported null tail count, not a new stochastic replication or new primary test. It does not independently re-ingest the raw trait sources or reconstruct pair masses from raw range incidence masks; those are covered by the production checks above. The separate [audit script](stage_b60a_independent_replay.py) and [machine-readable record](b60a_independent_review.json) accompany this decision.

Reproduce the exported-table audit with NumPy and pandas installed:

```bash
python stage_b60a_independent_replay.py ARTIFACT_DIR REVIEW_JSON --archive B60A_ARTIFACT_ZIP
```

The nine-file artifact contains:

| File | Purpose |
|---|---|
| `PROTOCOL.md` | Frozen pre-score protocol |
| `result.json` | Full results, source receipts, support, regional and sensitivity readouts, numerical audits |
| `support_plan.json` | Fixed support by arm and region, identity hashes |
| `joint_trait_source_catalogue.csv` | All 60 matched source taxa, standardized axes, provenance and primary activity flag |
| `primary_mapped_pairs.csv.gz` | 582 scope/pair rows: 271 aggregate, 128 Africa, 109 Europe, 74 North America |
| `primary_cell_joint_FD.csv.gz` | Exact 2,134 primary cells and pair-diversity quantities |
| `primary_null.csv` | 1,999 frozen primary covariance draws |
| `all_native_support.csv.gz` | 15,213 native atlas rows, including seven zero-richness rows |
| `matched_joint_trait_FD.tif` | Nine native-grid support/diversity bands |

The nine raster bands are matched taxon count, matched fraction, wing Q, acoustic Q, same-code pair mass, same-code acoustic Q, wing-near pair mass, wing-near acoustic Q, and wing-near share of same-code acoustic Q. Valid-pixel counts are 15,213 for count, 15,206 for fraction, and 2,134 for each diversity band. GeoTIFF SHA256: `f2a7cb26914ff23ee26ed7b65df3d00ce3b1857e68c25f0d078b91f167d0daa1`. Full result JSON SHA256: `bb90bb215925a23532f908787dd729b1f0248913204a5f69d4db53efc649aa63`.

**Decision: NO_CONFIRMED_COMPLEMENTARITY.** Retain the matched measured-trait atlas and exact descriptive accounting as the completed output. Retain the positive conditional association as a descriptive estimate with the frozen two-sided p and the failed provenance-restricted support gate. Do not promote the descriptive wing-near Q fraction into a positive primary result, treat family labels as phylogenetic branch-length control, or tune this dataset to obtain significance. No claim is made about local coexistence, actual resource overlap, competition, adaptive divergence, calibrated height use, or a globally representative trait relationship. Earlier B58Y support failures and B59U boundaries remain unchanged.
