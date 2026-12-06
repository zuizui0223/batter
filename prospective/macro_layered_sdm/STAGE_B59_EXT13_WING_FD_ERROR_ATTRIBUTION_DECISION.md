# B59-EXT13 — Fixed wing-diversity error attribution

Completed 2026-12-06 (Asia/Tokyo). **Descriptive attribution: COMPLETE; independent reconstruction and export checks: PASS. EXT12 broad-transfer adoption remains rejected.**

## 1. Result and retained interpretation

The previously observed TAX-to-PHY mean wing-diversity MSE reduction is reproduced exactly to numerical precision: **1.510515046648 to 1.298599527243, gain +0.211915519405 (14.029355% relative)**. This is the completed EXT12 result, not a new accuracy result.

1. Under the fixed symmetric error-allocation rule, the positive net gain is assigned to **between-family pairs** (+0.253663609). The same-family/different-genus and same-genus components oppose it (−0.013595367 and −0.028152723).
2. The predicted-mean distance component contributes **+0.253920997** globally; the conditional-covariance component contributes **-0.042005478**. The average improvement cannot be described as an across-the-board benefit from predictive uncertainty or improved resolution among close relatives.
3. Matching the geographic weights does not remove the trait-mean versus diversity ranking difference. Global point MSE still favors TAX (0.549754612 versus 0.580662625). PHY improves the point diagnostic in two windows under geographic weighting, versus one under the original equal-active-species weighting.

The retained statement concerns the geometry of **these saved predictions**: phylogeny changes the aggregate of species-pair distances in a way that improves final wing-Q error on average, with the positive allocation mainly at between-family resolution. This is compatible with worse point predictions for individual traits. It establishes neither a causal biological mechanism nor a general advantage for every geographic window or taxonomic class.

Source readouts: [result.json](ext13_wing_fd_error_attribution/result.json), [class decomposition](ext13_wing_fd_error_attribution/class_decomposition.csv), [point diagnostics](ext13_wing_fd_error_attribution/species_prediction_diagnostics.csv).

## 2. Fixed support and interpretation of the numbers

The analysis retains **7,976 primary cells, 243 active measured species, six geographic windows and 231 aligned 8 × 8 blocks**. The measured source has 264 species; inactive held species receive zero scoring weight. There are **7,002 region-specific co-mapped pair rows and 5,937 unique pairs**. These pair counts are bookkeeping support, not independent replicates.

The TAX model uses family/genus covariance structure; PHY uses the original phylogenetic covariance. EXT13 reads saved EXT12 predictions and conditional moments. It performs no new fit, hyperparameter search, null simulation, significance test or support selection. All regional predictions remain fold-specific.

Each distinct unordered pair in a cell with k measured species has weight 2/k². Cells receive equal weight within a block, blocks equal weight within a window, and the six windows equal weight in the global summary. The source-taxonomic classes are BF = different families, BG = same family but different genera, and WG = same genus. These ranks are not evolutionary-age bins.

Wing Q uses the sum of squared distances across standardized log aspect ratio and log wing loading. Positive signed gain means lower final Q squared error under PHY. Contributions can be negative or cancel; they are not percentages of ecological variance explained. Taxonomic class contributions below are allocations of the complete Q-error difference, not separately tested class-specific prediction errors.

## 3. Where the known gain and failures are assigned

### Equal-window mean: taxonomic class × predicted component

| Pair class | Mean-distance gain | Covariance-distance gain | Net allocated gain |
| --- | --- | --- | --- |
| Different families | +0.234965269 | +0.018698340 | +0.253663609 |
| Same family, different genera | +0.018046395 | -0.031641761 | -0.013595367 |
| Same genus, distinct species | +0.000909334 | -0.029062057 | -0.028152723 |
| All distinct pairs | +0.253920997 | -0.042005478 | +0.211915519 |

The mean component is a change in distances between predicted means. It is not the difference in individual-trait mean-prediction MSE. Likewise, the covariance component is the contribution of changing the full saved conditional covariance to final error, not an ablation comparing a fitted model with and without uncertainty.

### Every region, retaining the failures

| Window | BF net | BG net | WG net | Total TAX − PHY gain |
| --- | --- | --- | --- | --- |
| Africa | -0.245114479 | +0.017333717 | -0.025864300 | -0.253645063 |
| Australasia | -0.164692777 | -0.000932305 | -0.001294992 | -0.166920073 |
| East Asia | +0.311780705 | +0.031331771 | +0.026567427 | +0.369679903 |
| Europe | +0.085675688 | +0.051351824 | -0.059749641 | +0.077277871 |
| North America | +1.052093386 | -0.183627673 | -0.108939907 | +0.759525806 |
| South America | +0.482239131 | +0.002970467 | +0.000365074 | +0.485574672 |
| global | +0.253663609 | -0.013595367 | -0.028152723 | +0.211915519 |

The exact six component values for every region are in [region_global_decomposition.csv](ext13_wing_fd_error_attribution/region_global_decomposition.csv). Their full signed distribution appears in the saved figure.

- **Africa:** the BF mean-distance allocation is −0.301890812; its covariance allocation offsets +0.056776333. BF net −0.245114479 accounts for most of the regional negative total. This does not establish that all species in those families are poorly predicted.
- **Australasia:** BF mean and covariance allocations are both negative (−0.101410141 and −0.063282636). The BG mean gain (+0.124212495) is almost canceled by BG covariance (−0.125144800). These opposing contributions remain visible.
- **East Asia:** all three taxonomic net allocations are positive. BF covariance (+0.241089458) is a substantial positive component here, despite the negative global covariance subtotal.
- **Europe:** positive BF and BG allocations offset a negative WG allocation (−0.059749641).
- **North America:** BF mean-distance gain (+1.019854714) is large. Negative BG and WG covariance contributions (−0.202562575 and −0.108359182) offset part of it.
- **South America:** BF mean-distance gain (+0.529336840) dominates the positive regional net. Its BF covariance component is negative (−0.047097709).

Four of six windows improve against TAX; Africa and Australasia worsen. The original requirement to improve against both TAX and IID in every window is still unmet. This decomposition adds no independent geographic support.

## 4. Why point prediction and Q prediction rank differently

### Original and matched geographic weights

| Window | TAX equal-species MSE | PHY equal-species MSE | TAX geographic MSE | PHY geographic MSE |
| --- | --- | --- | --- | --- |
| Africa | 0.625048556 | 0.700614452 | 0.671018089 | 0.821971860 |
| Australasia | 0.561366233 | 0.600159978 | 0.683355155 | 0.715720105 |
| East Asia | 0.676330258 | 0.652951700 | 0.594552176 | 0.568014002 |
| Europe | 0.325780944 | 0.339754533 | 0.351357592 | 0.376224446 |
| North America | 0.517176853 | 0.574144646 | 0.346776767 | 0.360895400 |
| South America | 0.600112212 | 0.614220158 | 0.651467891 | 0.641149935 |
| global | 0.550969176 | 0.580307578 | 0.549754612 | 0.580662625 |

Both point diagnostics average squared standardized errors over two trait axes. Within each window, the geographic diagnostic gives species i weight u_i = Σ_c w_c I_ci/k_c; these weights sum to one. It therefore uses exactly the primary cell/block/window geography. Each fold's errors are calculated before averaging across windows.

Changing weights flips only South America's point-model ranking; East Asia already favors PHY. The global ranking remains TAX-favorable. Thus weighting contributes to a regional ranking but does not explain away the global disagreement between point and Q performance.

For the geographically weighted global point error, the centroid and centered terms are:

| Model | Point MSE | Centroid term | Centered term |
| --- | --- | --- | --- |
| TAX | 0.549754612 | 0.130911626 | 0.418842986 |
| PHY | 0.580662625 | 0.128715075 | 0.451947549 |

Point MSE equals centroid plus centered error in every cell. PHY has slightly smaller global centroid error but larger centered error. Removing a shared shift therefore does not make its centered trait-mean error globally superior.

Centered point error is still not mean-only Q error. Algebraically, with δ_i = μ_i − z_i and cell-weighted centering, Q(μ) − Q(z) = 4Σ_i p_i(z_i − z̄)·(δ_i − δ̄) + 2Σ_i p_i‖δ_i − δ̄‖². The cross-term also depends on the direction of mean errors relative to observed trait contrasts. Expected Q additionally includes the conditional-covariance term. A lower scalar diversity error can therefore coexist with a higher point MSE; no new biological causal claim follows from this identity.

## 5. Fixed pair and species readouts

All pair/species contributions are retained. The following rows use the protocol's fixed rule: largest five absolute net signed contributions, exact ties broken lexicographically. They were not selected by a new significance test.

### Global pairs

| Rank | Pair (source names displayed) | Class | Mean | Covariance | Net |
| --- | --- | --- | --- | --- | --- |
| 1 | *Austronomus australis* / *Nyctophilus geoffroyi* | BF | -0.021574588 | -0.005535128 | -0.027109715 |
| 2 | *Eptesicus fuscus* / *Tadarida brasiliensis* | BF | +0.018388274 | -0.002463937 | +0.015924338 |
| 3 | *Lasiurus cinereus* / *Tadarida brasiliensis* | BF | +0.015808418 | -0.001863991 | +0.013944427 |
| 4 | *Desmodus rotundus* / *Tadarida brasiliensis* | BF | +0.013684228 | -0.000994829 | +0.012689399 |
| 5 | *Artibeus jamaicensis* / *Tadarida brasiliensis* | BF | +0.011050098 | +0.000366036 | +0.011416134 |

The largest absolute global pair contribution is adverse: *Austronomus australis* / *Nyctophilus geoffroyi*. In Australasia its regional contribution is −0.162658290. North and South America's fixed top-five pair lists each involve *Tadarida brasiliensis*. This concentration is visible in the fixed ledger, but no pair was removed or refitted.

### Global species under the half-endpoint convention

| Rank | Species | Mean | Covariance | Net |
| --- | --- | --- | --- | --- |
| 1 | *Tadarida brasiliensis* | +0.109887308 | -0.009098774 | +0.100788534 |
| 2 | *Chaerephon pumilus* | +0.027822701 | -0.001978857 | +0.025843843 |
| 3 | *Mops condylurus* | -0.023502422 | +0.003336426 | -0.020165996 |
| 4 | *Nyctophilus geoffroyi* | -0.004398427 | -0.011612790 | -0.016011218 |
| 5 | *Austronomus australis* | -0.005627023 | -0.008457668 | -0.014084691 |

Each pair's contribution is split equally between its two species. This is an allocation convention, not a species' causal influence or the effect of deleting it. The global *Tadarida brasiliensis* value combines different held-window predictions; it is not computed from one pooled prediction. Original exact source keys are preserved in the CSV files.

## 6. Exact accounting and independent verification

For each cell, e_T = Q_T − Q_obs and e_P = Q_P − Q_obs. The total gain is e_T² − e_P² = (Q_T − Q_P)(e_T + e_P). Each class/component receives its TAX-minus-PHY Q difference multiplied by that same full error sum. The six contributions sum to the original cell gain before hierarchical averaging.

Expected pair distance is ‖μ_i − μ_j‖² + trace(S)(C_ii + C_jj − 2C_ij). Off-diagonal covariance and the saved common-intercept uncertainty are retained. The moments are conditional plug-in quantities; covariance-parameter and individual-tree uncertainty are not newly integrated.

The separate per-model class loss allocation is b_mg e_m, with b_mg = Q_mg − Q_obs,g. These three losses sum to model squared error. Their classwise TAX-minus-PHY differences need not equal the symmetric gain allocation because the conventions distribute cross-terms differently. Neither allocation is substituted for the other.

Execution receipts:

- Protocol commit: `36be501b45415b91a79ad01afde4f5692e27fe42`; protocol SHA256 `94c4b565b07cf9213bcf0a294254d934e96b43193e484af22a1f2074f18078eb`.
- Implementation freeze: `ad8d2ef52ceda1a9b3e39216bafe55afdb2de0cf`; script SHA256 `9f833ac6c9d2a4acf76d2b463aaa596a8dfb3199fd2f9af455bc7a16d73677fd`.
- The fixed production implementation ran once successfully. Its **1,086 numerical checks** have maximum absolute discrepancy **2.353672812205332e-14**.
- The independent implementation imports no production analysis module. It enumerates unordered pairs within each cell from original ranges, observed traits and saved moments. Its **763 checks** pass; maximum absolute discrepancy **2.309263891220326e-14**. It reconstructs all cell, block, window, pair, species, class and point-diagnostic tables.
- Separate export QA verifies the complete original output manifest, deterministic top-five ranks, archive integrity, and every native-grid band against the CSV. Its status is **PASS**; details are in [export_review.json](ext13_wing_fd_error_attribution/export_review.json).

The native artifact has 15 bands on the original 142 × 360 EPSG:6933 grid, with exactly 7,976 finite pixels per band and the original affine transform. Other pixels remain undefined. It maps error allocations over range-based potential assemblages, not observed local communities or actual vertical occupation.

## 7. Saved decision and project state

**Close EXT13 as an exact descriptive attribution.** Preserve the between-family concentration, the two regional failures, the adverse within-family allocations, and the surviving point-versus-Q ranking difference. Do not upgrade this result to a new hypothesis test, a significant phylogenetic effect, a close-relative prediction advantage, or a calibrated high-dimensional SDM.

EXT12's decision remains `PHYLOGENETIC_FD_TRANSFER_NOT_CONSISTENT_ACROSS_REGIONS`, with broad adoption false. All work stays on `prospective/dual-role-foliage-external-20261206`; main is not merged.

The ancillary [resource-support audit](ext13_wing_fd_error_attribution/resource_support_audit.md) records why earlier resource-beta and roster-expansion routes were not repeated. On the original 58 held areas, even the full 179-species source family gives at most 28 nonempty areas in the same six informative groups. The 49-to-25 expansion was already completed in B58R. Parallel B60D/B60E results and the distinct outcome/contrast used here are recorded as selection context, not combined as new independent evidence.

All tables, scripts, original execution receipts, independent reviews, figure sources and byte manifests are in [ext13_wing_fd_error_attribution](ext13_wing_fd_error_attribution/README.md).
