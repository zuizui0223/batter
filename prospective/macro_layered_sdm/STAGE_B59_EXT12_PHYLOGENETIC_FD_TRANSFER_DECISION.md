# B59-EXT12 — Phylogeny improves average wing-diversity prediction, with regional failures

2026-12-06 JST. **Analysis complete. Broad-transfer adoption screen fails.**

日本語要旨：対象地域に分布する全ての翼既知種を学習から外し、他地域の形質と系統から、その地域の翼形質多様性を予測した。6地域・7,976セルで、連続系統モデルの平均MSEは科・属モデルより14.03%、種を交換可能とする基準より54.28%小さかった。しかし科・属モデルに対してアフリカで9.34%、オーストラレーシアで17.50%悪化し、事前に固定した全地域改善条件は満たさなかった。平均的な予測情報は残るが、実測翼データの一律な代替には採用しない。予測平均だけを埋めた地図と、条件付き共分散まで含む多様性予測も区別する。

## 1. Frozen question, execution and evidence boundary

- Protocol frozen before empirical fitting: [bd6b0499](https://github.com/zuizui0223/batter/blob/bd6b04995ce8d777ce2d2b7bd54b182cb413e7d0/prospective/macro_layered_sdm/STAGE_B59_EXT12_PHYLOGENETIC_FD_TRANSFER_PROTOCOL.md), SHA256 `a3590cb87a0a12ca1f9a2303bde964f0d49e339a03c3e9407fcbab6795bcb880`.
- Independently reviewed implementation frozen before empirical scoring: [3d238d7f](https://github.com/zuizui0223/batter/tree/3d238d7ff6c44c6c7735ea2d7d2b7e8aa7400931/prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer).
- One empirical execution completed all **six window folds and 18 model fits**, with 100% paired scoring-cell coverage. No empirical fit was repeated or altered after seeing its errors. This execution ran in the working environment, not GitHub Actions; no Actions run is claimed.
- Work is on `prospective/dual-role-foliage-external-20261206`. No merge to main is included. The parallel B60C resource-forecast aggregation has a different response and support and was not modified.

The question is whether phylogenetic information can replace missing **measured functional information** at a macro geographic scale. The target is squared-Euclidean Rao Q in two fixed standardized log wing axes: aspect ratio and wing loading. Axis differences are summed, matching the existing B58V atlas. This is not a new test of the previously unsupported foliage effect, nor a height-use model.

All measured species appearing anywhere in a held geographic window are removed from training, including species confined to cells below the scoring threshold. Thus a species mapped to both held and other windows cannot contribute its wing measurements to that held-window fit. Training is one record per remaining species, with no geographic pseudoreplication in trait fitting. Raw log traits enter fitting; the previously fixed B57 scale is used only to express predictions and evaluate the established diversity endpoint.

The three models are: exchangeable species (**IID**), a fitted family/genus covariance mixture (**TAX**), and a fitted continuous phylogenetic covariance mixture (**PHY**). All use the same separable two-axis Gaussian model, training-only REML and universal kriging. Predicted Q includes conditional trait means and conditional covariance. Covariance parameters and the two-axis covariance are plug-in estimates; their estimation uncertainty is not integrated.

## 2. Primary prediction result

Cells receive equal mass within aligned 8 by 8 grid blocks, blocks within each window, and the six windows. The table reports native-cell Q MSE; lower is better. Positive gains mean lower error than TAX.

| Held window | Cells | IID MSE | TAX MSE | PHY MSE | PHY gain vs TAX |
|---|---:|---:|---:|---:|---:|
| Africa | 2,257 | 1.906349 | 2.716316 | 2.969961 | **−9.34%** |
| Australasia | 611 | 1.552646 | 0.953692 | 1.120612 | **−17.50%** |
| East Asia | 911 | 2.487090 | 2.065838 | 1.696158 | +17.89% |
| Europe | 937 | 7.769678 | 0.807999 | 0.730721 | +9.56% |
| North America | 1,421 | 2.968311 | 1.618926 | 0.859400 | +46.92% |
| South America | 1,839 | 0.358236 | 0.900320 | 0.414746 | +53.93% |
| **Equal-window mean** | **7,976** | **2.840385** | **1.510515** | **1.298600** | **+14.03%** |

PHY reduces average MSE relative to IID by 54.28% and relative to TAX by 14.03%. Its advantage over TAX remains positive after omitting any one window: absolute mean MSE gains range from 0.102393 to 0.305028. Thus the aggregate TAX comparison is not created by just one window. These deletion summaries are descriptive and share the original fitted models, species and measurement sources.

The regional exceptions matter. PHY is worse than TAX in Africa and Australasia, and worse than IID in Africa and South America. Only **three windows—East Asia, Europe and North America—improve against both baselines simultaneously**. Each separate baseline comparison has four improving windows, but they are not the same four. PHY wins over TAX in 118/231 spatial blocks and over IID in 139/231; block counts are diagnostics, not independent significance tests.

The prespecified broad-transfer screen requires lower PHY MSE than **both** baselines in **every** window, in addition to complete prediction coverage and an aggregate improvement. It therefore fails. No winning-region subset, model ensemble selected by these test errors, altered support threshold, or alternative primary metric is substituted.

## 3. What is learned about functional prediction

### Functional diversity needs more than predicted mean traits

On the same primary weights, the measured-trait Q is 2.788381. PHY predicts 3.033870, comprising:

| Component | Mean Q |
|---|---:|
| Diversity of predicted mean traits | 1.133643 |
| Conditional-covariance contribution | 1.900226 |
| **Expected Q, both components** | **3.033870** |

The covariance contribution is **62.63% of predicted Q**. If predicted means alone were substituted for the missing measurements, their Q would be **59.34% lower** than the mean Q calculated from the hidden measurements. This is an arithmetic diagnostic of shrinkage in this experiment, not a separately validated alternative model or a causal partition of biological diversity. The covariance contribution represents unresolved modelled differences; it is not a set of newly observed species traits.

Individual trait accuracy and diversity accuracy also have different rankings. On scored active species, TAX has a smaller mean squared error for predicted individual two-axis trait means than PHY in five of six windows; PHY wins that diagnostic only in East Asia. Nevertheless, PHY predicts the primary cell diversity endpoint better than TAX in four windows. Accuracy of species means alone therefore does not establish accuracy of community diversity; the endpoint and its joint uncertainty need direct evaluation. The exported species diagnostic uses equal species within each window, whereas the primary Q endpoint uses spatial block weights, so these magnitudes are not directly interchangeable.

The fitted PHY mixture parameter ranges from 0.930058 to 0.971674, with all selected PHY solutions inside the allowed interval. All TAX solutions retain a positive independent component. These are parameters of the specified prediction model. Their magnitude does not establish an evolutionary rate, heritability, adaptive divergence, or reliable transfer to every region.

### Fixed secondary supports

These readouts reuse the same forecasts without refitting.

| Fixed support | Cells | TAX MSE | PHY MSE | PHY gain vs TAX | Improving windows vs TAX |
|---|---:|---:|---:|---:|---:|
| Primary measured coverage ≥25% | 7,976 | 1.510515 | 1.298600 | +14.03% | 4/6 |
| Same primary cells with coverage ≥50% | 5,316 | 1.804271 | 1.265541 | +29.86% | 4/6 |
| Primary ∩ original forest-quality mask | 3,282 | 1.458397 | 1.307648 | +10.34% | 4/6 |

The forest readout retains the original range-window labels, including 73 Australasia cells; it does not impose a new forest regional support gate or constitute an independent forest replication. Neither sensitivity reverses the primary adoption decision.

## 4. Support and source limits

All 264 measured wing taxa match the recovered tree exactly. There are 243 distinct scored taxa, 7,976 primary cells and 231 aligned blocks across the six original windows. Weighted measured coverage is **60.7851%** of mapped richness on this selected support. This is not coverage of all bats globally, and observed trait availability is not assumed random.

| Held window | All measured species excluded | Active scored species | Training species |
|---|---:|---:|---:|
| Africa | 80 | 78 | 184 |
| Australasia | 43 | 38 | 221 |
| East Asia | 76 | 75 | 188 |
| Europe | 28 | 28 | 236 |
| North America | 64 | 64 | 200 |
| South America | 53 | 53 | 211 |

The four exact source archives and used-member hashes are recorded in `source_receipts.json`: B57 measured wings, B54 ranges, B8 phylogeny and B58V atlas. K is the average of 20 root-depth-normalized covariance matrices. Only that average is available here; no between-tree uncertainty is estimated. Distances derived from K are normalized covariance distances, not millions of years.

The six windows are inherited geographic conventions, not complete continents or independent biological replicates. Fold targets can share species with targets of other folds, even though each individual fold has strictly disjoint training and held species. Thousands of cells reuse fixed species measurements. The scores assess prediction under deliberately hidden known traits, not source-independent measurements or representative performance on all genuinely unmeasured taxa.

Mapped range overlap defines potential assemblages. No local abundance, actual coexistence, occupancy, detection correction, resource competition or vertical flight/feeding position is inferred. Earlier EXT8–11 and B58–60 decisions retain their scopes. The new source-normalization work in EXT11 was not turned into a single-study substitute for this macro test.

## 5. Verification, outputs and integration decision

Production checks reproduced the B58V measured-wing Q to maximum absolute error 5.33e-15. All held-species prediction covariance matrices passed positive-semidefinite checks. Direct species-pair sums and moment-based observed/predicted Q agree over every scored cell; the largest component/pair discrepancy is 1.07e-14. All 18 fits report convergence, and all maps have exactly 7,976 valid pixels per band. The numerical grid was read back exactly. Synthetic tests and pre-score independent formula review preceded empirical fitting.

Independent exported-data replay: **PASS**, 3,745 checks, maximum absolute discrepancy **9.09e-13**. Without importing the production engine or runner, the replay read the four original pinned ZIPs, reconstructed the exact training omissions, evaluated all 18 selected-parameter GLS/REML and universal prediction calculations, and summed explicit species pairs for all 7,976 cells. It reproduced all primary/secondary block and window scores, native-grid values and the adoption decision. It also independently reproduced the individual-trait diagnostic and mean/covariance Q accounting. No parameter optimization, new null simulation or altered model was run.

The independent reader initially stopped at an exact floating-point training fingerprint because only that reader used a different CSV parser. Matching the original-input parser resolved the one-ulp difference; no production model or forecast was changed. TAX retained 10 successful candidates out of 13 in each fold. Its three feasible but unconverged starts were all substantially worse than the selected converged solution; no better unresolved candidate was ignored. All selected TAX/PHY solutions are interior, and no covariance-repair or numerical fallback was used. Successful model fitting is not a claim that every optimizer start converged.

The [release directory](ext12_phylogenetic_fd_transfer) contains the frozen protocol and code, source/support receipts, all held moments and fitted parameters, species forecasts, 7,976 cell forecasts, block/window scores, full result JSON, a native EPSG:6933 numerical grid, the figure and independent verification. The grid is NPZ with transform, CRS and band labels. It contains scored measured-subset predictions, with no extrapolation to other pixels. Raw species range masks are not redistributed.

**Decision: `PHYLOGENETIC_FD_TRANSFER_NOT_CONSISTENT_ACROSS_REGIONS`.** Retain the aggregate predictive information, regional failures and uncertainty-aware prediction outputs as a completed macro result. Do not replace the measured wing atlas or globally fill missing-trait diversity with this model. A method that predicts individual mean traits reasonably well still requires direct validation of the functional-diversity target. No new height model, rerun of a successful prior analysis, or merge to main is justified by this result.
