# FD34 — measured vegetation profile diversity and mapped functional dispersion: no promotion

Frozen protocol 5a500c04b9202533a3360c9ef049dc64373d9305, after the FD33 context stop. Successful run [47423712690](https://github.com/zuizui0223/batter/actions/runs/47423712690), job 145358618804, [artifact 15889481921](https://github.com/zuizui0223/batter/actions/runs/47423712690/artifacts/15889481921), digest sha256:4d7d5c6ff4fb2d42ae45324498b09d033935850d7eb01d6ee3de0fb38333d449 (Actions metadata). Exact input hashes and original FD2/FD16 membership counts checked; 7070911 checks, maximum numeric discrepancy 2.2737367544323206e-13, 4860 score rows, 36792 primary held-cell prediction rows. No q, modeled animal heights, fitted animal-height coefficients, or FD26–29 loss scenarios used.

## Support and estimand
146 nominal common taxa, 145 active, 4,042 coarse cells, 134,003 original 12-km forest profiles. Common roster admission is >=5 species and >=50% of the original strict 245-species trait/tree roster, NOT coverage of all bat species. Primary single-region and >=8 native profiles: 3,066 cells, 5 regions (Africa 741, East Asia 449, Europe 290, North America 494, South America 1,092), 268 fine blocks and 101 coarse blocks. Australasia has 67 eligible cells, below fixed 80-cell gate. Threshold 5/16 supports 3,274/2,617 cells in the same five regions. No height prediction, observed local assembly or occurrence likelihood. Outcome is normalized distinct-pair functional dispersion (MPD) of range-defined potential assemblages, with regional-genus expectation subtracted, not measured vertical beta/gamma.

## Exact environmental decomposition
p is the normalized vector of mean plant area volume density (PAVD) across 16 absolute 5-m bins of each native pixel. W=mean normalized entropy of native p; B=entropy of mean p minus W. Both use equal native-cell weights. W+B reproduces pooled profile entropy; analogous absolute height variance split checked. This is not free-air volume, shot-level heterogeneity, true within-forest bat height use, or causal structural heterogeneity. Across the six original regional 4,042-cell summaries, W=.586–.641 and B=.00309–.00557. B is small in magnitude compared with W, but that is an arithmetic property of these averaged normalized profiles and cannot establish ecological insignificance.

## Frozen primary predictive test
Regional genus-conditioned residual, >=8 profiles, ridge .1, equal region/block/cell weighting. C controls climate/geography/richness/coverage, regional-genus expectation, conventional structure means and RH98/bottom-half SD; WJ adds W and B. Relative improvement =100*(MSE_C−MSE_WJ)/MSE_C. Spatial folds buffered by one coarse-cell Chebyshev neighborhood; region transfer excludes entire region.

| Domain | 5x5 spatial blocks | 10x10 spatial blocks | Leave-region-out |
|---|---:|---:|---:|
| Flight | -0.454% | -0.812% | -0.572% |
| Acoustic | -0.519% | -0.460% | -0.293% |
| Diet | -0.078% | +0.049% | -0.165% |
| Integrated | -0.374% | -0.697% | -0.731% |

All four gates false. Positive increments WJ-C over 27 fixed threshold/penalty/design settings: F 9/27, A 4/27, T 8/27, I3 9/27. Positive spatial blocks and region transfer signs fail. The entire covariate model WJ (not incremental profile diversity alone) beats the intercept-only N for A under all three primary designs by 26.34%, 12.95%, 25.45%; this includes climate, range/trait composition and all conventional structure. Do not credit this improvement to W/B. Region transfer WJ vs N worse for F, T and I3. Alternate global-genus residual and raw MPD not primary; WJ-C positive counts for global residual F/A/T/I3 17/17/8/10 of 27, raw 10/1/3/5 of 27. Variance decomposition as alternate predictor also not uniformly positive.

## Descriptive association and limitations
Within Africa, W vs integrated regional-genus residual Spearman +.517, cross-fitted C-residual +.178. In North America corresponding -.221/-.029; East Asia -.038/-.155; Europe +.167/+.227; South America +.035/-.036. These are not independent replicates or causal effects. The apparent association differs among regions and shrinks or changes direction after conditioning; no universal positive relationship. Some diet residuals constant by region; correlation undefined for such original outcomes; no imputation. Genus restriction is a proxy, not full phylogenetic control. Regional species pools include the full fixed atlas, regional singleton genus membership is common (mean species singleton shares from .033 East Asia to .703 South America). Geographic grain, incomplete trait coverage, historical range polygons and time mismatch remain. Conditioning on genus composition and conventional structure tests incremental information, not total forest effects. All prior calibration and FD33 stops retained.

## Decision
FD34 is a fully executed negative incremental-prediction test, not evidence of no biological role for forest structure. Do not continue tuning W/B models on the same coarse atlas. Next distinct direction: independent occurrence-based spatial assemblages, or fine mapped membership with explicit definite/ambiguous support, to test functional replacement along measured profile differences without imputing true flight heights; preserve earlier V28/V29 and V83 estimands and distinguish mapped co-occurrence from realized observations. Main unchanged.
