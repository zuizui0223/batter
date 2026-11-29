# Bidirectional held-out prediction on ten shared species

The historical 14-species predictor could score ten species in the northern archive. Here both model fits use the same ten species. Their 45 possible interspecific pairs occurred directly in both archives. Each prediction uses the model and covariate scales estimated in the other region; the roster itself was previously established from both archives. The two directions reuse the same two regional archives. Both test sets are disjoint from the corresponding training data by provider and 200 km block.

| Source → target | Test comparisons; blocks / providers | B1 score | B2 score | B2 − B1, nats per comparison | Conditional target-block 95% interval | Positive blocks |
|---|---|---:|---:|---:|---|---:|
| European discovery → north | 47,741; 28 / 15 | −0.70439 | −0.70783 | −0.00344 | [−0.01267, +0.00527] | 9/28 |
| North → European discovery | 25,849; 39 / 36 | −2.11653 | −2.12551 | −0.00898 | [−0.01761, −0.00076] | 12/39 |

The added species-specific R50 response did not improve the mean external score in either direction. Both point estimates remain negative when every target provider is removed in turn. The range after removing a northern training provider is [−0.01218, +0.00085] for the 14 estimable ten-species refits. The remaining deletion loses a taxon. With the B2 nuisance coefficients fixed, switching on its R50 term changes the score by −0.00610 [−0.01777, +0.00456] and −0.00211 [−0.01252, +0.01221] respectively. The conditional block intervals describe the target archive and hold training fits fixed.

## Environmental support diagnostic

The absolute reverse-direction B1 and B2 scores are both far below the equiprobable reference (−0.69315). A subsequent diagnostic identified the largest between-cell predictor gap in source standard deviation units. In the north-trained model the most extreme variable was WorldCover class 20 fraction, with a source range of 0 to 0.00973 and a target maximum of 0.58188. Of the 1,334 target cells, 92 exceed the northern range. Comparisons touching these cells carry 8.49% of the original target weight and account for 96.1% of the overall B1 deficit relative to equiprobable predictions. This is a concentration of score loss among environmentally extrapolated observations. It does not isolate the causal contribution of this predictor.

We also rescored the unchanged fits for target comparisons having *both* endpoint cells within the source min–max range of *every* predictor, recomputing weights on admitted target rows. In the original-to-north direction 47,173 pairs (22 blocks, 14 providers) remain and B2 − B1 is −0.00123 [−0.00916, +0.00703]. In the reverse direction 3,931 pairs (21 blocks, 15 providers) remain and B2 − B1 is −0.00357 [−0.01326, +0.00572]. This exploratory restriction concerns marginal environmental support. It changes the evaluation distribution and does not validate the northern structural map outside its training latitude.

## Reproduction

From the parent European/northern archive directory, first restore the fixed northern inputs as documented in `north/input/prepare.py`.

```bash
OPENBLAS_NUM_THREADS=1 python context10/transfer/bidirectional.py
OPENBLAS_NUM_THREADS=1 python context10/transfer/feature_support.py
```

`results.json` lists all four model scores, score differences, leave-one-source influence ranges, sampling support and validation errors. `block_scores.csv` contains one set of score differences per anonymous evaluation block. `feature_support.csv` records source and target ranges, standard deviations and gap diagnostics; `feature_support.json` gives the score partition and support-restricted sensitivity. Both historical 14-to-north scores were reproduced within 8.4×10⁻¹⁵ nats. Separate sparse and dense fits produced held-out B2 logits agreeing within 6.4×10⁻¹⁴.
