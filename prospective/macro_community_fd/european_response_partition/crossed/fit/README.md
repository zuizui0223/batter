# Regional R50 slopes among paired providers, species pairs and years

The fixed snapshot supports a fully connected ten-species analysis at matched southern and northern provider × species-pair × year combinations. Both regions receive the same total weight for each of the 332 combinations and each of the six providers. The regions have zero shared 1-km cells and eight shared 200-km blocks. Provider weights aggregate over unequal numbers of combinations (1, 8, 41, 52, 97 and 133). Only one provider on its own spans all ten species.

| Match and weighting | Comparisons south / north | Blocks south / north | North–south RMS slope difference | Pearson r across species | Centered bootstrap tail, block / provider |
|---|---:|---:|---:|---:|---:|
| Provider × pair × year | 22,363 / 16,414 | 21 / 22 | 0.05648 | +0.651 | 0.605 / 0.189 |
| Provider × pair, years pooled | 25,269 / 16,863 | 25 / 23 | 0.08070 | +0.315 | 0.327 / 0.121 |

RMS is in relative recorded-label assignment log odds per +0.1 R50. Each row covers six providers and 40 directly observed species pairs. In the first row 930 southern and 732 northern endpoint cells contribute. The 10-taxon graph is connected. Bootstrap diagnostics use jointly resampled providers, or coupled multiplicities of spatial blocks shared by both regions, while retaining matched strata on both sides. The fitted-point-centered squared-distance test compares the observed squared norm to bootstrap error magnitudes. In the primary comparison the squared norm is 0.03190; the 95th percentile of bootstrap error squared is 0.11631 for spatial blocks and 0.07208 for providers. Full-vector bootstrap support: 931 and 851 of 999, respectively. The relaxed comparison has 996/999 and 851/999. The empirical intervals for Pearson r in the primary comparison span zero (block −0.500 to +0.810, provider −0.145 to +0.869). Failure to detect a residual joint difference is not an equivalence or biological invariance result. These are approximate finite-archive diagnostics; six publishers and few matched blocks/years within some strata limit regional conclusions.

All six leave-one-provider estimates remain identified. In the stricter match, the RMS difference ranges from 0.0443 to 0.0754 after deletion. Shared provider IDs do not guarantee identical survey protocols, effort, geographic coverage or remotely mapped vegetation quality.

## Weight sensitivity on identical strict-matched observations

The strict matched-sample original-block/group-weight estimate is RMS 0.07908 and r +0.0533. Weighting providers equally but retaining differing mixes of taxon pairs and years gives RMS 0.07833 and r +0.263. Giving equal weight to providers and then to the common provider-specific pair-years yields RMS 0.05648 and r +0.651. Giving all matched strata equal weight (hence providers with more common strata receive more weight) yields RMS 0.05426 and r +0.528. The squared distance drops 49.0% from the fixed-row original-weighted point to the fully balanced point. This is sensitivity to statistical weighting on the same observations, not an attributable fraction of geographic or biological variance. The choice of match itself changed the observation sample compared with the previously analyzed disjoint regional archive. Source and year cannot be assigned causal shares.

The post hoc comparison in weight_change.json pairs the original-block/group-weight and matched-weight estimators on identical available rows in every accepted primary bootstrap draw. The matched-minus-original RMS changes by −0.02260 at its point estimate; the conditional 95% percentile ranges span zero (spatial −0.0454 to +0.0430; provider −0.0639 to +0.0447). The magnitude or direction of attenuation is therefore not independently established.

## Reproduction

From the parent analysis directory, restore north/input/prepare.py inputs and then run:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python crossed/fit/paired.py --draws 999
python crossed/fit/weights_audit.py
python crossed/fit/weight_change.py
```

The summary files include counts, observed differences, support, and conditional bootstrap quantiles. Each region-pair folder gives separate slopes, leave-one-provider ranges, and aggregate bootstrap species differences. Age, recording method and block are not interchangeable with dataset key. Anonymous provider indices are for within-analysis influence checks. A separate dense B2 model and independent tabular aggregation reproduce slopes and weights to better than 8×10⁻¹³ on both matches.
