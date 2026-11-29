# Predicting records of a held-out provider or geographic block

This test asks if different species-specific responses to R50 must be fitted in the two latitude bands. It trains on records from both bands, excluding the held-out units in both. Every candidate includes a separate conventional baseline (species-by-climate, land cover and RH98, with the original aspect-ratio nuisance projection) for each region. The shared-R50 model uses one coefficient for each species across regions; the interaction model allows these slopes to vary by region. A conventional baseline without either R50 term is fitted independently. All changes below are differences in the logarithmic score assigned to the actual recorded label allocation, in nats per matched comparison. Scores are balanced over providers, crossed matching strata, regions and sampling groups. Both forms of matching were defined before outcomes were examined. The prediction design designated provider × pair as its primary analysis and same-year matching as a sensitivity; the separate coefficient comparison used same-year matching as primary.

| Matched within both latitude bands | Held out | Complete-training-roster test comparisons S / N | Shared R50 vs no R50 | Improved providers | Additional gain from region-specific R50 | Improved providers |
|---|---|---:|---:|---:|---:|---:|
| Provider & species pair | Provider | 25,269 / 16,863 | +0.00180 | 5/6 | −0.00085 | 2/6 |
| Provider & species pair | Physical block | 25,269 / 16,863 | +0.00120 | 4/6 | −0.00189 | 2/6 |
| Provider & species pair | Both | 25,269 / 16,831 | +0.00173 | 5/6 | −0.00086 | 3/6 |
| Provider, year & species pair | Provider | 22,363 / 16,414 | +0.00386 | 6/6 | −0.00128 | 2/6 |
| Provider, year & species pair | Physical block | 22,363 / 16,414 | +0.00247 | 3/6 | −0.00183 | 3/6 |
| Provider, year & species pair | Both | 22,363 / 16,382 | +0.00390 | 6/6 | −0.00100 | 2/6 |

“Both” is the supplemental joint holdout: when scoring a particular provider–block cell, all observations of the provider and all observations in that physical block are removed from training. One joint fold lacks a full connected 10-species training network in each matching design; it contributes 32 northern comparisons under the fold-supported sensitivity. For strict same-year matching this yields shared and interaction gains +0.00392 and −0.00100, respectively. The other two individual holdouts support all 10 species in every training fold. There are 116 matched provider–pair strata or 332 matched provider–pair–year strata, involving 40 distinct unordered species pairs in each case. The strict match represents 35 physical blocks, 21 southern and 22 northern. A physical block can occupy both bands: its identifier is always held out jointly. The sampled comparison counts in a single provider under strict matching range from 30 to 17,543 summed over regions. One provider contributes just one eligible provider–year–pair stratum.

Under same-year matching and holding out providers, the shared term's provider-resampled interval is [+0.00236,+0.00535]; the additional region interaction's interval is [−0.00259,−0.000009]. Holding out both provider and block gives [+0.00238,+0.00532] and [−0.00214,+0.00013]. Holding out blocks alone gives [−0.00022,+0.00504] and [−0.00569,+0.00115]. Without year matching, all corresponding shared-term intervals include zero. These are descriptive percentile ranges of the six equal-weight out-of-fold provider means; training sets overlap, and six units do not establish population-wide provider or geographical coverage. Improving in six providers under same-year matching does not demonstrate direct transfer of a model trained in one region to an entirely unseen region. Both regions contribute training observations.

For same-year matching the shared R50 term increased scores separately in both latitude bands: +0.00458 in S and +0.00314 in N for withheld providers; +0.00477 and +0.00303 for joint source/block holdout. Endpoint scales are computed only on retained training rows in each fold. Equal mean penalties on the two region-specific coefficient vectors ensure that adding the R50 interaction preserves the penalty for a purely common response. All fitted models retain the historical ridge strength 0.1; there was no model or penalty selection across holdouts. The comparison is conditional on supported providers, years, species pairs, forests and the extrapolated northern structural map.

## Score on documented methods

This exploratory check keeps the trained provider-holdout models from the six-provider, year-matched design and scores only comparator endpoints with the same documented nonblank normalized protocol, basis of record, provider, year and species pair in both regions. All eligible distinct-location pairings are enumerated without the 128-row cap in that test; nothing about the outcome changes the training set. It uses 1,733 southern and 976 northern comparisons in 131 shared strata, 31 species pairs, nine taxa, seven normalized protocol values and just two completely held-out providers.

| Documented test support | S/N comparisons | Matched strata | Shared R50 vs baseline | Regional vs shared R50 |
|---|---:|---:|---:|---:|
| Provider A | 156/127 | 1 | +0.003535 | +0.000771 |
| Provider B | 1,577/849 | 130 | +0.000733 | +0.001028 |
| Providers equally weighted | 1,733/976 | 131 | +0.002134 | +0.000900 |

The positive gains concern these two sources. The shared term's gain separately by region was −0.000149 in the south and +0.004417 in the north. Dropping one scored physical block at a time and recomputing matched weights yields shared-term gains from −0.003379 to +0.003118. The slight advantage for the regional term on this strict subset differs from the six-provider comparison. A single pair/stratum represents one of the two providers; documented matching leaves too little independent source coverage for a provider-population interval or broad regional conclusion. Protocol text equality does not guarantee identical effort or detection.

## Reproduction

From the enclosing analysis directory after restoring the inputs in north/input:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python crossed/predict/validation.py
python crossed/predict/validation.py --joint
python crossed/predict/check.py
# After rebuilding the documented source input under crossed/protocol:
python crossed/predict/method_validation.py
```

results.json and joint_results.json contain all estimates, per-region contrasts, fold counts and source/block deletion diagnostics. provider_scores.csv and joint_provider_scores.csv contain only anonymized scores; an index denotes the order among contributing providers in each result, not a public identifier. validation_check.json reports an independent dense-design and numerical-fit check for all three candidates. Explicit hierarchical weighting gives the same row weights. The three held-out score vectors agree with the sparse implementation within 7.3×10⁻¹¹ nats in the independently checked provider fold.
