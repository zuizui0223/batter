# FD37 — physical scaling and support-aware recorded-label transfer: complete, no promotion

Frozen at 0d1530dcad7f3d1f647dd9c67512b91f0f537704 after FD36B. [Run 47466716072](https://github.com/zuizui0223/batter/actions/runs/47466716072), all four jobs successful. Original FD36 roster and admitted/skipped folds reproduced: 14 taxa, seven genera, 45010 original pairs, source-block 44661 scored. Exact input/member hashes and pinned FD36 ZIP checks, 4134022 recorded production checks, maximum numerical replay/identity discrepancy 9.02834074167913e-9, maximum gradient 6.506189023389262e-7. Artifact ZIP digests verified against Actions metadata, IDs 15910017727, 15909033207, 15909107866, 15909292617. This is a post-outcome methodological diagnostic on the same European GBIF archive, not an independent validation or a new biological dataset.

## Fixed primary ridge .1

O=original training-SD scaling; P=physical scales for fractions/R50 (.1) and height (10m), training SD for climate; F=floor sensitivity. WA combined lineage/wing/acoustic R50 interaction; A acoustic, L lineage-only R50 term (both retain original conventional baseline). Higher log score better; N neutral=-.693147. Fallback keeps all scored pairs and gives .5 probability outside training-only support (both endpoints within training marginal ranges and leave-training-block nearest-distance 95th percentile). No test labels used to define support; no threshold tuning.

| Design | Raw support | Weighted support | O WA | P WA all | P WA fallback | P A−L all | P A−L fallback |
|---|---:|---:|---:|---:|---:|---:|---:|
| spatial | 83.21% | 80.85% | -0.746052 | -0.782322 | -0.745599 | -0.001923 | -0.004441 |
| source_block | 76.53% | 69.73% | -0.766724 | -0.783339 | -0.732342 | -0.003954 | -0.003695 |
| genus_block | 82.05% | 77.14% | -0.753112 | -0.761754 | -0.709021 | 0.004918 | -0.000256 |
| bands | 75.20% | 63.40% | -4.522305 | -0.809476 | -0.724238 | 0.004900 | 0.002806 |

The frozen general methodological gate fails: P WA improves only whole-band transfer, not the other three designs. Bands worst-fold max absolute logit 1210.5454 -> 12.0597 and southern held band WA -14.2092 -> -.8933; aggregate -4.5223 -> -.8095. Fixed floor sensitivity band WA -.7919, max absolute logit 11.8124. Physical scaling changes effective ridge penalty as well as numerical scale, so no causal attribution of the entire difference to extrapolation alone. Support in southern held band only 3.46% raw and 10.74% weighted; overall band 75.20% raw and 63.40% weighted. Thus preventing extreme extrapolation is not calibrated transfer. Fallback improves P aggregate WA in all four designs relative to P always but remains worse than neutral. This improvement is descriptive and includes neutral predictions on rejected rows; no claim of better predictive skill on accepted rows.

All four targeted acoustic gates false. All 12 policies/scaling/penalty summaries per design (48 aggregate A−N comparisons) negative. At primary P always, A−L positive only for genus+block and bands, negative for spatial and source+block; with fallback positive only bands. Accepted-only acoustic scores at P .1 are -.753281/-.739130/-.708072/-.741478 (spatial/source/genus/bands), all below neutral. Even O fallback, despite small positive acoustic increments for genus/bands, remains below neutral. Only spatial passes both 80% coverage thresholds. No favorable arm/subset promoted. Earlier FD36/36B gates remain failed.

## Decision
Close repeated model changes on this same 14-species European archive. Retain the physical scale and out-of-support reporting lessons for a future genuinely distinct dataset or independently designed model. Support is heuristic environmental geometry, not calibrated confidence, individual ecological niche, or conformal probability. Original label comparisons conditional on recorded species, unknown detection and effort. No actual altitude or vertical FD validation, no global causal effect. Main unchanged.
