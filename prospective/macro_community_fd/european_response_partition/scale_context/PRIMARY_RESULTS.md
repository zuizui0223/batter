# European bat vegetation-profile scale experiment — primary six-grain result

Date: 2026-12-02. The fixed source and study were reconstructed in GitHub Actions [run 46821074090](https://github.com/zuizui0223/batter/actions/runs/46821074090) after the prospective-for-new-outcomes [design freeze](DESIGN.md). The original 1-km forest-profile effect was known before the new grain choice. This is a **matched, exploratory scale-of-predictor-context analysis**, not a coarse-grain SDM or an independent field replication.

## Result: site-level 1–2 km profiles retain extra information, broader context does not

Scores are nats per observed label-pair, relative to an identical strong baseline consisting of local CHELSA climate, WorldCover classes, scalar GVSM RH98, topography, LC100 leaf types and GEDI height/cover/PAI, **plus contextual RH98 at every coarser scale (2/5/10/25/50 km)**. All six alternative models add exactly one species-specific R50 slope at the named context grain to that same baseline. The species residual + wing-aspect-ratio-shared nuisance basis and ridge 0.1 are fixed, with train-only centering and 5 original ~200-km blocked folds. The response is recorded-label orientation in the exact same 1-km forest cell pairs, not absence, occupancy or flight altitude.

| R50 context | Held-out score | Gain over baseline | Positive outer blocks | Positive folds | Conditional geographic-block bootstrap 95% interval (gain) |
|---|---:|---:|---:|---:|---|
| Baseline | −0.648953 | — | — | — | — |
| 1 km | −0.645531 | **+0.003421** | 25/39 | 5/5 | [+0.000203, +0.007215] |
| 2 km | −0.644860 | **+0.004093** | 25/39 | 5/5 | [+0.000514, +0.008174] |
| 5 km | −0.648824 | +0.000129 | 19/39 | 3/5 | [−0.000988, +0.001243] |
| 10 km | −0.650618 | −0.001665 | 20/39 | 2/5 | [−0.003823, +0.000018] |
| 25 km | −0.649427 | −0.000474 | 19/39 | 1/5 | [−0.001181, +0.000182] |
| 50 km | −0.649225 | −0.000272 | 17/39 | 2/5 | [−0.000973, +0.000444] |

The 1-km model beat the 5/10/25/50-km models in all 5 original folds: relative differences +0.003292, +0.005087, +0.003896 and +0.003694 nats/pair, respectively. The 1-km versus 2-km difference was −0.000671, and the conditional 95% block-bootstrap range [−0.003704, +0.002383] includes zero. We do **not** assert 2 km is the unique optimum or that bat movement/perception has a 2–5 km threshold.

## Audit and support

- The original 1-km recorded-label estimator's five archived TLG+R50 fold scores reproduced with maximum absolute difference **1.67×10⁻¹²**; the original relative-height R50 values regenerated from **all GVSM 2020 native pixels** at their original 1-km cells reproduced with maximum absolute difference **1.36×10⁻¹²**.
- Exactly six native 2020 GVSM RH10/25/50/75/90/98 quantile mosaics were read, with common native validation of **4,165,914 pixels** inside their enclosing source windows and no nonmonotonic native quantile profiles. Each context cell is area weighted from complete native rasters rather than averaged only over occurrence cells. Require >=95% common valid area, RH98>5m, and the same model-trained latitude domain; original 1-km forest eligibility remains fixed.
- **6,970/28,284** original paired comparisons retained on all six scales; **565** unique recorded-cell endpoints, **39** of the original 48 outer blocks, **30** of the original 36 dataset providers, and all **14** taxa. All five geographic test folds contained >=7 independent outer blocks, and all 14 taxa remained in each training fold. This is a strong geographic support selection and limits generalization.
- At 1/2/5/10/25/50 km, the proportion of matched pairs whose sites are in **the same contextual cell** is **0/2.65/7.72/19.10/53.10/60.59%**, respectively. Those pairs have identically zero coarse R50 difference, making higher-grain failures partially mechanical. At 5 km, only 7.72% were such pairs, so within-cell identity is not a complete explanation for the loss of gain; a separate post hoc diagnostic will examine this directly.
- Complete original 1/2/5/10/25 support is **12,245 pairs/45 blocks**, and 1/2/5/10 support is **25,410 pairs/46 blocks**. These were censused before outcome scores. Results from separately evaluating those larger eligible subsets are explicitly post hoc and must not be pooled with this primary six-grain estimate.

The fixed historical input manifests are under `../eu/inputs.json` and the code under `run.py`. The completed artifact **15574633908** reports GitHub SHA256 `037062835225029201209b9992318df80fc6aaffa80d10eeaf56cc38aa170d9e`; its exact ZIP was separately opened and SHA256/CRC verified after download, and internal status was COMPLETE. The archive contains full raster-window SHA256 receipts, exact source URLs, support and fold estimates.

### Scope limits and decisions
Model scores are composite paired-label log scores conditional on a fixed GBIF archive and source/year strata. This is neither 3D SDM nor an estimate of realized vertical use. Detectability, roost records missed by the source filters, map error, climate/forest sampling, provider imbalance, and geographic overlap remain unresolved. Conditional block-bootstrap intervals reuse trained models and are not a test of independent geographic generality. Coarse context is an all-landscape average, including nonforest, and is not an alternate definition of a bat's actual sampled habitat. Follow-up support/different-coarse-cell diagnostics are documented in [POSTHOC_DIAGNOSTICS.md](POSTHOC_DIAGNOSTICS.md), not treated as part of the frozen primary decision.

### Execution stops and recovery
The first attempted run was rejected by incorrect workflow token quoting; the second restored the source but failed at the archived R50 column's CSV type; the third reproduced old five-fold scores but failed before opening rasters because GDAL_CACHEMAX was passed as text rather than integer. Those engineering issues were repaired before calculating any new multiscale ecological score. The successful run is [46821074090](https://github.com/zuizui0223/batter/actions/runs/46821074090). No change was made to the protected main branch or manuscripts.
