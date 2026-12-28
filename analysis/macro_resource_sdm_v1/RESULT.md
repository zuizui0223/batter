# Macro-scale climate × documented prey niche — v1

**Decision:** exact documented prey composition has a small promising discriminatory signal at continental scale; it has not established a calibrated gain over the climate-only baseline. The held-genus trait-to-prey surface does not improve on the training-mean trait surface. Diagnose resource representation before integrating a vertical conditional model.

## Scope and source audit

- Europe fixed GBIF bat data DOI 10.15468/dl.8yrbe7: 219,715 records, 38 recorded accepted keys in 138 target-group 2° cells; 18 held geographic blocks (8°). 17 eligible diet-linked bats / 2,346 species-cell rows, 16 trait-panel bats / 2,208 rows. Background = other bat records in surveyed cells, not absence. Some rare/out-of-range recorded keys excluded by eligibility.
- BatPest linked exact prey taxa, strict Logghe trait overlap: 143 species, all documented in at least one grid. 138/138 GBIF API facet requests reconciled, 19,734 prey-cell counts, 14,532 documented prey-cell pairs, summed cell query counts 10,984,553 (can include boundary duplication; not individually downloaded occurrence records). Query dates, URL, counts, and signatures retained in gzip JSONL. GBIF records have heterogeneous licenses and detection biases; only aggregated counts are stored, not individual source records.
- WorldClim 2.1 10-minute BIO1/4/5/6/12/15, 1970–2000 normals, all 138 cells with valid climate; mean land pixels in each cell. See climate_receipt.json. Old climate normals compared to 2010–2025 occurrence period.
- Logghe et al. (2025), DOI 10.15468/75g5z9, licensed CC BY-NC 4.0; source version and checksum pinned in earlier prey_functional_traits_v1. Derived numeric traits for the selected 143 species used for noncommercial research; no full source table redistributed.

## Frozen comparisons

All models on identical species/cell support per panel. Ridge logistic on cell documentation (not occupancy) with spatially held blocks and training-only scaling. Positive delta log loss means improvement.

| Model, exact panel | Species-macro AUC | log loss | Brier |
|---|---:|---:|---:|
| climate | .78908 | .49614 | .14649 |
| climate + prey reporting | .80117 | .50346 | .14642 |
| + diet order composition | .80307 | .50310 | .14596 |
| + exact prey portfolio | .80508 | .49594 | .14471 |

Exact vs order: mean delta log loss +.00716 (10/17 species; descriptive geographic block bootstrap 95% interval -.00115 to +.01997), delta AUC +.00202. Exact vs climate: delta AUC +.01601, log loss +.00020 (interval -.04694 to +.03056), Brier gain +.00178. The AUC gain is not clean evidence of resource-specific effects, since reporting alone adds .01209 AUC and worsens log loss.

Held-genus joint trait predicted profiles (size, forest association, dispersal) vs training-mean traits: delta log loss -.00126 (7/16 species; descriptive interval -.00223 to -.00048); AUC -.00056. Known profile oracle also fails to improve mean log loss. The pretrained diet trait predictions are held-genus, but candidate pool includes prey known from those genera; not full novel genus transfer.

## Post-result diagnostic (explicitly exploratory)

- 73.64% of candidate prey × cells documented. Median prey taxon documented in 80.43% of cells; 75/143 taxa present in >=80% of cells. Median cell candidate richness 114.5/143.
- Median correlation between joint trait-weighted and training-mean trait-weighted resource surfaces .999961; median correlation between joint trait surface and candidate richness .997672. Median absolute score difference .00220. At this grid scale, trait weighting produces almost no spatial discrimination beyond general richness. This is a property of the current candidate pool, spatial grain and kernel, not proof that traits or food are irrelevant.
- Same spatial folds, exploratory within-order centered log GBIF reporting counts (NOT abundance) added to exact incidence: AUC .81119, log loss .48997, Brier .14216. Relative reporting alone AUC .80683, log loss .50088. Both vs climate gain .02212 AUC and .00617 log loss. Could reflect taxon-specific reporting or abundance; no causal/resource density claim, no confirmatory inference. Independent standardized prey monitoring or finer-grain blocks required.

## Next empirical step

Test finer grain (1° then 0.5°) on fixed spatial holdouts and broader prey taxon pool, with completeness controls and independent arthropod monitoring where possible. Measure trait-weighted resource surface contrast (not just occurrence) before vertical integration. Horizontal climate+resource SDM is NOT an empirical 3D SDM; local microclimate, substrate/vegetation constraints, resource heights and detection must be separately modelled.

## Replay
Python 3.11+ with pandas >=2.2, numpy, scikit-learn, requests, rasterio. From this directory: `python fit.py`, `python validate.py`, `python diagnostic.py`. Inputs (including pre-existing PR #160 predictions) are in the parent branch and this directory. `python acquire.py` refreshes GBIF online facets (mutable, do not overwrite frozen evidence for replay); it pins source trait ZIP checksum, downloads WorldClim and retains query cache alongside repository. Query dates and hashes recorded. No raw occurrence-level data exported. Full fixed model log and held predictions included.
