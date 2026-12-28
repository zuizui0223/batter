# Macro resource SDM v2 — finer resolution does not rescue geographic occurrence-based resource niches

**Decision:** 1° resource occurrence surfaces have somewhat less prey-incidence saturation, but do not yield a robust improvement over the enclosing 2° resource surfaces on the same child responses. Conditional resource composition largely removes the general richness correlation, but held-genus trait-derived food profiles still provide no reliable increment in predictive performance. Within-parent ranking likewise does not improve held log loss. Do not proceed to 0.5° as a default; prioritize independent resource quantity, completeness/detection, or trait–interaction evidence.

## Scale and verification
- Same fixed European bat records and exact prey candidate pool as v1 (PR #161); 1° target-group cells >=10 bat records. 219,053 bat records, 38 recorded keys, 280 cells, 124 enclosing valid 2° cells, 18 spatial holdout blocks; 17 fixed/18 expanded exact-panel species and 16 fixed trait-panel species.
- 280/280 successful independently queried GBIF facets, 143 prey taxa, 40,040 prey-cell counts, 27,838 nonzero pairs. All prey taxa documented somewhere. Total counts across cell responses 9,814,357, potentially duplicated at cell boundaries; **not** measured prey abundance or individually downloaded records. 40,040 nested child-parent taxon counts checked: zero child counts above enclosing parent counts.
- Six WorldClim 2.1 10-minute historical climate normals (1970–2000). Fixed 8° held geographic blocks; target-group background is not true absence. Unequal geographic cell area, reporting intensity and taxon-specific detection are limitations.
- 182,140 held model predictions. Fixed cohort same as v1; 1° enables additional exact-panel Myotis crypticus. Same candidate and source hashes retained; no raw GBIF individual records redistributed. Logghe et al. DOI 10.15468/75g5z9, CC BY-NC 4.0. GBIF bat snapshot DOI 10.15468/dl.8yrbe7.

## 1. Resolution

Prior v1 2° saturation 73.64% over 138 cells vs 69.53% at 1° over 280 cells; for **identical child support**, coarse (parent values repeated by child) 79.41% vs fine 69.53%. 65/143 prey occupy ≥80% of 1° cells (v1: 75). A lower fraction does not by itself demonstrate improved detection.

The following are held predictions of the same 1° bat response, using identical child climate and parent+child reporting covariates; no comparisons across different response units.

| Model (17 fixed species) | AUC | log loss | Brier |
|---|---:|---:|---:|
| Child and parent reporting controls | .77184 | .45802 | .13270 |
| 2° exact food portfolio | .78310 | .44638 | .13041 |
| 1° exact food portfolio | .77178 | .46007 | .13263 |

Coarse exact vs reporting: Δlog loss +.01164 (descriptive spatial block bootstrap interval +.00094 to +.02852). Fine exact vs coarse: Δlog loss −.01369 (−.03200 to −.00488), ΔAUC −.01132. Coarse data may smooth reporting error or reflect broad-range similarity; this is not established evidence that biological food niches are inherently coarse.

V1 replication on 1° response: climate AUC .73146, reporting .76509, order .76725, exact .76901. Climate→exact log loss +.00901 (interval −.01922 to +.02995), while reporting→orders and orders→exact have negligible gains. Raw trait-predicted vs mean profile Δlog loss −.00139 (−.00260 to −.00044).

## 2. Conditional resource composition

Each order's prey compatibility score is normalized relative to its candidate pool and observed composition, with a fixed pseudocount. It is a resource-composition score, not density. Correlations below are the medians of fixed-species/endpoint surface correlations on the common child support.

| Method on 1° resource | joint vs candidate richness r | joint vs mean r | held Δlog loss, joint vs mean |
|---|---:|---:|---:|
| Raw trait-weighted incidence | .99740 | .999959 | −.00121 (−.00242, −.00025) |
| Conditional incidence | −.21040 | .99213 | +.00191 (−.00177, +.00771) |
| Conditional log reporting | −.07163 | .98915 | +.00170 (−.00426, +.00705) |

The representation problem is partly repaired, but relative predicted and generic trait surfaces remain nearly collinear; neither conditional joint model improves log loss vs the reporting baseline (−.00683 incidence; −.00421 log reporting). Actual known-profile oracle likewise does not establish an adequate predictive signal. A positive small gain vs mean alone is not sufficient evidence of a biological niche model.

## 3. Local contrast within enclosing macro grid

Pre-fit secondary analysis uses same-parent positive/background children, fixed 17 bats: 304 held bat-parent combinations, 679 held pairs (695 possible; minimum training mixed parents excludes 16 pairs). Trait panel 16 bats, 289 combinations and 648 pairs. Parent-weighted, spatial block held-out pair ranking. Outcome is documentary status, not true absence.

| Model | pair log loss | ranking accuracy |
|---|---:|---:|
| Untuned null probability 0.5 | .69315 | .5000 |
| Climate | .73991 | .5159 |
| + reporting | .76394 | .5504 |
| + known order & exact incidence | .79576 | .5218 |
| + conditional exact log-reporting | .77526 | .5604 |

Exact log-reporting gives +.0101 accuracy vs reporting, but −.01132 log-loss gain (worse). All models have held pair log loss worse than 0.5 null. Trait conditional incidence joint vs mean Δloss −.01374; log-reporting joint vs mean −.00137. No reliable local ranking probability gain. This is **not** a within-forest or vertical test, only a contrast within shared 2° macro geography.

## Scientific interpretation and next decision
- Grain reduction alone does not solve resource proxy limitations. GBIF incidence and count can represent documentation, not prey availability or standardized sampling.
- Resource composition conditional on order removes much of the general-richness dependency, but a few trait means still do not describe diet selection well enough. Candidate universe includes previously known diet taxa, including held genera, so not full unknown-genus discovery.
- Next prioritize a genuinely different measurement/model: standardized arthropod abundance or detection-calibrated resource surfaces and direct trait × prey interaction prediction, then verify independent food height/vegetation structure. Avoid making a stronger SDM claim merely by adding z or by further shrinking GBIF grid cells. A 3D realized niche also depends on forest microclimate and flying space; not simply food.
- All gain intervals are descriptive block resamples, not independent fold hypothesis tests. Count models are relative *reporting* sensitivity, not biomass. Results not causal.

## Reproduction
Python 3.11+, numpy, pandas >=2.2, scikit-learn, requests, rasterio. Run `python fit.py`, `python validate.py`, `python within_parent.py`, `python validate_within.py` from this directory with v1 and prey_functional_traits_v1 from parent branch. Frozen acquisition receipts retained. `python acquire.py` refreshes mutable GBIF queries; do not overwrite frozen inputs for replay. First fit output used 10-digit probability serialization; extreme held probabilities caused validation log-loss discrepancies (max species/model difference ~4.3e-5). Re-export using full 17-significant-digit probabilities and round-trip parsing, no model/fit settings changed. Full precision predictions split by panel for storage.
