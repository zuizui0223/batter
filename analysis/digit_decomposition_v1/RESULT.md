# 翼指比の分解：第3指・第5指と鉛直順位（探索的マクロ比較）

Base: `60d6cf8b87d66a403901a4c7d2629063c8eef4a5` (2026-12-26). No new external data, no change to database tables. Follow-up to trait_transfer_v1. This analysis concerns species-level capture/recording ranks, not direct flight performance, absolute height, causal effects or 7-layer SDM validation.

## Main finding

In Phyllostomidae (23 forests, 41 species, 229 forest-species records), longer digit III predicts higher rank and longer digit V predicts lower rank, conditional on one another, forearm length and body mass. The contrast is more transferable than fitting two independently varying coefficients.

| Model / panel | Digit III: +10% | Digit V: +10% |
|---|---:|---:|
| Forest-centred, equal forest weight; forest-cluster interval | +0.292 [0.211, 0.374] | -0.364 [-0.492, -0.237] |
| Phylogenetic REML, exact tips (34 species) | +0.152 [0.006, 0.298] | -0.315 [-0.468, -0.163] |
| Within genus and forest (18 forests, 23 species) | +0.439 [0.066, 0.812] | -0.507 [-0.762, -0.253] |
| Castillo-only (22 forests, 38 species), phylogenetic REML | +0.169 [0.020, 0.318] | -0.340 [-0.496, -0.184] |
| Castillo-only minimum component n >= 3 (22 forests, 27 species), phylogenetic REML | +0.221 [0.037, 0.405] | -0.482 [-0.684, -0.280] |
| Add conventional wing aspect ratio & wing loading, phylogenetic REML (23 forests, 29 species) | +0.294 [0.138, 0.450] | -0.523 [-0.738, -0.308] |

Units: change in normalized within-forest rank (range -0.5 to +0.5) per 10% longer digit at fixed other predictors. Approximate 95% intervals; exploratory and unadjusted for multiplicity. Forest-cluster intervals alone do not model repeated species across forests. Phylogenetic REML includes species and phylogenetic covariance, and projects out forest means; not a full measurement-error model. Within-genus minimum n>=3 intervals overlap zero. No claim that V is stronger than III: the joint model can be reparameterized by log(D3/D5) and mean log digit extent relative to forearm. The ratio contrast is positive across models; the extent coefficient is not consistently separated from zero. Fruit-only (19 forests, 27 species) phylogenetic intervals for both digits cross zero; acoustic insectivores (9 forests, 35 species) also do not support decomposition. Taxonomic and method scope matters.

## Transfer

Compare identical complete cases within each panel. Predictions of centred relative rank for species in a withheld forest (not species occurrence, abundance or absolute heights). Equal-weight mean of forest MSEs; fold training and evaluation centred separately by forest, using the known candidate species traits only. The forest+genus test removes every test-forest genus from training; require >=2 training forests and full design rank.

| Phyllostomidae models | Forest (23) | Forest+genus (20) |
|---|---:|---:|
| Forearm + mass | 0.1097 | 0.1401 |
| Ratio alone | 0.0869 | 0.0973 |
| Forearm + mass + both digits | 0.0884 | 0.1471 |
| Forearm + mass + ratio | 0.0877 | 0.1164 |

Ratio alone improves over size by 20.8% and 30.6%, respectively (17/20 double-block forests); over the two-digit full model by 33.9% on double-block folds (15/20). Amana (1 training forest), Iwokrama and Paracou (none) cannot be scored with both blocks. Castillo-only and n>=3 sensitivity maintain lower double-block MSE for ratio than size or joint models. This is an internal transfer test on an existing DB, not prospective independent external validation.

On the conventional-wing complete-case panel (33 species, 23 forests), the size+AR+WL model vs ratio alone has MSE 0.1081 vs 0.0875 (forest) and 0.1775 vs 0.0958 (forest+genus, 19 forests); joint digit addition yields 0.0860 and 0.1398, respectively. Conditional ratio coefficient with all conventional traits and exact phylogeny +0.330 [0.161,0.498]. The MSE advantage of ratio-only is especially visible when excluding test genera; more complex models can be unstable with small training sets. No claim of a universal optimal model across taxa.

## Data and controls

- Five traceable source collections supply complete D3, D5 and FA triplets (208 source/specimen-summary groups, 133 species): Castillo-Figueroa 2020 (86 species), Husson 1962 (59 specimens / 10 species), Byamungu et al. 2021 (7), Roemer et al. 2019 table IV (23), EuroBaTrait CACCHI (33).
- Same-source summaries need not share identical individuals or sample sizes across components. Unknown life stage is not proof of adulthood. Exclude DB-marked estimated/hold, known juvenile/subadult, ratio-only CT values, incomplete or range-derived values, and the flagged Castillo Molossops temminckii anomaly. Average log lengths within source then across sources with equal weight; record exact source triplets.
- In 26 species represented in multiple sources, median within-species source SD: log ratio 0.01468, log D3/FA 0.03050, log D5/FA 0.04741. Ratio aligns with prior DB ratio (Spearman 0.994, 133 species). These are source-agreement diagnostics, not measurement error propagation.
- Use existing database mass, aspect ratio, wing loading and exact-key phylogeny. Keep capture and recording panels separate; repeat same forest/species observations aggregated as specified in run.py; normalized ranks computed among the matched species, ties averaged. Sensitivity to minimum 3 instead of 4 species per forest is included in results.
- Individual metacarpal and phalanx components cannot be linked to the present forest panel: available Briones component records have no overlapping forest species; Rubio D3 without terminal phalanx is not the same full-length trait. Thus this is a whole-digit skeletal proportion, not evidence identifying particular bones or aerodynamic forces.
- Observation bias, study-specific measurement protocols, phylogenetic uncertainty, selective trait availability and absent direct flight measurements remain limits. These analyses are exploratory after the prior wing-ratio finding; they refine interpretation and do not establish ecological causation.

## Interpretation for manuscript

Relative investment in digits III and V is a more specific skeletal correlate of community vertical ordering than total digit length or conventional wing descriptors alone. This supports a morphological axis alongside the separate acoustic frequency axis in insectivores. Do not interpret the taxon-specific evidence as a universal bone-acoustic partition, independently measured lift/drag, or competition. Retain the wing ratio as the parsimonious predictor for transfer. Next step: test whether the skeletal contrast remains informative within shared diet/foraging guild while measuring actual overlap and observation effort.

## Reproduce

From repository root with Python, NumPy, pandas, SciPy, matplotlib:
```
python analysis/digit_decomposition_v1/run.py
python analysis/digit_decomposition_v1/source_audit.py
python analysis/digit_decomposition_v1/wing_geometry.py
python analysis/digit_decomposition_v1/draw.py
```
Files: paired_source_rows.csv, traits_*.csv, source_agreement.csv, prior_ratio_comparison.csv, coverage.csv, coefficients.csv (all fitted panels), holdout.csv.gz (fold results), summary.csv, wing_geometry_effects.csv, wing_geometry_holdout.csv and digit_decomposition.png. Inputs use database/tables plus existing voice_bone_v1 phylogeny and new_sources_v1 keys.
