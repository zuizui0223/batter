# Trait expression: matched sample and geographic/taxonomic transfer
2026-12-26. Exploratory follow-up to PR #114 (head 6d29ab5818912b08262cdda25afc19822a20ba29; merged main 3b45a28d156f393a2cbb25fb5a9e59ede174756d). No new response observations. Results complement rather than replace the integrated pooled Spearman statistics.

## Data and target
- Non-recorder insectivores: voice_open_v1/results/no_recorder_rows.csv, documented invertebrate diet >=90% from DB accepted keys (unknowns excluded). Peak and mass complete subset has 5 regions, 29 taxa, 35 species-region rows, same five regions as integrated analysis. Direct bone comparison requires 3 regions / 12 taxa, so no claim of stronger effect than bone for insectivores. Wing-loading complete subset: 5 regions, 24 taxa.
- Phyllostomidae: DB v1.2 forest_species, capture upper-share only; same duplicate/exclusion rules as current.py; within forest pooled mean share per species, bone from trait_basis 'used in the synthesis'. Complete bone+mass: 23 forests, 51 species, 267 rows. With peak too: 23 forests, 40 taxa. Fruit guild: 20 forests, 32 taxa. No rank-only mean-height sites.
- All model comparisons use identical records with required traits in each sample. At least four taxa per forest in primary test, three as sensitivity. Response and covariates converted to within-forest ranks centered on 0, range width 1. This is a conditional ordering task: held species list and traits are supplied, held response ranks only score predictions. Capture/sighting endpoints differ and measure relative record share, not absolute heights. Forest-equal WLS, no learned held forest intercept. Model 'no_traits' predicts centered rank 0. MSE lower is better; pair accuracy with ties scored 0.5 and tied observed ranks omitted.

## 1. Cross-validation
One forest held; stricter folds also remove every occurrence of the held species or held genera from training. Require >=2 eligible training regions after purge. Insect geographic blocks: all Neotropics, Australia or Africa held, with equal test-region scoring (5 test regions, 3 geographic blocks).

| Sample | Holdout | Folds scored | Mass MSE | Target trait MSE | Improvement vs mass | Pair accuracy (mass/trait) |
|---|---|---:|---:|---:|---:|---|
| Insect core | region | 5 | .08399 | .05653 | 32.7% | .786/.842 |
| | region + species purge | 5 | .0847 | .0562 | 33.6% | .786/.842 |
| | region + genus purge | 5 | .0892 | .0628 | 29.6% | .786/.842 |
| | geographic block | 5 | .0826 | .0560 | 32.2% | .786/.842 |
| Phyllo core | forest | 23 | .1045 | .0797 | 23.8% | .543/.691 |
| | forest + species purge | 23 | .1097 | .0843 | 23.2% | .461/.691 |
| | forest + genus purge | 21 | .1168 | .0879 | 24.7% | .460/.670 |
| Phyllo fruit | forest + genus purge | 16 | .1119 | .1060 | 5.3% | .596/.637 |

Target trait alone: −log peak for insects, log digit ratio for phyllostomids. Core genus-purge MSE beats trait-free model (.10271 and .10735); it beats mass for 5/5 and 18/21 respectively. Iwokrama and Paracou in phyllo genus purge have no eligible training regions, excluded explicitly, not imputed. Four fruit folds likewise unscorable. Peak + mass is worse than peak alone in insect core, so adding body mass is not a prediction improvement. On wing-loading matched insect data (24 taxa), genus-purged all-trait MSE .0746 vs mass+wing-loading .1077; family+mass+peak .0433 vs family+mass .0670, exploratory. On phyllo peak/mass/finger complete data (40 taxa), genus-purged all-trait .0890 vs .1257 without finger. Insect matched finger panel only 3 forests: no genus-purge folds estimable; no valid direct bone-vs-voice comparison across novel genera. Categorical context combines family for insects or observed foraging guild for phyllostomids; unseen category coefficients are not informed by training.

## 2. Within taxonomic groups
Retain rank scale from matched forest, then project out forest×family (or genus) means and residualize by mass rank. One forest-level sign-flip test of residual score (exact for <=15 forests, 9,999 random signs otherwise with plus-one correction). These are exploratory cluster tests, not full phylogenetic models; shared taxa across forests can violate exchangeability and no multiplicity adjustment. Small numbers of insect regions give low resolution.

| Sample | Within | Forests | Taxa | Partial r | Sign-flip p |
|---|---|---:|---:|---:|---:|
| insect | family | 5 | 26 | .518 | .125 |
| insect | genus | 2 | 9 | .157 | .500 |
| phyllo | genus | 19 | 28 | .402 | .0104 |
| phyllo fruit | genus | 18 | 23 | .339 | .076 |

Observed non-tied pair directions, no inferential independence: insect within-family 34 pairs in 4 regions, region-equal peak accuracy .858 vs mass .778; between-family 77 pairs in 5 regions, .869 vs .796. Insect within-genus only 8 pairs in 2 regions. Phyllo within-genus 69 comparisons in 19 forests, direction accuracy .625 vs .567 (mass), with all between-genus pairs .698 vs .547. Hence neither trait link is merely a contrast of unrelated taxa, but the insect within-family evidence is suggestive and within-genus evidence underpowered. Genus-purge transfer is not fully phylogenetically independent (families recur). Fruit-only results weaker.

## Interpretation
The best supported new statement is functional traits predict *relative* vertical ordering beyond mass in held forests and even when excluding held genera from training. Direct recorder-independent peak result is exploratory and selected after prior data inspection; no independent new-data confirmation. Bone result stays strong in phyllostomids and a within-genus sensitivity; neither group × trait interaction nor a mechanistic partition of independent bone/acoustic effects is established. Sampling and detectability of captures/sightings may still depend on morphology/behavior. Do not infer absolute heights or a validated 7-layer 3D SDM from rank performance.

## Reproduction
OPENBLAS_NUM_THREADS=1 python run.py from this directory or another cwd. Requires DB tables and PR114 no-recorder rows, pandas/numpy/scipy. holdout.csv.gz stores fold scores; summary.csv aggregates nonmissing folds; coverage.csv records matched populations; within_taxonomy.csv and pair_taxonomy.csv record taxonomic diagnostics.
