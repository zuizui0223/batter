# Same-guild skeletal contrast and documented plant diet overlap (exploratory)

Base main f98a4567b014c050010a5e23e7b02b55eed1f3eb, 2026-12-26. Follow-up to digit_decomposition_v1. No new external sources or database edits.

## Design

- Use the previous direct paired D3/D5/forearm species means, body mass and Phyllostomidae capture forest_species records (same exclusions and aggregation, minimum 4 matched species/forest). Rank species within the full matched forest cohort; retain this rank when subsetting pairs or phylogenetic tips. Raw upper-share difference is a sensitivity outcome, not height in metres.
- Build all lexically oriented species pairs within each forest sharing the reviewed DB foraging_group; pair differences use a common sign convention. There are 651 pair-forest rows (221 unique pairs), 23 forests, 39 species. Fruit dominates (611 rows), so not a broad nonfruit replication.
- Food links use unique recorded plant genera/binomial strings (no taxonomic synonym resolution, not biomass or consumption frequency), at least 3 recorded genera/binomials per species for the corresponding overlap panel. Same study+locality+binomial matches require nonmissing exact labels but can represent broad areas outside the focal forest. Diet L1 <=20 is an exploratory sensitivity based on available four percentage fields, not local diet measurements. No missing link is interpreted as true absence.
- Pair regression through origin on signed differences, equal total forest weight, body mass and forearm, ratio or both digits. Approximate intervals use the larger of leave-one-forest and leave-one-species jackknife SEs (not a fully joint dyadic covariance); sparse panels not fitted. These intervals are exploratory, without multiplicity correction. Independently fit species-row exact-tip phylogenetic REML with forest×guild or forest×guild×genus fixed-effect projection and species/phylo covariance; do not treat pair rows as independent in that model. Single-source and minimum component n>=3 sensitivity use the prior source tables.
- Effort sensitivity uses primary layer_records keyed by landscape, source, panel; require positive effort for every layer row in that group. Pooled labels without exact key excluded. This is not a detection probability model. All 16 effort-complete forests are nested in the primary panel. 
- CV: withhold forest, and remove all genera present in its eligible test pairs from training in a second test. Pair forecast within known candidate species. Require >=2 training forests and full design rank; report common scorable folds across models, equal forest means, and zero-separation MSE. Sign accuracy excludes exactly tied observed ranks. A model may improve over size but not over zero or 50% sign accuracy.

## Findings

### Same guild and genus is a more specific but limited signal
Exact-tip REML on standardized forest rank (coefficient per 10% longer digit, holding other digit and size fixed):

| Panel | Forests / species in phylo fit | D3 | D5 | Ratio (separate model) |
|---|---|---|---|---|
| Same guild | 23 / 32 | +0.071 [-0.152,0.293] | -0.202 [-0.432,0.028] | +0.134 [-0.056,0.323] |
| Same guild and genus | 18 / 18 | +0.498 [0.137,0.859] | -0.499 [-0.791,-0.207] | +0.499 [0.216,0.781] |
| Same guild/genus, Castillo only | 14 / 17 | +0.245 [-0.456,0.945] | -0.346 [-0.638,-0.055] | +0.355 [0.071,0.639] |
| Same guild/genus, complete effort | 11 / 18 | +0.298 [-0.148,0.743] | -0.389 [-0.774,-0.003] | +0.361 [-0.005,0.727] |

The same-guild+genus primary panel also retains the D3/D5 directions for raw upper share (phylo D3 +0.548 [0.073,1.024], D5 -0.569 [-0.874,-0.264]). Species-delete pair jackknife intervals include zero for both digits even in this subgroup; the ratio interval is [-0.025,0.992]. Thus the stronger phylo result is conditional on modeling assumptions, not proof of independent digit effects within all guilds. Castillo n>=3 within-genus fit is very sparse (7 tips); the ratio interval is wide and joint fit unavailable. Fruit-only phylogenetic fit gives no clear support.

### Fruit species with documented shared plants

493 pair-forest rows, 135 distinct pairs, 23 forests, 22 species sharing at least one plant binomial and each with >=3 reported binomials. Size-adjusted paired contrast:
- Rank D3 +0.693 [0.100,1.287], D5 -1.025 [-1.952,-0.098]; ratio +0.709 [-0.038,1.455].
- Upper-share D3 +0.573 [0.133,1.013], D5 -0.819 [-1.553,-0.085]; ratio +0.584 [0.012,1.156].
- Exact same study/locality/binomial (342 rows, 19 species): all direct rank intervals cross zero. Castillo-only and n>=3 give positive ratio and opposing joint estimates in this subset; these are overlapping sensitivity samples, not independent replications.
- Effort-complete shared-binomial subset (276 rows, 16 forests, 18 species): D3 +0.746 [-0.220,1.711], D5 -1.206 [-2.336,-0.077]; ratio +0.770 [-0.413,1.953]. Absolute sizes are not directly comparable to the previous forest-rank model because pair weighting differs.
- Plant genus sharing is nearly universal among the well-documented subset (494/496 rows), so the shared genus result cannot identify an effect of sharing vs not sharing. Shared-binomial results are not additionally phylogenetically adjusted.

### Transfer

| Pair panel | Held block | Folds | Size MSE | Ratio-only MSE | Zero MSE | Ratio sign accuracy |
|---|---|---:|---:|---:|---:|---:|
| Same guild | Forest | 23 | .2217 | .2068 | .2337 | .691 |
| Same guild | Forest + genus | 21 | .2633 | .2336 | .2434 | .681 |
| Shared plant binomial | Forest | 23 | .2014 | .1684 | .2224 | .703 |
| Shared plant binomial | Forest + genus | 18 | .5277 | .2298 | .2431 | .561 |
| Same guild/genus | Forest + genus | 18 | .1773 | .1269 | .1177 | .564 |
| Shared binomial in same study/locality label | Forest + genus | 17 | .4382 | .3108 | .2560 | .337 |

Ratio-only recovers some direction information (shared binomial forest sign accuracy 70.3% vs 57.1% size; double-block 56.1% vs 48.0%), but double-block shared-binomial MSE improvement over zero is only 5.5%; the most restrictive same-study/locality panel does not transfer. Complex models can extrapolate badly, so size-baseline reductions alone overstate evidence.

### Does food overlap itself expand separation?
Among 521 fruit pair-forest rows (22 species, 23 forests) with >=3 binomials each, binomial Jaccard similarity relates weakly to absolute rank difference after forest centering and adjustment for absolute wing ratio, mass, forearm differences, same genus and log min/max documented diet richness: beta +0.278 per full 0–1 Jaccard unit, interval [-0.592,1.149]. For raw upper-share distance: +0.264 [-0.655,1.183]. No convincing evidence of larger vertical spacing from food similarity; diet reporting effort not eliminated. Exact focal forest locality strings match 15 pairs each in BCI (13 sharing) and Rio_Itaya (4 sharing), none in SaltoMorato after matched-trait join. Even these are not necessarily concurrent surveys. No cross-forest causal competition inference.

## Manuscript implication

Skeletal proportions show a reproducible taxon-specific association with vertical use. Matching same guild and genus partly reduces coarse dietary differences, and shared food links are compatible with the skeletal association even among species eating some of the same plants. The narrower samples and conservative intervals do not support a universal independent two-digit mechanism, nor do they show that competition produces spacing. Use as sensitivity evidence beside the principal broader Phyllostomidae finding; keep the acoustic axis separate. Need matched local diet/resource distribution and replicated effort-aware vertical data to test competition versus shared resource response.

## Reproduce

From repository root: 
    OPENBLAS_NUM_THREADS=1 python analysis/guild_matched_v1/run.py
    python analysis/guild_matched_v1/food_overlap.py

Input: database/tables/{forest_species,layer_records,traits,food_links}.csv.gz, prior digit_decomposition_v1 trait estimates and voice_bone_v1 exact-tip phylogeny/new_sources_v1 keys. Outputs are aggregate analyses and pair differences, no food source rows copied. All derived CSVs included; Python syntax checked and scripts executed. 
