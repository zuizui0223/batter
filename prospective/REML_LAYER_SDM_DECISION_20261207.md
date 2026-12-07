# REML two-layer SDM update: completed decision, 2026-12-07

Successful run: [47764478918](https://github.com/zuizui0223/batter/actions/runs/47764478918), commit d4382cc61f18ad5da15bbe3718d30630fae0f898.
Artifact: [reml-layer-sdm-results](https://github.com/zuizui0223/batter/actions/runs/47764478918/artifacts/16034299794). Contains held_rows.csv, held_summary.csv, held_forests.csv, updated_layer_sdm.nc, map_support.csv, map_pairs.csv, map_decision.json. Artifact retention is finite.

## Transfer results (forest-equal mean Bernoulli loss)

| Domain | Holdout | Support | Forests | Rows | Species | Null | Phylogeny | Canopy | Phylogeny wins null | Canopy wins phylogeny |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| capture16 | one_forest | all | 16 | 231 | 89 | .689726 | .609942 | -- | 11 | -- |
| capture16 | one_forest | known | 16 | 187 | 45 | .684500 | .596913 | -- | 12 | -- |
| capture16 | one_forest | novel | 14 | 44 | 44 | .696124 | .588200 | -- | 12 | -- |
| capture16 | five_together | all | 5 | 62 | 30 | .676947 | .708346 | -- | 2 | -- |
| capture16 | five_together | known | 5 | 53 | 22 | .680672 | .678652 | -- | 3 | -- |
| capture16 | five_together | novel | 5 | 9 | 8 | .652340 | .751402 | -- | 2 | -- |
| mapped13 | one_forest | all | 13 | 207 | 73 | .678791 | .644494 | .659746 | 7 | 3 |
| mapped13 | one_forest | known | 13 | 174 | 40 | .674500 | .634935 | .655306 | 8 | 3 |
| mapped13 | one_forest | novel | 11 | 33 | 33 | .695004 | .615259 | .593490 | 9 | 3 |
| mapped13 | five_together | all | 5 | 62 | 30 | .678301 | .707082 | .706918 | 1 | 2 |
| mapped13 | five_together | known | 5 | 53 | 22 | .680782 | .676558 | .678272 | 2 | 1 |
| mapped13 | five_together | novel | 5 | 9 | 8 | .662165 | .747431 | .748390 | 2 | 2 |

Both pre-execution exploratory promotion gates failed. The added canopy term does not improve all-species leave-one-forest-out performance; neither model transfers better than the null across the five jointly withheld forests. This holdout is not a wholly independent geographical validation. The mapped13 canopy subset is matched across models. No statistical claim of significant performance differences or independently replicated field effects.

## Geographic scenarios

Same archived horizontal scores and support: 71 mapped species, 619 horizontal cells, 28,810 species-cells, 2,329 overlapping pairs. Layer sum and finite mask conservation passed. The map is conditional on the old horizontal model, which was not independently revalidated. Upper/lower are survey-relative labels, not fixed metric heights; predicted capture allocation under equal effort is not occupancy.

Median reduction in Schoener D on common cells: archived canopy .12575158, REML phylogeny .12207608, REML canopy .11904531.
Mean species-level predictive interval width for upper allocation: .63364763 and .65627622, respectively; substantial uncertainty remains.

| Pair | Shared cells | Horizontal D | Old canopy D | New phylogeny D | New canopy D |
|---|---:|---:|---:|---:|---:|
| Artibeus lituratus / Carollia perspicillata | 604 | .99131256 | .65682558 | .67818904 | .65146852 |
| Artibeus lituratus / Uroderma bilobatum | 589 | .96741789 | .96183609 | .96740812 | .96223491 |

Interpretation: model-based vertical differentiation can arise from conserved allocation alone; this is not evidence of coexistence mechanisms or verified realized vertical overlap. Keep the map as a conditional scenario; do not promote to a validated global 3D SDM. The principal follow-up should distinguish resource/guild and study/method/region effects using held-source/region contrasts and a priori support rules, not more canopy tuning or forced seven-bin interpolation.
