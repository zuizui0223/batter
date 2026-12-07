# Survey-height alignment decision (2026-12-07)

Successful workflow [47787437682](https://github.com/zuizui0223/batter/actions/runs/47787437682), commit 9c9ab5601b1654d677ee78507d6d185fb63f1bed, artifact [16045386203](https://github.com/zuizui0223/batter/actions/runs/47787437682/artifacts/16045386203). Protocol frozen before scores 769358e389a9e38262c0cb5237b4ff8b67c2ae50; height metadata corrected from Caparu original methods before fitting. Same previously examined capture data, no independent replication. Primary 5 bounded-report forests/26 species/54 rows; expanded 8 forests/29 species/86 rows including three top/placement-height proxies. The actual effort distribution by height is not known. Three of 11 forests excluded for incomplete numerical height bounds, not scores. Caparu source screenshot attempt failed; methods text read at printed p18. Metadata and provenance in layer_height_alignment/height_envelopes.csv.

## Exposure differences (containing 12-km GEDI cell, 5-m bins)

| Forest | Fixed contrast | Aligned contrast | Height gap (m) |
|---|---:|---:|---:|
| Amana | -.131872 | -.346850 | 24.50 |
| BDFFP | .087767 | .047112 | 22.25 |
| Caparu | .025707 | .119839 | 15.00 |
| Madre_Selva | -.281758 | -.083629 | 14.50 |
| Mocoa | -.085867 | .133696 | 13.50 |
| Paranapiacaba | -.336871 | .123992 | 8.50 |
| Pinkaiti | -.236261 | .036694 | 13.70 |
| RioDoce | -.372675 | -.081516 | 13.75 |

Three primary sign reversals (Mocoa, Paranapiacaba, Pinkaiti); all three persist under the reported alternative envelopes and 3x3 neighbor profile. Madre Selva becomes positive in the neighborhood sensitivity, illustrating spatial support uncertainty. PAVD is length-weighted within reported height envelopes, NOT observed net-specific vegetation or effort weights. For Caparu, primary methods report upper placement at maximum possible 8-25 m, compared with introduction 10-30 m; use top proxy only. Amana alternative 26-35 from upper edge 29-35 and net height 3m, not literal individual effort geometry. Pinkaiti/RioDoce alternative lower endpoints are explicit approximate net-depth scenarios.

## Forecast comparisons on matched rosters
Forest-equal marginal capture cross entropy (lower better), previous REML/Ridge model refit on training only. Prior variance fixed 1. No target forest records used in predictions.

| Cohort, holdout | Phylogeny | Fixed profile | Aligned profile | Aligned wins vs fixed / phylogeny |
|---|---:|---:|---:|---:|
| bounded, one forest | .648847 | .903599 | .654315 | 3/5 / 1/5 |
| expanded, one forest | .659853 | .721983 | .684906 | 4/8 / 3/8 |
| expanded, four available forests jointly held | .663413 | .660606 | .728973 | 0/4 / 0/4 |

Bounded block support stops (three train forests, two test). Expanded block four training forests and four test forests, 51/35 rows; one of the original five blocked forests excluded for unknown height bounds. The height-gap main plus other main effects yielded .634207 bounded and .675973 expanded one-forest losses, and 1.137959 expanded blocked. Fixed versus aligned with height-gap term .980390 vs .809246 (bounded one), .716560 vs .700238 (expanded one), .941340 vs .892845 (expanded block); all aligned geometry cases worse than phylogeny. All 3150 scored model-row predictions from two converged starts. No comparison passes frozen promotion gate.

Expanded one-forest focal errors: RioDoce fixed .992128 -> aligned .639371, phylogeny .688522; Paranapiacaba 1.036156 -> .863990, phylogeny .842453. Bounded Paranapiacaba 1.779697 -> .611171, phylogeny .787144. These are retrospective focal readouts on a smaller refitted roster, not independent improvements from the original 11-forest model. Expanded one-forest gain vs fixed .037077, 4/8; smaller bounded gain dominated by one site. All three variants improve mean one-forest loss versus fixed on both rosters but expanded block worsens vs fixed in all three (primary -.068367, alternative -.044441, neighborhood -.093858). Expanded full-fit aligned plant x PAVD .077699 (conditional SD .146370), AR x PAVD -.006935 (.248870), PF x PAVD -.081898 (.140477); bounded .198444 (.187569), .071393 (.159843), -.085823 (.166142). Not direct evidence of attenuation caused by height alignment versus original full roster. No general directional claim.

## Decision
SURVEY_HEIGHT_MISMATCH_PRESENT / GEOGRAPHIC_TRANSFER_FAIL. The contrast itself was misspecified for several studies; interval matching reduces focal errors but does not yield a portable functional model. Do not promote, prune sites, or tune height bands on these held data. Coarse satellite PAVD does not resolve local gap geometry or vegetation at historical net locations. Height intervals here are observation-context covariates, not an identified full continuous-height detection likelihood. To fit such a likelihood, require independent height-specific effort (net positions, dimensions, placement and periods), co-located vegetation, and separately observed detection/activity; current envelopes do not justify converting two-layer counts into a seven-layer realized distribution. Use the existing verified two-layer scenario with limits. Systematic review and acquisition of independently matched sources remain necessary.
