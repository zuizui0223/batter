# V32 diet-conditioned stratum follow-up (2026-11-29)
## Decision
The original latitudinal change in the aerial-invertebrate minus arboreal-plant contrast is mostly reconstructed by changing family composition at fixed roster-wide family mean strategy. The conditional invertebrate mass retains a geographic pattern on 6,227 matched cells, but the stringent reported diet roster (>=80%, exactly 100% invertebrate diet) does not show a consistent transferable geographic rule. Neither the latitude vs target mean nor climate+latitude vs latitude gate is met. No general absence of within-insectivore environmental sorting is established.
## Results
All values below are descriptive potential-range/trait assemblage contrasts. Slopes are percentage points per 10 degrees of absolute latitude; equal block weights. For the broad roster, decomposition of the original contrast, 5x5 blocks:
| Region | Original | Family mean | Within-family residual |
|---|---:|---:|---:|
| Africa | 10.089 | 10.414 | -0.325 |
| Australasia | 22.636 | 21.247 | 1.388 |
| East Asia | 11.154 | 13.903 | -2.749 |
| Europe | -2.079 | -0.439 | -1.641 |
| North America | 19.165 | 19.620 | -0.455 |
| South America | 22.242 | 22.155 | 0.087 |

The family reconstruction is an exact additive arithmetic decomposition using roster means. It is not a causal partition of ecological or evolutionary processes. In the five non-European regions the family component accounts for approximately 94-125% of the slope at 5x5 and 95-121% at 10x10 in the broad roster; values above 100% represent opposing residuals. Two plant-associated families do not represent all family turnover.
| Region | Conditional invertebrate mass, 234 / 1034 roster | 100% invertebrate reported diet, 234 / 1034 roster |
|---|---:|---:|
| Africa | +2.455 / +1.849 | +3.087 / +2.053 |
| Australasia | +1.659 / +0.611 | 0 / +0.945 |
| East Asia | +1.490 / +0.247 | +0.851 / -0.712 |
| Europe | -6.058 / -3.195 | -6.058 / -3.186 |
| North America | +5.158 / +3.992 | -2.165 / -0.593 |
| South America | +6.792 / +8.910 | 0 / +2.023 |

Conditional and strict roster tables are on their respective common support (6,227 and 5,860 cells; not identical across responses). Strict diet classification refers to the source's reported coarse proportions, not direct behavioral observation. Within the strict roster, latitude vs regional mean error reductions at both grains were -2.97/-5.82% for the 234-species source roster and -0.41/+1.24% for the broader source roster, on original admitted cells. Strict roster climate vs regional mean was -3.69/-1.48% and -7.02/-4.91%, respectively. Negative values denote larger prediction error. The common-cell sensitivity also failed the consistency criteria.
## Provenance
Design b8b966ab6a8d6956e511d54b7d6618055907208e. Initial workflow run 46242653312 had a YAML parse failure before executing any jobs. The only correction was block-scalar formatting of the pip command, commit 449fd8cbf40757d027934c4bc18a06b1514a3f8d. Successful run 46242735886, job 141282980985. The full JSON was uploaded as artifact 15302329047 (GitHub-reported SHA256 75f2952d3535cd3fb6a1924e379c0d7d7b1e40131709f861726cc2080309f023); summary.json preserves the result printed by the successful job. The original cell composition replay tolerance, data checks, and exact decomposition checks passed. Independently read both archived NPZs from their pinned Git blobs, checked ZIP member CRCs, and recomputed all common-cell conditional invertebrate mass slopes, agreeing at reported precision. The workflow artifact's bytes have not been independently downloaded and verified.
No change to main or frozen manuscript. Next priority: test whether measured structure adds prediction of the within-insectivore stratum composition beyond region and geography, with exact common support, strong baseline, and detection caveats; this is a new question, not a rescue of the failed climate/latitude transfer gate.
