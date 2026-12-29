# Paired prey-resource and bat vertical allocation: expansion v1 (2026-12-29)

## Actual data expansion
- Independent source: Vigués Jorba et al., *Basic and Applied Ecology* 98:151882, doi:10.1016/j.baae.2026.151882. Author repository [pinned tree](https://github.com/jvigues/mammals-forest-layers/tree/9d67e0d3ae222af51c9d7d3a90a12749033c757b), 9,750 source rows, 2,112 bat rows. Source file verified as Git blob a70a10825bf4dc4f1cc619a74359c79567bfd1b3, SHA256 in acquire.py. Article PDF retrieved from institutional repository DORA, wsl:45123. Raw author table not redistributed. See source_audit.csv for acquisition and time/height gates.
- 33 plots × 2 years × 4 nights × 2 layers × 4 mutually exclusive bat groups = 2,112 rows; 264 unique plot-night pairs, 1,056 plot-night-group pairs, 66 plot-year pairs, 264 plot-year-group pairs; 242 nonzero combined-layer allocations. 55,248 five-minute detector bins (not multiplied by group), 8,989 summed activity-index units (not individual bats or conventional passes). The source chose the four most active nights at each plot/year. One species, P. pipistrellus, and three acoustic guilds, other MRE, SRE, LRE. Upper/lower insect traps were matched to the three-week collection round containing each detection date, 2023 and 2024; not nightly insect abundance. No repeated use of one resource count as four independent inputs: in every plot/year/group/layer the prey number is constant across four nights.
- The Swiss prey counts are sums of taxonomic prey groups selected by authors from literature diets, not independently estimated from traits or records of consumed prey. Ppipi and MRE overlap strongly, but 6/132 plot-year-layer cells differ. Four native indices retained; don't sum overlapping masks as total prey. The other author repositories did not contain species-level acoustic raw data.
- Existing Cistrone 20 paired Apennine plots: combined support now 53 resource/bat survey plots in **two study landscapes** (not 53 independent forests). In Italy the exact complete-trait positive-data cohort is 9 species / 52 plot-species rows / 713 passes; 10 species / 60 rows / 732 passes with peak frequency alone. In both cohorts 19 plots have any eligible positive detection. No exact nightly prey data or consumed prey in either test. Counts and acoustic activity not absolute abundance; source-specific detection/effort confounding remains.

## Switzerland: prediction of canopy allocation
Fractional log loss at held plots (all years held out together) or held year, conditional on nonzero total activity; smaller is better. Equal plot-year weights within group, ridge 0.5. Each species/guild is modeled independently. Baseline is structure (plant-cover and PAI layer differences, canopy height and its SD); add matching measured prey-index log contrast.

| group | units | held-plot baseline | + matched prey | held-year baseline | + matched prey |
|---|---:|---:|---:|---:|---:|
| LRE | 51 | .419683 | .412582 | .425339 | .419607 |
| MRE | 62 | .419661 | .421463 | .429832 | .438615 |
| P. pipistrellus | 65 | .577258 | .577940 | .570551 | .573051 |
| SRE | 64 | .705510 | .702053 | .699711 | .695837 |

LRE and SRE have positive predictive gains across all three penalties and both split types, but gains are small. Equal-group mean gain is +.002019 for held plots and -.000419 for held years at ridge .5. MRE loses predictive accuracy for all sensitivities; Ppipi gains only with strongest regularization, weak/unstable. Specificity fails: alternate SRE prey index predicts LRE slightly better than its own (held plots .412226 vs .412582; held years .419310 vs .419607); MRE/Ppipi masks predict SRE better than its own. Broad alternative indices are correlated; this design is not a food-choice experiment. For SRE the structure-only model underperforms intercept-only in held plots, and matched prey barely fails to beat intercept (.702053 vs .701424); all masks beat intercept (.696188). Held-year SRE matched prey beats structure/intercept. Data source selects high-activity nights and potential overlap of detector volumes (especially long-range calls); outcome means detected activity allocation, not true foraging height. 
Within same plot with positive counts both years, Spearman correlation between change in matched-prey canopy log ratio and change in canopy activity share: LRE -0.371 (20 plots, bootstrap interval [-.697,.076]); MRE -.006 (29, [-.365,.355]); Ppipi -.249 (32, [-.603,.170]); SRE .297 (31, [-.060,.615]). None is interval-separated from zero. These intervals resample plots, exploratory with two years.
No independent continuous trait coefficients in the Swiss guild data.

## Italy: independent continuous traits x local observed prey composition
Held plot AND genus, species-equal score. Ridge .5.
| cohort | direct+structure+total | +order composition | +acoustic x order | +wing x order | +both blocks |
|---|---:|---:|---:|---:|---:|
| 9 species (complete peak + bandwidth) | .761282 | .766718 | .879394 | .756189 | .896776 |
| 4 species (>=3 occupied plots) | .690437 | .728278 | .788170 | .951300 | .894402 |
| 10 species (peak only) | .791021 | .768051 | .697831 | .735394 | .705879 |
| 9 species peak only (post-fit common support) | .785301 | .773396 | .712637 | .759474 | .730516 |
| 4 species peak only (post-fit stable support) | .692655 | .731297 | .827416 | .953840 | .983902 |

The 9-species wing-only marginal gain (.005093 relative to direct) is small and does not persist at ridge .1 or stable support. The exploratory peak-only result persists on the same 9 species, so more than one extra species drives it, but reverses on stable 4-species support. The full joint trait model is not supported. Against order-comp baseline rather than direct, some gains differ, but stable-cohort outcome remains negative. The direct model estimates baseline height allocation conditional on measured total captures and openness; adding resource composition and interactions does not measure consumed prey. Trait interactions may absorb detection or behavior variation. 
**Conclusion:** independent matched-resource data expansion is real; some functional guilds exhibit weak resource-linked predictability. No general evidence that acoustics + wings predict food selection or improve vertical forecasts beyond forest structure and total resources yet. One species in the newly acquired source means an across-species continuous-trait external test remains unidentifiable. Need exact species acoustic logs (before guild pooling) plus actual order/family counts by sampling round, not inferred proxies. Do not pool the two sources as if resource resolution, effort metric and trait support were equivalent.
 
Replay: from repository root `python analysis/paired_vertical_selection_v1/acquire.py /path/to/raw`, then `python analysis/paired_vertical_selection_v1/fit.py /path/to/raw`. Verify `sha256sum -c analysis/paired_vertical_selection_v1/PARENT_SHA256SUMS`, then from analysis directory `sha256sum -c SHA256SUMS`. Author data not bundled. 
