# External geographic controls on the fixed North American survey sample

The latitude specification predates viewing the BatAMP climate scores. Its application to these field data is a post hoc analysis. This uses the same 294 units, 203 sites, 69 cells and 13 coarse blocks as the supported-grain secondary study, keeping all previous weights and predictors fixed. No survey data were used in target-region calibration or donor prediction. 

T is the mean in disjoint map calibration blocks. C, L and CL are equally calibrated nearest-neighbor models using six climate variables, absolute latitude or both, respectively. Positive percent values in the comparison table mean a lower MSE than the stated comparator. Block counts give improved / tied / worsened blocks. The omission range shows the absolute gain in MSE on deletion of any one coarse block.

| Outcome | T | C | L | CL |
|---|---:|---:|---:|---:|
| detected | 0.147432 | 0.088730 | 0.094050 | 0.087706 |
| monitored | 0.092829 | 0.059092 | 0.056260 | 0.058119 |
| mapped | 0.096934 | 0.063314 | 0.062262 | 0.059729 |

| Outcome | Candidate vs comparator | Percent lower MSE | Blocks | Omit-one gain range |
|---|---|---:|---|---|
| detected | C vs L | +5.66% | 10 / 0 / 3 | +0.00369 to +0.00738 |
| detected | CL vs L | +6.75% | 6 / 0 / 7 | +0.00389 to +0.00782 |
| detected | L vs T | +36.21% | 13 / 0 / 0 | +0.04719 to +0.05744 |
| monitored | C vs L | -5.03% | 6 / 0 / 7 | -0.00453 to -0.00147 |
| monitored | CL vs L | -3.30% | 4 / 0 / 9 | -0.00499 to -0.00008 |
| monitored | L vs T | +39.39% | 9 / 0 / 4 | +0.02952 to +0.04029 |
| mapped | C vs L | -1.69% | 6 / 0 / 7 | -0.00271 to +0.00123 |
| mapped | CL vs L | +4.07% | 4 / 0 / 9 | -0.00024 to +0.00436 |
| mapped | L vs T | +35.77% | 10 / 0 / 3 | +0.02617 to +0.03812 |

| Candidate vs comparator | Mean detected gain minus monitored-menu gain | Blocks | Omit-one range |
|---|---:|---|---|
| C vs L | +0.00815 | 7 / 3 / 3 | +0.00542 to +0.00932 |
| CL vs L | +0.00820 | 7 / 3 / 3 | +0.00397 to +0.00919 |
| L vs T | +0.01681 | 10 / 3 / 0 | +0.01300 to +0.01821 |

The older C-vs-T result shows a benefit relative to the regional mean. The two head-to-head comparisons with L test whether that benefit is distinguishable from a geographic gradient under the specified analog models. They do not estimate a causal effect of temperature, precipitation or latitude. Species-level detectability and an insectivore-dominated monitoring menu continue to constrain interpretation.

[Coarse survey and menu validation](RESULTS.md) · [Post hoc protocol](LATITUDE_POSTHOC.md) · [Archived scores](observed_geography.json) · [Execution](https://github.com/zuizui0223/batter/actions/runs/46241072369)
