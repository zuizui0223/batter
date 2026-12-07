# Mechanism robustness decision (2026-12-07)

Successful workflow [47783877219](https://github.com/zuizui0223/batter/actions/runs/47783877219), d3c72208eb9d8b1d269309eaa82b38eac762b670; [artifact 16044135593](https://github.com/zuizui0223/batter/actions/runs/47783877219/artifacts/16044135593). Same 35 species, 11 forests, 130 rows as joint11; post-result sensitivity, not independent replication.

| Model | Reduction in estimated phylogenetic variance at ridge .25 / 1 / 4 | Range across 20 trees, ridge 1 |
|---|---:|---:|
| environment | -0.44 / -0.45 / -0.44% | -1.10 to +0.25% |
| diet + environment | -2.23 / -3.25 / -3.66% | -5.62 to +2.10% |
| AR/PF + environment | 43.12 / 45.26 / 45.61% | 40.79 to 55.92% |
| joint main effects | 52.60 / 56.58 / 57.21% | 48.90 to 67.57% |
| joint + interactions | 61.82 / 65.30 / 65.61% | 57.78 to 79.99% |

All 20 trees give negative point estimates for plant x profile (-.3090 to -.2985) and PF x profile (-.2991 to -.2795), positive AR (.7391 to .8041) and plant (.4752 to .5928). Signs alone are not calibrated significance; within-model conditional uncertainty, taxon/forest coverage and detection bias remain. 137/138 full fits converged from both starts, 1 from one start; no discrepant converged solutions accepted.

Held losses (phylogeny / joint main / joint context):
- One forest: .613688 / .624459 / .656931 (ridge .25), .613688 / .624195 / .657916 (1), .613688 / .624103 / .658223 (4).
- Five jointly: .686991 / .681371 / .676312, .686991 / .677506 / .674722, .686991 / .674938 / .673812.
- Joint context wins vs phylogeny 7/11 and 4/5 at every width, yet mean one-forest loss worsens. Do not tune ridge on held scores. No promotion of environment/trait model to geographic SDM. No inference that a 65% variance reduction is a causal percentage of inherited niche; ridge effects not in fitted component denominator.

Interpretation: robust within-roster model-based attenuation by measured morphology/acoustics (plus diet interactions), but not broad predictive generalization. The isolated diet main passed the original exploratory gate with negligible gain (.00138/.00032); it is a candidate only. A next informative question is why a minority of forests incurs large loss, with site-level sampling protocol and true resource measurements as distinct alternatives; not repeated tuning on these same folds.