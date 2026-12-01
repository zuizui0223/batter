# Diet-conditioned R50: executed secondary diagnostic (2026-12-01)

## Evidence and reproducibility

- Design: 619f916a2c5c2fa2020d58f4ec90c04285f3545b; executed workflow commit 6ff04afd6a830f3f3c134c5c7961f6e07d33527d.
- [Actions run 46634204874](https://github.com/zuizui0223/batter/actions/runs/46634204874), artifact 15479084919; ZIP SHA256 52921858b7b6ce4d442a582374c7da4dc2c6b3bccb5ac6f85dc122b2d76403ba. CRC pass. Results JSON SHA256 dae1cfb4e7ecb3fa95d053f9ee2ed8870ddf9c39e13ac7628c6943a691fc7929; predictions CSV SHA256 696ec41a0b84a9748d3f277b75883bbeafa0b4d997b2f6cd82c1e4ef5287caa6 (360 rows).
- Original EuroBaTrait diet file verified SHA256 0d7ee6568b6a89611cbda664753a0c0d8b8fecf7201b2e9e1f4beb69ddcc34ab. Full roster B/WA replay max error 9.11e-17; independent regrouping of the output predictions reproduces reported genus-equal MSE within 7.64e-17.
- Published-reference primary: 10 species / 6 genera; Lepidoptera 3 species / 3 genera, Diptera 7 species / 5 genera. All-reference sensitivity: 9 species / 6 genera, same 3 moth species, 6 fly species; R. hipposideros becomes tied and is excluded.

## Fixed model comparisons

Positive percentage = reduction of equal-genus MSE. A is call traits; W wings; D dominant prey order indicator; B phylogeny baseline.

| Cohort | Covariance | DWA vs DW | Genera improved | D vs B | DWA vs WA | DWA vs B | DWA vs DW, focal genera removed from scoring only |
|---|---|---:|---:|---:|---:|---:|---:|
| primary | spatial | +22.29% | 4/6 | -25.29% | -9.24% | -12.68% | -131.43% |
| primary | provider | +28.43% | 3/6 | -28.33% | -11.71% | -3.07% | -108.96% |
| sensitivity | spatial | +52.49% | 4/6 | -32.29% | +5.19% | +29.42% | -57.98% |
| sensitivity | provider | +39.51% | 4/6 | -40.20% | -1.59% | +6.08% | -52.11% |

Primary DWA MSE (spatial/provider) 0.01054722/0.00984851; DW 0.01357190/0.01376008; B 0.00935981/0.00955554. In primary, Plecotus and Rhinolophus together account for 192%/149% of net improvement: errors increase on average elsewhere. Their removal is a scoring diagnostic with original fits, not a refit; a refit would violate minimum prey-class genus support.

## Decision

Primary criterion (positive increment and majority of genera improved under BOTH covariance choices) not met. The incremental call-trait improvement survives coarse diet adjustment in MSE, but the effect is dominated by two genera; neither primary integrated model beats phylogeny alone. Diet class alone does not improve prediction. Dominant order votes do not establish matched diet composition or prey availability. R50 response describes relative recorded-occurrence association with mapped vegetation structure, not measured flight height. These are the same discovery outcomes and two covariance choices, not independent observations. No causal, universal hierarchical niche, or external validation claim. Next priority: new independently observed height-stratified bat activity and prey data; no repeated optimization of European R50. Main unchanged.
