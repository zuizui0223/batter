# FG5 independent scoring review

**PASS.** Saved predictions were reconstructed without importing any fitting code or fitting any new model.

The published result was opened only after all independent species-fold scores, guild/fold aggregates, contrasts and consistency flags had been computed.

## Primary MSE contrast

Gain = opposing-model MSE minus own-model MSE. Equal area, then equal species, then equal fold weights.

| Arm | Geography | Guild | Own MSE | Opposing MSE | Relative gain | Positive folds |
|---|---|---|---:|---:|---:|---:|
| raw_ridge | core | canopy | 0.1025930445 | 0.1091086499 | 5.9717% | 2/5 |
| raw_ridge | core | understory | 0.1330652734 | 0.1853982781 | 28.2273% | 5/5 |
| raw_ridge | broad | canopy | 0.1756424691 | 0.1799358791 | 2.3861% | 2/6 |
| raw_ridge | broad | understory | 0.0957919322 | 0.1044871934 | 8.3218% | 5/6 |
| clipped_ridge | core | canopy | 0.0869375096 | 0.0875296305 | 0.6765% | 2/5 |
| clipped_ridge | core | understory | 0.0620426402 | 0.0888807813 | 30.1957% | 5/5 |
| clipped_ridge | broad | canopy | 0.1434539665 | 0.1417828664 | -1.1786% | 2/6 |
| clipped_ridge | broad | understory | 0.0724872223 | 0.0779483528 | 7.0061% | 4/6 |
| fractional_logit | core | canopy | 0.0555839769 | 0.0513365645 | -8.2737% | 1/5 |
| fractional_logit | core | understory | 0.0776848929 | 0.0882596973 | 11.9815% | 5/5 |
| fractional_logit | broad | canopy | 0.0878811975 | 0.0980031236 | 10.3282% | 4/6 |
| fractional_logit | broad | understory | 0.0596444000 | 0.0640712451 | 6.9093% | 3/6 |

## Verification

- 318 prediction rows per arm; all 66 species-fold combinations and 462 fit diagnostics are present.
- Species-fold MSE and fractional cross-entropy maximum difference: 4.441e-16.
- Every primary and secondary contrast, fold count, leave-one-fold range and CE aggregate matches; maximum difference: 2.22e-16.
- Saved probabilities agree with stable sigmoid of saved eta within 1.11e-16.
- Projection is exactly clip(raw,0,1) within 1.11e-16, never increases an individual squared error, and satisfies the gain-removal identity within 1.409e-17.
- All descriptive within-guild and between-guild consistency flags match the frozen specification.
- All saved numerical certificates satisfy the frozen gradient/objective/prediction thresholds. This audit checks the certificates, not a third independent refit.

Understory robust-to-both-bounded-treatments flag: **False**. This is a descriptive sensitivity flag, not a significance test.

All detailed components and code/input provenance are retained in `independent_scoring_review.json` and the preceding input replay receipt.
