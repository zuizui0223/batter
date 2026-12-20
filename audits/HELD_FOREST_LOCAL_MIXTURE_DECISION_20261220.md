# Held-forest local composition calibration — 2026-12-20

## Provenance and decision
Parent: 456f2f754ad0b667d614c20fd45ed0918462c734 (frozen horizontal × vertical test).
Primary design frozen before fit: c56e08074d1ec4504ea015013f5971e3c8b4015b.
Primary implementation: 200b70b5d552e23d7fe91fac05b062759074b33e.
Primary Actions run [50626314001](https://github.com/zuizui0223/batter/actions/runs/50626314001): success.
Post-primary, separately frozen species-relative H diagnostic: 1120d242fe9fdf776f73669efc155af493d0feaa; code 5bf3e80b2d83bb1ef002d0321e420b0dd8519ff7.
Combined Actions run [50626482794](https://github.com/zuizui0223/batter/actions/runs/50626482794), head 356c2e57132c36691e8a1c93d6afdc42206a469c: success; log confirms input checks, oracle, forest-holdout and optimization checks; primary and centered numerical summaries match local execution. Artifact 17366785008, registry SHA256 3bd88071f5a3266826ec733974ed8727b8fbe19759af29ff1bb152a4da0a3216; archive not independently downloaded.

## Matched primary panel
Six forests (Amana, BDFFP, Madre Selva, Mocoa, Rio Itaya, Salto Morato); 8 panels; 78 species-panel rows; 2,673 summed capture records (not independent individuals; Madre Selva has overlapping pooled/subpanels). Forest-equal aggregation. Observed H-matched roster is conditional, not predicted presence/absence. Effort-adjusted relative capture share is the target, not absolute abundance. q=previous frozen wing/history blend for all primary models. Prior capture propensity and learned coefficients exclude the outer forest; training propensity excludes training row's forest too.

All metrics are errors, lower is better. Different trait panels have different support, compare within metric only.

| Weights | Pooled TV | Pooled KL | Species × layer TV | digit ratio F error | digit ratio centroid gap error |
|---|---:|---:|---:|---:|---:|
| Raw horizontal H | .355794 | .418864 | .418281 | .177775 | .177352 |
| Uniform / calibrated H | .338621 | .379850 | .406336 | .175322 | .174039 |
| Calibrated history + H / calibrated history | .324605 | .364034 | .391908 | .170720 | .162115 |
| Centered H only | .340679 | .384703 | .407538 | .175656 | .174622 |
| Centered H + history | .325647 | .367151 | .392907 | .171223 | .163341 |

## Evidence delta (candidate ledger claims; no change to the older frozen ledger)
- LOCAL-MIXTURE-01, supported with limited scope: outgoing-forest history calibrated on remaining forests improves layer species composition over raw H: absolute TV gain .02637, forest bootstrap 95% interval [.00411,.04699], 5/6 forest wins, minimum leave-one-forest-deleted gain .02047. Over uniform gain .01443, interval [-.01588,.04200], 4/6 wins. This is history-driven: every raw-H coefficient is exactly zero in each of three H-bearing model families across 36 outer/sensitivity fits (108 coefficients total). Primary history exponent .188972–.416038. Digit F and gap errors decrease relative to raw H by 3.97% and 8.59%, but bootstrap intervals include zero; AR and PF F errors increase. Strict minimum-10 captures subset digit F gain versus raw H .00353 [.00067,.00769], 5/5 forest wins; species-layer TV worsens versus uniform under that subset. Verified zero subset raw H layer TV .37274 to .34578 with gain [.00665,.04648]. Do not upgrade to general functional reconstruction.
- LOCAL-MIXTURE-02, unsupported: cross-species H-scale alignment does not rescue held-forest transfer. All 78 rows have centered-H reference support. With history, centered coefficient is 0 in 3/6 primary folds; remaining coefficients .000940, .010180, .253656. Mean pooled TV, KL, layer TV, digit F and centroid-gap errors all worsen slightly versus history-only; centered H alone worsens vs uniform; centered species random effect also worsens vs species-only (layer TV .400117 vs .399313). This is a follow-up diagnostic on the same test forests, not independent replication.

## Scope
Do not cite history gain as horizontal-SDM gain, claim abundance estimation, or claim unconditional species roster prediction. Capture detectability and vertical sampling differences remain. Six forests cannot establish broad generality; repeated sensitivity variants and forest bootstrap are not additional independent replication. Oracle local weights do not necessarily lower every function error when q remains predicted (error compensation). No modification to main, older frozen ledger or atlas. Future evidence requires independent standardized effort/detection and an externally supported local-density predictor, with frozen forest-level validation.
