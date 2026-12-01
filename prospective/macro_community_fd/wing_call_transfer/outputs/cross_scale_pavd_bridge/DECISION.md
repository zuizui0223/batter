# Cross-scale PAVD bridge — COMPLETE, primary diagnostic FAIL

Frozen diagnostic f036421bc3f056ad91463e3daae2e55999d5e620. Locally executed script archived at 280761fadb3e8f503837807bd2f6fc2b223f8ab0 (script SHA256 a1a01d994e624a0a65284c4d73df20d386f2cec87f477f5a1b6c57f9c0bb56c7; Git blob 250f5f4b8aa136457080d45c85614cca93c0cad4). Result JSON SHA256 5b24812d9b983799b189bce7c8d6fbcb4e2ae282e1a0fe15a90bf34f43da5df1. Both input ZIP hashes match registry (V55B 15438654466, BatAMP stage B 15300625804), CRC, member digests and exact source Git blobs verified. BatAMP stage-B species covariance reconstructed from spatial 978 and source 971 valid bootstrap draws, maximum errors 2.22e-16 and 1.67e-16. Direct KKT and common-outcome-shift checks pass. No new raw data or slope refit.

13 exact species, 7 genera, 7 Myotis among 31 North American V55B species and 19 BatAMP slope species. Fixed PAVD axis only, V55B primary24/full mapped within-region forest mean contrast versus conditional recorded-label response slope per .1 lower-half PAVD in ~96 km all-land-cover cells. These are different estimands and overlapping previously analyzed datasets, not actual use, occupancy, flight height or independent biological validation.

| Model | genus-equal held-out MSE |
|---|---:|
| training mean N | .3413475636108776 |
| phylogenetic kernel B | .3488788410479586 |
| B + mapped exposure P | .48795127779679826 |
| ordinary weighted exposure regression | .49791680230943136 |

P-B improvement -39.86267448%, P-N -42.94851636%. Equal-genus weighted correlation -.03791348; weighted slope per .1 mapped contrast -.09187489. Only Tadarida held-out genus improves (1/7). Delete-one-genus full refits range -94.58749 to +24.13136%; only deleting Antrozous yields positive gain. This is an influence diagnostic, not grounds to exclude it. Spatial conditional bootstrap gain quantiles (2.5/50/97.5%) [-46.75115,-30.98518,+.42498], 26/978 draws positive. Source-component conditional quantiles [-52.58933,-36.16834,-13.95285], 0/971 positive. These are uncertainty diagnostics from previously estimated joint slope vectors, not population-level confidence intervals or independent experimental repetitions.

All six frozen gates fail: point gain, both positive lower bounds, beating mean, >=5/7 genera, all genus deletions positive, positive weighted slope. Close this diagnostic; no endpoint/model/roster tuning or promotion of favorable genus deletion. The 13-species retrospective result does not establish a universal disconnect between range exposure and local biological response; spatial resolution, forest filtering, covariates and detection differences remain confounded. It directly tests and does not support using the specific V55B mapped exposure as a predictor of the specific BatAMP observed-label slopes in this matched sample. Preserve previous T3 and V55B failures, prior positive guild-wing results and their sensitivity limits. No main merge or submission.

Reproduce locally with exact ZIPs named v55b-regional-exposure.zip and batamp-stage-b-cross-scale.zip:
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cross_scale_pavd_bridge.py --input-dir /path/to/archives --out cross_scale_pavd_bridge_result.json`
