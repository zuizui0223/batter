# Held-forest profile matching for vertical species-pair contrasts
2026-12-07 JST. **Fixed support gate not passed; stop further proxy-only local vertical-allocation tuning.** Exploratory follow-up to b5cf4a13 and 7ffdcb6, not a new field replication or replacement for prior failures.

## Design and data
Locked protocol SHA256 610b4305a528a7106d7ecdfe393012eec4ab445fe1409deb2b7ba9ccd22cc47e. Exact archived layer_counts/species hashes 50848dae8148cfa07cc936199bfaaaa2557fb349c565d3993f72179007d90c69 / 0243404adaa60e41285bc68bf6fe773aec9918c6e1c68db21b3916a0a0fd7fea. 16-bin PAVD profiles SHA256 9bf39d956be0f5a9067aa241387e983a2b3dea714cdb4c2aac61fd9087f92a0f; upstream commit 2dd5a11e03237d704bb1c1cc8e951b5351794640, gedi_profile_results.json blob 1bda21c6e4a290b540fdab8711d28cc367df2955 and acoustic_site_profiles.csv blob 6dfbdaa0e10a12a34e9db2a56b3d5060ee6ae669. Coordinates from archived capture vegetation_sites.csv and acoustic sites. GEDI landscape mean, 12km, 2019–23. Reused counts and archived taxonomic matching. Both pair members in same panel, >=5 records each, >=3 distinct forests per pair. Contrast is difference of effort-adjusted log odds with effective count cap30 before pseudocount .5. Average panels within forest. Same observed target roster across all compared models. All target layer counts withheld from donor predictions; target membership and minimum record totals known. 11 capture forests, 195 rows/73 taxa before repeated-pair restriction, 27 active taxa, 175 unique pairs, 636 pair-forest scores. Acoustic Neotropics 3 forests/6 active taxa/15 pairs/45 scores. European acoustic 2 profiled forests, no eligible pairs.
Kernel log weight = -.5(d/median positive donor-pair distance)^2. B0 equal donors, P1 Hellinger normalized PAVD, P_half half bandwidth, G geographic haversine, GS geography+centroid+log PAI, GSP adds P1 to GS. Equal pair weighting within target forest, equal forest weighting overall. Primary metric signed contrast MSE.

| Capture primary | MSE | comparator | gain % | forests improved |
|---|---:|---|---:|---:|
| B0 | 2.693413 | B0 | 0 | 0 |
| P1 | 2.552672 | B0 | 5.225372 | 6/11 |
| P_half | 2.753774 | B0 | -2.241068 | 5/11 |
| G | 2.517334 | B0 | 6.537377 | 10/11 |
| GS | 2.589892 | B0 | 3.843488 | 5/11 |
| GSP | 2.644163 | GS | -2.095501 | 4/11 |

P1 mean gain positive for every single-forest scoring omission, min .054004. Forest-label permutation of whole profiles 1999 draws, 18 equal-or-better gains, +1 rank .0095. This is not a geography-conditioned or necessarily exchangeable randomization test. Min10 P1 -2.580230% (47 pairs/169 scores), uncapped +6.106769%. Acoustic primary P1 -28.265575%, exact 5/6 rank .833333; min10 -31.570878%, uncapped -18.813935%. G diagnostic improves capture 7/11 min10 (+5.595287%) and 10/11 uncapped (+7.433242%); no causal interpretation or rescue. Capture primary rank agreement B0 .741514, P1 .749886, absolute-spacing MSE 1.955234 -> 1.897707. Pair/forest folds share data; not independent p values.

## Decision
Six fixed gates: positive primary gain PASS; >=2/3 forests FAIL; all scoring omissions positive PASS; both sensitivity means positive FAIL; incremental GSP vs GS PASS criterion not met (FAIL); permutation rank <=.05 PASS. No transferable ecological profile effect established. Neither fixed spacing, common stretch, nor environment matching has established a robust local allocation mechanism. Do not promote local sorting/creation or rank-conservation headlines. Retain all results; no further tuning on this archive. Geographic matching result is a prespecified comparator but only descriptive. It cannot separate geography, ecology, observation height or method. Macro-scale structural exposure and local observed allocation are different estimands.

## Reproducibility
Local full archive bat_vertical_profile_transfer.zip, SHA256 8ca31f3543bc5390996b402f96a6b59040d5698a98e1f1ab2915562f69b97f16, 575251 bytes, CRC pass. Contains fixed raw inputs, protocol, before-score hashes, run.py, verify.py, all predictions, all permutation assignments, source support, all sensitivity and omission scores, audit, manifest, Japanese results. Independent scalar-loop replay of 9366 predictions, 1608 panel contrasts, 144 aggregate checks and 37 permutation assignments: maximum prediction difference 1.28e-13, observed contrast difference 1.78e-15, aggregate difference 0, permutation loss difference 1.60e-14. Recounted all 2005 permutation rows. No previous model rerun; no remote workflow execution. This GitHub receipt is not the full local archive. Main unchanged.
