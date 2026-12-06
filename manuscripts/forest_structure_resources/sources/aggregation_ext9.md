# B59 EXT9 decision — availability-matched new-location wing FD test

2026-12-06 JST. Frozen protocol 4e8d3dc16f638df37c9f3e6636715d5c6024c3d8. Acquisition 47634639956: all 15 shards and plan successful. Frozen plan b28debef1c6eec22f3c06dceaa02ac70c1305e4d248c12bb620fbca3eafc0f7c. Score run 47634792227, job 146035313491 SUCCESS, artifact 15981576985 SHA256 31e950feb1da91ad01c314388eb781493f54a23d27b2d5b4045120bfc8eac658. Exact log summary committed 5c0a617a80e72798ed2e6a0becf5efd1866f6652.

## Source and environmental findings
3,055,468 returned records; 2,009,452 accepted globally unique new shots; 299/300 measured windows, 149/150 complete new parent cells. 5 regions and 101 10x10 blocks. All 149 complete cells have held predictions. Independent profile integral max absolute error 3.886e-16. One window below support, not replaced. Prior 18 EXT7 and all 180 planned EXT8 parent IDs excluded, disjoint native windows verified. No exact cross-cohort shot-ID comparison; previous cohort parent means reused with verified pins, not a new independent biological dataset. Total of EXT8 and EXT9 accepted-shot counts 4,587,479 across 656 measured windows and 326 complete parents; counts are summed across separately audited cohorts, not a cross-cohort global shot deduplication.

Relative foliage entropy calculated from mean PAVD then mean RH98 exceeds mean shot-level entropy in 147/149 parents; individual low-density relative band exceeds mean-profile metric in 129/149. Equal-region mean differences +0.023502 and +0.058640; all five regional means positive. Replication of EXT7/8 environmental result in trait-availability selected locations, not an area-weighted world estimate. JSD is sampled profile heterogeneity, not a direct physical flight corridor.

## Frozen biological endpoint
| Region | n | Blocks | Baseline | Intercept | + structure | Increment (intercept minus full) |
|---|---:|---:|---:|---:|---:|---:|
| Europe | 30 | 10 | 1.173688 | 1.208952 | 1.264607 | -0.055655 |
| North America | 30 | 26 | 0.348367 | 0.347723 | 0.372793 | -0.025070 |
| East Asia | 30 | 19 | 0.761458 | 0.794391 | 0.781016 | +0.013375 |
| South America | 29 | 27 | 0.703212 | 0.699785 | 0.710276 | -0.010490 |
| Africa | 30 | 19 | 0.665400 | 0.664928 | 0.699695 | -0.034767 |
| Equal-region average | 149 | 101 | 0.730425 | 0.743156 | 0.765677 | -0.022521 |

One of five positive; full loss +3.03% versus intercept-only and +4.83% versus original baseline. Even East Asia full loss exceeds original baseline. All leave-one-region-out mean gains negative. New-only correction -0.037299 (2/5 positive), min50 identical to primary, equal-subcell -0.020019 (1/5 positive). 50% wing trait coverage arm STOP, only 3 regions eligible; no effect estimated. Primary not supported; not a support stop. This test estimates transfer of new structural covariates as a correction to a fixed model of mapped wing Rao Q, not absence of causal forest influence. Original environment model includes climate, geography, forest structure etc. No observed local assemblage, species abundance, vertical occupancy or validated vertical FD endpoint.

## Descriptive lineage partition
Computed from exact archived pair components / total Q with same block weights. Between-family shares: Europe 35.45%, North America 51.38%, East Asia 85.24%, South America 82.91%, Africa 93.05%. Within-genus shares respectively 7.09%, 2.66%, 3.88%, 0.45%, 0.78%. Same-family different-genus shares are the remainder. This is arithmetic partition of mapped measured-trait pair distances, not variance explained by evolutionary history, and missing traits vary by region (weighted measured coverage 39.54–80.49%). Do not promote it as an independent lineage test or causal explanation for the failed prediction.

## Decision and scope
MEASUREMENT_REPLICATION_PRIMARY_FD_NOT_SUPPORTED. Preserve negative EXT6 and EXT8 African strategy tests, EXT9 source/result artifacts, and the prior B58 gates. Stop the same three-proxy route under frozen protocol; do not rescue with East Asia, individual selected variables, relaxed coverage, or more sample collection. Treat the environmental measurement database as a reusable descriptive sidecar, not a fitted 3D SDM. Next distinct biological objective requires actual resource or height-resolved observation evidence linked to species, with an explicit observation model. Coordinate with existing macro-foliage/resource branch rather than duplicating its tests. No further scoring or main merge in this stage.
