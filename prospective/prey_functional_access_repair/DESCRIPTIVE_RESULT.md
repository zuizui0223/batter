# Descriptive bridge outcome — 2026-12-02 JST

First workflow 46820824952 failed the full archive SHA256 check before analysis. Repair commit 73941dfd69407648397dcf53ad54046e0949f013 pins both inner CSV byte hashes already recorded at intake; the downloaded ZIP hash changed but both CSVs and the molecular diet file matched their fixed hashes. No ecological rule or outcome changed. Re-run 46820930445 succeeded (job 143254165362, artifact 15575688419, uploaded ZIP SHA256 from logs 30f252d34b253ee80e7e2c1e9bd65fe8187aa980d7cce0f47f4c830614c7f91f; artifact bytes not separately downloaded).

3179 resolved Lepidoptera sample-by-prey incidences in three Plecotus species, no sample-key collision across predators. Forewing average source values, with each sample weighted equally within dataset-colony and each dataset-colony equally within predator:

| Predator | Trait-covered incidences | Colony groups | Mean | Colony range |
|---|---:|---:|---:|---:|
| P. auritus | 1127/1481 | 6 | 16.6464 | 16.0528–17.3216 |
| P. austriacus | 686/829 | 3 | 17.0997 | 17.0662–17.1451 |
| P. macrobullaris | 669/869 | 3 | 15.9668 | 15.6780–16.2983 |

These are descriptive detected prey size, not independent individuals or availability-adjusted preference. No inference, no genus replication, no R50 linkage.

Categorical outcomes STOP: fields AP_diurnal/AP_nocturnal/AP_dawn_dusk/Hab_1_woodland/Hab_3_grassland contain 1 or blank, no explicit 0. All nonmissing means equal 1, so the frozen binary rule cannot estimate trait proportions. Do not infer blanks as absence without codebook. LandSpAES_record uses 1/blank in micro and x/blank in macro; current recorded_only sensitivity drops the macro table and is invalid as a recorded-only cohort. Do not interpret. Need source documentation for coding and harmonization before any new ecological comparison. EIDC file counts 1013 not 925 recorded taxa. The three-genera cross-guild macro gate remains unmet. No positive mechanistic claim, no main merge.
