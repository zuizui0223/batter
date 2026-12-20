# BatVerticalDB expansion census — 2026-12-21 JST

Purpose: increase independent landscapes and native observation granularity, rather than multiplying derived dyads or reusing a 9-forest prediction cohort as the whole database. No ecological fit, no new formal admission. Frozen archive and old results unchanged.

## Scale baseline (actual frozen pair_decisions_v09.csv)
729 taxon-panel records; 208 nonempty taxonomic keys (not all accepted species); 28 unique landscapes. Capture 621 rows/170 keys/21 landscapes/24 panels; acoustic 108 rows/55 keys/9 landscapes/9 panels; two landscapes overlap. Existing capture eligibility used 15 forests/238 rows; most recent footprint/guild held-forest cohort 9 forests/11 panels/200 rows/76 taxa (6843 capture records, not unique animals). Archived macro association uses up to 26 forests for mass, 18 for D3/D5, 25 for diet-gap analyses (not interchangeable endpoints). 9 forests is a complete-case analysis subset, not DB size.

## Benchmark scale (published source units, not interchangeable)
| Reference / topic | Scale |
|---|---|
| Basham et al. 2023, vertebrate vertical stratification, doi:10.1111/brv.12896 | 62 studies; repo VP3 audit 22 bat studies/26 site-context units (no species field) |
| Forest decline and bird functional groups, doi:10.1111/acv.70077 | 30 studies, 382 effects, 177 species |
| Tropical mammal functional diversity and landscape, doi:10.1111/1365-2664.70430 | 27 studies, 268 effect sizes |
| Global avian functional/phylogenetic elevational gradients, doi:10.1111/geb.13021 | 46 gradients |
| Climate and plant-pollinator network roles, doi:10.1111/geb.13643 | 101 networks, 26 countries/territories |
| Forest management and richness, doi:10.1038/srep23954 | 287 studies, 1008 richness comparisons |
| Plant functional traits and vegetation structure in pollination networks, doi:10.1111/ele.70389 | 209 networks, 48 field sites |
| PREDICTS 2016 release doi:10.1002/ece3.2579 | 666 studies, 26,114 sites, 3,250,404 records |
| BioTIME 2.0 article doi:10.1111/geb.70003 | 708 studies, 553,253 sampling locations, 11,989,233 records |
| Global patterns in plant-pollinator specialization PMID 42816663 | >3400 networks, >110000 interactions |

## Native sources in repository but absent from 28-landscape binary list (seven named landscape candidates, not seven admissions)
| Landscape | Existing native evidence | Gate |
|---|---|---|
| Taï, Côte d'Ivoire | v29/samples.py; v37/tai/joined.csv and v37/rates/README.md; Henry 2004, 6 selected taxa x 2 years, 499 capture records, explicit net-hours | Selected fruit-bat subset; strata sampled at different stations, old-name conflicts, recover full source and preserve original names. Repeated-year sensitivity only before campaign/effort review. |
| Iwokrama, Guyana | v42/data/iwokrama.csv: 73 native rows with published stratum percentages, DOI 10.1017/S0266467401001481 | 46-night percentages; 79-night totals are incompatible denominator; do not reconstruct counts. Ordinal/proportion module. |
| Pakitza, Peru | v42/data/pakitza.csv: 50 native taxon rows, five altitude bands, 48 row totals agree, 23 agree and N>=5; https://repository.si.edu/handle/10088/4631 | No verified layer effort; 2 inconsistent rows quarantined; ordinal sensitivity before effort recovery. |
| San Rafael | association_review/representation_registry.csv (macro-association branch) source: manuscripts/forest_structure_resources/SAN_RAFAEL_TABLE4_20261210.json | Four understory layers, effort unknown, height captions conflict; ordinal use only. |
| Lompat, Malaysia | prospective/bat_vertical_db/original_recovery/francis1994_layer_counts.csv; Francis 1994, 108 paired captures | Different seasonal schedules and net geometry; B sensitivity only. |
| Sepilok, Malaysia | same Francis table, 113 paired captures | Ground reference different survey year; B sensitivity only. |
| Yurubí, Venezuela | prospective/bat_vertical_db/original_recovery/v05/vasquez_parra2017_counts.csv: 7 selected taxa, 296 captures | Variable net lengths; layer area-hours unknown; no season×height cross-tab; B sensitivity only. |

All seven names absent from frozen pair landscape list; novelty across all source campaigns not established. 28+7=35 named landscape slots is an inventory target ONLY, not independent valid forests or sample-size gain. Additional Andreozzi 2022 five-site campaign has staged composition/effort/bounds, requires explicit campaign-geography and exact count readback before counting any site; Menzel rate-only and Whybird presence-only separately. Original v05 decision says 660 candidates not fully screened. Reopen systematic screen without silently changing prior gates. Basham seed already reviewed; no duplicate meta-effect rows.

## Recover richer observations within existing landscapes (not forest gains)
- Salto Morato: 25 taxa × 3 layer native cells = 75; binary low/high exactly match; 25 middle cells restored in association_review/capture_native_additions.csv, no append to binary.
- Apennines/Cistrone: 20 plots; 40 plot-stratum cells; 680 bat taxon cells (17 native labels, 1301 passes); 920 insect taxon cells (23 labels, 1123 insects); 20 stand + 40 trap/openness rows in resource_synthesis; 10 exact binomial totals match existing binary. Detector height and uptime missing, two pooled nights, no treating plot cells as new regional forests.
- Amana, Bavarian, Belarus, Nouragues: native layers/nights/hourly alternative views in association_review/representation_registry.csv. BDFFP Silva four-layer source conflicts with printed margins; quarantine not new replication.
- Existing capture 21 landscapes -> 15 eligible in old primary -> 9 footprint cohort; extend field denominator and footprint coverage and report attrition, not blanket reinclusion.
- Resource_synthesis has 176 PAVD height means/11 landscapes, 284 unique historical diet links/29 publication labels/8 taxa (recipient forest not sampling site; reconcile), six resource-position experiment cells/165 repeated trials. Salto 389 native diet cells (113 positive) and El Ocote 38 treatment cells; linked mechanism modules, not height distribution observations.

## Large distinct macro layers already in repo
- GEDI/GBIF continental support: 20,784 records / 4,854 species-cells / 2,982 cells; 8,811 forest records / 2,977 species-forest cells / 1,850 forest cells / 26 taxa, 14 pass geographic gate, no fit at that stage. North America 5,514 records, 97 keys, 4,156 species-cells; East Asia 389/33/173, previous gate not met. Horizontal species pool only, no altitude detection.
- Insect strata GEDI branch: broad-strict 7,087 grid cells/682 species roster/17 families/six regions; archived job result, artifact bytes not independently verified; gate failed, not direct bat vertical truth. Preserve as independent resource/cross-taxon module.
- NPS monitoring intake: 52 MIDN and 17 GLCA accepted sites, 3,949 and 186 file-bearing deployment-nights; MIDN unmapped species, GLCA exact 18 automated taxa not manually vetted; 12 MIDN forest-joined points/3 tiles, GLCA none. No effort or paired height assumption. Not vertical validation.

## Pinned repo paths
- operational baseline 34fd6041e39e54bd150613f5b33fe29657665619 (v29, v37, v42, source recovery)
- macro association ee8536d95c638f4b9c4b9de844d846f3d23d7bab: association_review/{README.md,MATCHED_AND_INTAKE.md,representation_registry.csv}, resource_synthesis/README.md
- vertical profile intake 92d1173f40b83ca8f784a524bf77ffca66a42462: prospective/vertical_profile_source_intake/DECISION.md
- macro-layered SDM 5c894f538de916cbe6c6b17bc1179a2916c745bc: prospective/macro_layered_sdm/STAGE_B46_FOREST_OBSERVATION_CENSUS_DECISION.md
- monitoring network cd9667588ee76c2e95429cd0dcde3b54e56dbd01: prospective/monitoring_network_intake/NIGHT_RECONCILED_RESULTS.md
- insect 204a2af891813a58c1944e47f45fb856057a6c24: prospective/macro_community_fd/insect_strata_gedi/summary.json
- horizontal d4c0a3852c5d2cea70ed1a7c0fad7c87c9dd2c95: prospective/gedi_trait_macro_sdm/{CONTINENTAL_SUPPORT_DECISION_V1.md,CONTINENTAL_EXTENSION_DECISION_20261126.md}

## Next execution priority
1. Native landscape/source/campaign registry, join existing seven candidate views by reference without imputing missing counts, audit source identities and eligibility. Add source-native observation module before binary eligibility changes.
2. Finish original source screening (Basham 22 bat study list plus broader 660 candidate queue), prioritize Taï full table, Hodgkison, Rex, Zubaid, Andreozzi and further underrepresented African/Asian forests; explicit dedup campaign, coordinates, counts and effort.
3. Target 40-60 distinct landscapes in descriptive registry and 20-30 independent count+effort+structure landscapes for transfer; aspirations, not achieved/guaranteed. Keep association, rank/ordinal sensitivity, predictive validation, horizontal and resource modules separate; all prior exposure labeled, independent prospective holdouts reserved.
