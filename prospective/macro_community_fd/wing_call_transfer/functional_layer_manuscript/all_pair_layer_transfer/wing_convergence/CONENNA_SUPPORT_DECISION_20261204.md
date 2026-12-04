# Candidate wing source audit and full near-pair census — 2026-12-04 JST

**Decision: NO_ADMISSION / INSUFFICIENT_NEAR_DISCORDANT_SUPPORT.** Source-level audit of the 12 additional candidates is not complete. Even conditional admission of all 12 would not produce a near-dissimilar pair under the original fixed thresholds. This is a support diagnostic, not another ecological hypothesis test. No vertical-response scores were calculated and no thresholds changed.

## Sources and bridge
The Crane-derived artifact 15069663941 was downloaded again and ZIP CRC and primary_LSA_physical.csv SHA256 99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b verified in the local container. All eight previously added values were rechecked. The 284-row all_explicit_LSA alternative contains four extra names excluded by the primary agreement rule (Mops midas, Neoromicia tenuipinnis, Pipistrellus rueppellii, Platyrrhinus helleri); do not add them. The report documents five discordant source rows. Reference-level equality of all 236 restricted rows was not independently replayed in Python.

Conenna et al. https://doi.org/10.1111/geb.13278 describes AR and WL using Norberg & Rayner definitions and separates imputation; the raw data and references are listed at https://doi.org/10.5061/dryad.tmpg4f4xm. Full raw CSV and reference list were not retrieved (Dryad page access error and local DNS/network unavailable). Use the previously archived sister-limited conenna_species.csv at Git blob 2659578881535ac129022f0fd595eb1724831319 only as a provisional candidate source, not an exhaustive inventory of Conenna. Crane et al. https://doi.org/10.1111/mam.12270 explicitly documents semantic ambiguity in wing area. No species-specific source definitions were established for the 12 additional names, and no candidate admitted to the primary physical roster.

Overlap: 15 exact eligible species, all with Conenna AR/WL source code 5. Conenna / physical ratios within [0.8,1.2]: AR 15/15, WL 14/15. Median ratios 1.00068853 and 1.00111464. Largest standardized two-trait difference 0.96512727 for Myotis muricola (AR ratio 1.11507, WL ratio 1.23344). Common source code and overlapping literature mean this does not establish independent measurement or equivalence of other references.

## Conditional support calculations (JS runtime)
Inputs and frozen scales/thresholds in previous decision. Conenna 27 eligible complete positive AR/WL species; 12 absent from the primary roster. Hold old scale and thresholds fixed. Scenario A retains physical measurements where present and only provisionally adds missing Conenna candidates. Scenario B overwrites shared species by Conenna as sensitivity; scenario C uses Conenna only. These scenarios are NOT admitted biological estimates.

| Scenario | Species (including eligible PedrasGrandes before primary exclusion) | Unique pairs | Pair-condition rows | Near unique pairs | Near dissimilar pairs |
|---|---:|---:|---:|---:|---:|
| Physical | 53 | 324 | 515 | 6 | 0 |
| A | 65 | 502 | 819 | 11 | 0 |
| B | 65 | 502 | 819 | 11 | 0 |
| C | 27 | 80 | 139 | 3 | 0 |

Largest near distance A: Phyllostomus elongatus / P. hastatus, 2.37558923 (mean age 4.2736915 Ma; 4 forests, 2 at >=10 records). B: 2.38848258. Both below fixed 2.44846307. Do not relax or round threshold. A near acoustic: 7 rows/4 pairs, 4 similar rows/2 pairs, zero dissimilar; near capture: 23 rows/7 pairs, 18 similar rows/5 pairs, zero dissimilar. Far acoustic: 77 rows/65 pairs, 25 similar/13 dissimilar, both categories in 3 forests, 1 at >=10. Far capture: 271 rows/205 pairs, 29 similar/104 dissimilar, both in 5 forests, 3 at >=10. B far capture: 101 dissimilar rows. No ecological outcome scoring.

## Full near-pair opportunity census
See NEAR_PAIR_SOURCE_CENSUS_20261204.json (commit 18fa036f8846c7b4142975f47dc9148af52285f6). Primary field roster after PedrasGrandes exclusion: 123 species, 64 near pairs, 143 pair-condition rows, 28 pairs in >=2 forests, 20 in >=2 forests with >=10 records per species. Six complete physical pairs, 11 after provisional extension, 29 missing one species, 24 missing both. Repeated species/forests mean these are not independent contrasts. The new target list was selected without vertical outcomes. Prioritize Artibeus obscurus (10 forests with A. lituratus, 8 at >=10), Saccopteryx leptura (4 forests with S. bilineata; both capture and acoustic), Dermanura cinerea (4 forests with A. lituratus), Sturnira tildae (4 forests with S. lilium), Pipistrellus pygmaeus (2 forests with P. pipistrellus). This is a targeted acquisition route, not a claim that missing species will be wing-dissimilar.

Targeted source screening:
- Tavares, Phyllostomid bat wings from Atlantic Forest bat ensembles (Chiroptera Neotropical 19(3), 57–70; online 2014). Original study Table 2 has A. obscurus and A. fimbriatus plus shared comparators and explicitly defines S as twice one-wing area in Figure 2 caption. The physical archive uses explicit lifting-surface area, including the relevant central/tail components. Do not mix these definitions without verified area crosswalk; use a separate within-source analysis if justified. Source https://www.researchgate.net/publication/266143075_Phyllostomid_bat_wings_from_Atlantic_Forest_bat_ensembles_an_ecomorphological_study .
- Ecological Morphology of Neotropical Bat Wing Structures, https://pmc.ncbi.nlm.nih.gov/articles/PMC8181164/ : S. leptura and S. bilineata measured digit lengths; not measured physical AR/WL in the cited table.
- Wood & Cousins, https://doi.org/10.1002/ece3.9695 : P. pygmaeus wing indices based on preserved specimens, not physical AR/WL. Do not substitute proxies.
- Brazilian roadkill study uses relative WL (not physical N/m²) and does not supply S. leptura wing measurements. Not admitted.

Next admissible step: acquire full unprocessed Conenna table and reference list, then audit targeted source definitions and taxonomy before repeating common-support census. If full source audit cannot supply near-dissimilar units, close four-quadrant comparison and keep a separately defined flight-space vs absolute-height question; do not present a post hoc continuous fit as confirmation. Main, manuscript, and SDM unchanged.
