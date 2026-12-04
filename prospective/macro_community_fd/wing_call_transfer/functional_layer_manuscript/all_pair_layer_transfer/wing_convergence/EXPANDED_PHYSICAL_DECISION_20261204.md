# Unrestricted physical wing roster: expanded support decision (2026-12-04 JST)

**Decision: INSUFFICIENT_NEAR_DISCORDANT_SUPPORT persists.** The original physical-wing archive was acquired from GitHub Actions artifact 15069663941 and its ZIP CRC verified locally. The primary_LSA_physical.csv SHA256 equals the previously recorded 99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b. This is the 280-species same-definition lifting-surface roster derived from Crane et al. Zenodo 10.5281/zenodo.4309199. It uses reference-averaged species values derived from physical primitives, not individual observations. All 280 rows have positive complete AR/WL/mass. No inferred wings.

## Scope and reproducibility

Field inventory and 20-tree ages unchanged from DIAGNOSTIC_20261204.md. Exact binomial matching (lowercase, spaces to underscores); no synonym guesses. Previous 45 field-matched species plus eight additions: Anoura geoffroyi, Artibeus jamaicensis, Eptesicus serotinus, Myotis muricola, Myotis nattereri, Perimyotis subflavus, Pipistrellus pipistrellus, Sturnira lilium. The original unrestricted ZIP was inspected in the local runtime; the eight new numeric rows were passed into the JS analysis alongside the previous table. The old restricted rows were not independently compared against all original rows in this execution. The new Python replay script checks this equality and is not yet independently executed, because direct repository data downloads from the local runtime were unavailable. JS replay of the old subset exactly recovers 382 rows and 240 pairs.

Freeze the old log-AR/log-WL scales, wing-distance thresholds 0.9253067497594297 and 2.448463073183959, near/far criteria (16/20 tree ages <=10 or >=25 Ma), record cutoff, within-forest/method/condition pair definition, PedrasGrandes exclusion and endpoint. This is outcome-aware exploratory extension, not independent replication or preregistration. New species: 53 total (126 field+tree eligible), 324 unique pairs, 515 pair-by-condition observations, 133 observations involving new species.

## Executed results

| Method | Category | Pair-condition rows | Unique pairs | Similar rows | Dissimilar rows | Forests with both | Positive forests | Mean difference |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| acoustic | near | 7 | 4 | 4 | 0 | 0 | 0 | NA |
| capture | near | 6 | 2 | 6 | 0 | 0 | 0 | NA |
| acoustic | far | 70 | 58 | 23 | 9 | 3 | 2 | +0.4616136224 |
| capture | far | 178 | 133 | 19 | 70 | 4 | 2 | +0.3256464250 |

All six near pairs: Myotis bechsteinii / M. daubentonii (age 4.706845 Ma, distance .772210); M. myotis / M. nattereri (4.6937055, 1.636310); Pipistrellus kuhlii / P. pipistrellus (3.9232335, .862946); Eptesicus nilssonii / E. serotinus (4.086941, 1.060195); Carollia brevicauda / C. perspicillata (3.6288055, .684499); Artibeus jamaicensis / A. lituratus (2.0524705, .370828). None exceeds the dissimilarity cutoff. No close contrast and no claim that these are strict sister pairs.

Far forest contrasts, acoustic: Amana -0.155103, Greensboro +1.053473, Thayatal +0.486471. Capture: Amana -0.710258, Makiling +1.267604, Paracou +0.757393, RioDoce -0.012153. At >=10 records per species, only Greensboro acoustic (+1.053473) and Paracou capture (+1.108065) retain both categories. The descriptive positive averages are not independent evidence or controlled for residual divergence age, body mass, guild, capture/recording detectability. No further ecological fit with relaxed thresholds.

## Independent-source admission audit

The archived sister-limited Conenna table (sister_vertical_contact/macro_traits/conenna_species.csv) has complete observed AR and WL candidates for 27 of 126 field/tree species: 15 overlap with the expanded physical roster, 12 additional exact species names (Artibeus planirostris, Chiroderma doriae, C. trinitatum, Diclidurus albus, Nyctinomops laticaudatus, Phyllostomus elongatus, Promops centralis, Pteronotus parnellii, Rhinophylla fischerae, R. pumilio, Tonatia saurophila, Uroderma magnirostrum). These are candidates, not admitted measurements. Source: Conenna et al. 2021, DOI 10.1111/geb.13278, raw traits archive DOI 10.5061/dryad.tmpg4f4xm. Their paper specifies Norberg & Rayner definitions and describes separate phylogenetic imputation; do not use imputed table. Different species values in overlapping records (e.g. Myotis muricola AR 6.8 vs 6.09827, WL 5.5 vs 4.45909) and the absence of verified common wing-area definitions prevent unqualified pooling. Several source reference numbers overlap; not independent measurement replication. Full raw Conenna table and its original references need source audit before any expanded analysis.

## Consequence

No general claim that wings determine vertical height or that phylogeny determines it instead. The existing separate open-vs-clutter functional transfer finding remains distinct. Additional sampling is justified only if new measured traits and/or field panels provide near-dissimilar contrasts and adequate same-guild, age/mass-matched support; don't change the frozen cutoffs to manufacture a positive conclusion. No modification of main, prior results, manuscript, or existing SDM.
