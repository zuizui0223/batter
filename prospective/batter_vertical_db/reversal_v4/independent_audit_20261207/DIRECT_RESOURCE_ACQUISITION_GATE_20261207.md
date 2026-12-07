# Direct vertical resource acquisition gate — 2026-12-07

## Decision
NO_NEW_INDEPENDENT_PAIRED_FOREST_ADMITTED. The current task is acquisition, not further fitting of aggregate prey indices or species diet proxies. This is an additive audit on the independent v4 audit branch; no successful model was rerun, no new biological effect estimated, and no main/manuscript branch modified.

## Expanded source audit
| Source | Verified support | Admission decision |
|---|---|---|
| Armitage & Ober 2012, DOI 10.1644/11-MAMM-A-169.1 | Florida, 24 sites at each of two forests; lower and upper acoustic observations for extreme fire regimes; insect blacklight trap at 3 m, on separate sampling nights | Not a measured upper/lower prey ratio. Exclude direct vertical resource test. |
| Adams et al. 2009, Australian harvested forests | Three height bands, insect catches, 456 detector-hours, four echolocation guilds. Published activity and insect abundance have contrasting vertical patterns. | High priority for original joined data, but no species-level joined file retrieved. Thesis institutional URL https://ro.uow.edu.au/theses/3702 inaccessible in current environment. Ask whether identifiable species records are available; do not assign guild detections to species. |
| Hodgkison et al. 2004, Kuala Lompat | 352 captured fruit bats, eight species, 72,306 m2h; published vertical strata and fruit phenology from same survey | Potential original linked taxon/date/layer data, not two independent surveys. No complete joined raw matrix retrieved. |
| Sivault et al. 2024, DOI 10.1111/1365-2656.14146, Tomakomai | Layered foliage arthropods and bat activity; reported 79 passes, five bat species. Dryad 10.5061/dryad.xpnvx0kq2 is arthropod/herbivory material | Foliage arthropod abundance not equivalent to accessible flying prey, and no raw bat table recovered. No admission. |
| Lee et al. 2017, DOI 10.1186/s12898-017-0146-8, Iriomote | 416 sightings in 357 encounters, 50 surveys, 12 transects, perch height/behaviour/tree identity/crop estimates. Data availability: contact corresponding author. | Valuable single-species use/availability test if data provided. Not an independent multispecies forest-rank replication; crop size per tree not necessarily layer-specific fruit mass. |
| France prey study; Swedish turbine observations; Thailand nocturnal insect strata; 2026 canopy-crane predator studies | Various partial bat/prey/height combinations | Pooled bat layers, incomplete insect-height sampling, or no paired bat response respectively. Not admitted. |

The public searches are bounded, not exhaustive. A failed download is an access failure, not evidence that a dataset does not exist. Local external-domain DNS failed; Australian institutional repository thesis and several supplements could not be retrieved. No unpublished source or raw file has been obtained by author contact.

## Cross-branch duplicate-work check
The following already completed analyses were reopened on their own branches and are not new results of this audit.
- Calakmul resource mass: `6b92fbd48742a912ed2dea0215128da9faa20641`, `prospective/calakmul_resource_mass/DECISION.md`, blob 65d8da55ff2dd9f666266aa90653d9783ba4e8c4. 729 captures, 18 site-season rows, pooled upper (>6.5 m) fruit mass 91.05%; capture table pools height; canopy unsampled. Held-site mass model MSE 9.283455 vs baseline 8.582752. Not a direct vertical resource test.
- Fruit height source boundary: `8a538ec8eeaa551dc33c90ef4a60b42ffc9f8546`, `prospective/fruit_height_source_boundary/DECISION.md`, blob 5bca0be328d57c1142d667c8fba19f236146181d. Piper camera distance not fruit height; Mauritius damage pooled; Iriomote raw data by request. No admitted independent source.
- Flower availability: `e32e4d2f935f0091272b535d683bb12048c27e88`, `prospective/flower_availability_transfer/RESULTS_JA.md`, blob f0468bc2f3a50294c492ffd486fa3a3a90ae8fc9. 239 pollen links, 4 seasons; S->SA CE 2.200535->1.987568, 2/4 seasons improve, leave transition season out reverses mean gain. No flower heights.
- Shared resource vertical mechanism: `eb99d64e196feb70fae8c6206049a94e52b33f51`, `prospective/shared_resource_vertical_mechanism/DECISION.md`, blob 20b826fbdfb78ff4fc747914dc183edaecc17bc7. Strict replicated-link sensitivity reduces modeled upper/lower importance disagreement to 41.889%; support gate not met. No observed trait attribution support.
- Prior current-branch Amanã decision: `4a599f170b20ba86ecafc2665b4d5559d27db290`, direct fruit-index comparison; unresolved source label conflict and inconsistent transfer gains. No further aggregate-index tuning.

## Prioritized acquisition requests
1. Salto Morato: Carvalho thesis https://hdl.handle.net/1884/41807 (2013–14 survey; 68 sampling nights; 3 strata; archived 12 monthly fruiting summaries). Request original plant/species-by-month-by-layer phenology rows and species-by-net-by-date capture records and effort, including sampled zero rows. Verify whether crop or Fournier intensity and sampling area can be linked. Same survey as later publication must not count twice.
2. Amanã: Pereira et al. DOI 10.1111/j.1744-7429.2010.00635.x and corresponding stratified survey annex. Request station/date/stratum/fruit taxon/count/area or effort, matched species-level captures/net effort, and clarification of contradictory Fig. 2 A/B assignments.
3. Australian Adams et al. 2009: request original paired trap and acoustic deployment tables, detector/height/date/site IDs, effort, insect order/species counts or biomass, vegetation measures, and species-level call IDs only where validated. Treat guilds separately.
4. Kuala Lompat: request the original vertical mist-net and fruit-phenology tables, with plant taxon/month/height/effort and exact bat identities/net effort. Audit overlap of companion articles.
5. Iriomote: separate single-species resource-selection module. Request encountered trees/crops, perch heights and surveyed available trees with transect/date IDs, not a direct substitute for pair ranking.

## Admission rule before analysis
Require actual raw rows, linked site and time windows, consistent stratum boundaries or documented physical heights, observed resource quantity by stratum and taxon, capture/detection records with effort and explicit zero-vs-missing distinction. Document response (capture/feeding/flight), possible detection biases and taxonomic resolution. Retain the original sampling unit. Do not infer missing upper effort, split guilds, or use tree height as fruiting height. Multiple independent forests required for a macro transfer test. Single-species and among-tree tests must remain separately labeled. The next operation requiring new data is author inquiry; no requests sent.
