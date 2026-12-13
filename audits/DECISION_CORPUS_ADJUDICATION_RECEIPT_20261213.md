# Decision corpus and selected evidence adjudication receipt — 2026-12-13 JST

Audit only; no edits to main, Letter v1.0.8, fitted models or operational atlas.

## Recovered corpus
- Frozen branch census: 431 refs / 427 unique tips, commit 53bee0db575e25a8f0077554f4ccf17c1277b80a.
- Extraction commit 6e273c545862c57c5c73fec65df177c43e72630b, run https://github.com/zuizui0223/batter/actions/runs/49049216261, job 150873947195 succeeded.
- Artifact 16647874654, SHA256 9e6e858ae7adaca6513e3102a1d498743d3064a1351eedcf48a03938173a95b3, 1846757 bytes, ZIP CRC and all 665 decision Git blob SHA1s checked again locally. All 665 IDs exactly match the earlier census index, 3032139 decision-text bytes. Twelve existing evidence/source ledger files fetched from manuscript pin 8ccbf4b6ac8fb37754ed25d44d9cb9393e529adc; all ledger file hashes checked.
- Structured author decision/conclusion excerpts extracted without converting lexical markers to scientific PASS. 152 rows across latest E, LT, RA, PCC and NDT ledgers retained including negative and sensitivity outcomes. 71 exact blob matches, 16 exact commit/path matches, 22 path-only candidates (not verified as identical), 43 source paths not present in decision-document filter. The 87 exact matches correspond to 84 distinct decision documents. Separate 118-row historical coverage inventory retained, explicit ID and filename links only; no unverified estimate silently restored.

## Selected scientific evidence catalog
63 checked claim/estimand rows: 38 from pinned decision/result documents (including separately fetched G28 and V67 JSON), 25 from frozen evidence ledgers. These are not 63 independent discoveries and not an exhaustive positive count. Classification chosen by reviewer: limited support 37, descriptive decomposition 8, descriptive recorded-data association 6, main recorded-data association 4, measurement/method 3, conditional model 3, bounded counterexample 1, descriptive mapped association 1. 48 frozen decision documents linked to checked selected claims, 71 further linked to exact legacy ledger entries without new scientific adjudication, 546 recovered but not adjudicated. Retain all pending records.

Key updates:
- TA3 (independent measurement source, outcome-aware focal A. lituratus): on the previously problematic A. lituratus–C. perspicillata pair, strict gross-wing MAE 3.343127 to 2.164395 with digit ratios; direction accuracy 0 to .7. This is a targeted one-taxon comparison on known capture outcomes, not independent causal evidence or a resolution of all morphology overlap. Use exact source URL from local catalog.
- G28 separately inspected newer branch e5cbc6998c6d27721941aee8c56c3b835e853c66: species-specific cover slopes improve held-year/site/double-cold history NLL 3.040/3.111/3.271%; residual same-site profile vs cover+geography binary CE 9.259% better. Recorded detections, no true abundance or vertical validation. https://github.com/zuizui0223/batter/blob/e5cbc6998c6d27721941aee8c56c3b835e853c66/prospective/held_forest_configuration_spine/G28_ENVIRONMENT_LOCAL_RECURRENCE_DECISION_20261213.md
- V67 original result JSON confirmed 159 short species-region rows; fine residual .206967/.114689; outside .225348/.117241, four regions positive in both metrics. Mapped exposure only; later environmental restrictions limit ecological inference. https://github.com/zuizui0223/batter/blob/bb173dc1f49ed04c43ac42135901f813044c4133/prospective/macro_community_fd/V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json
- Historical 14/15 temporal diet-order match confirmed in corpus; six taxa, three genera and same forest, not direct resource height or independent forest. Earlier headline 96.6% genus attribution and external AUC .86 were not located by literal numeric search in these 665 decision texts. This is not evidence those estimates are false or absent from other result artifacts or external drafts.

## Local deliverables (not uploaded to repository)
Bundle batter_evidence_adjudication_20261213.zip SHA256 42a81b02ef18899dbbcce86622cbec193c8bb2391e6e97c193af6c7b2120e214; verified ZIP CRC.
- batter_checked_positive_evidence_20261213.tsv SHA256 093e2fbf60f31420c469d3c05c5618cfc3ee068843189f019fe62372fb3da4f2
- batter_665_body_crosswalk_20261213.tsv SHA256 4e0bdb757a5628395f4ceab90c7538a256238499b915df11d8787458597e0a17
- batter_legacy_claim_crosswalk_20261213.tsv SHA256 547882c55c5b127f8a07b1cabe8e09381a69a12953388dcffc90f58b287dfb2b
- batter_historical_118_crosswalk_20261213.tsv SHA256 ac83af8fa6066dd5685445c03250a862765e343a06fb44fed93e4a1cb08c69d8
- Summary JSON and local extraction/adjudication scripts included.

Remaining: adjudicate 546 still-unreviewed decision documents and resolve legacy path-only candidates; individual Claude 47-row table unavailable, so exact reconciliation/new discovery counts not certified. Do not conflate readback, source records, dependent comparisons, or distinct estimands with independent biological replications.
