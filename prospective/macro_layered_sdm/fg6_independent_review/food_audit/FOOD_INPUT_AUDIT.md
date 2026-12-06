# FG6 food-input audit — no ecological outcomes opened

2026-12-06 JST. This audit prepares a data update to the completed FG5 comparison. It reads only source interactions, reference/site geography, accepted plant identities/native ranges and geographic support metadata. No bat range fractions, environmental values, old prediction values or new ecological fits were read or calculated.

## Ready for the fixed-six food update

Munster (2011), primary Table2, printedp27, provides51 positive named plant–bat pairs for7 originally named bat units and11 authored plant names. The archived primary extraction was used directly, not the83 Munster strings in NeoFrugivory. The previously audited WCVP/IPNI evidence resolves10 plant names and44 links. Seven links to **Piper gaudichaudianum Kunth** remain unresolved by source author and are retained in each affected bat's original-name coverage denominator.

| Original bat unit | Positive named links | Author-resolved links | In frozen FG5 six |
|---|---:|---:|---|
| Artibeus cinereus |4|3|No; no modern alias applied|
| Artibeus fimbriatus |4|3|No|
| Artibeus lituratus |8|7|Yes|
| Artibeus obscurus |7|6|Yes|
| Carollia perspicillata |9|8|Yes|
| Sturnira lilium |9|8|No; historical complex not resolved here|
| Sturnira tildae |10|9|No; full-fold gate still fails|

For the original six-species cohort, this supplies24 raw named links:21 resolved and3 unresolved retained in the denominator. All original six still pass the unchanged requirement of at least3 accepted native-food taxa and at least80% of unique original plant names resolved in every eligible held fold. This is a source-support gate, not evidence for a better ecological model.

The source is one reserve, Salto Morato in Paraná, Brazil, WGSRPD BZS/group84. **Exclude the whole source when84 is held**, including every named/unnamed food observation and every sampling site within that reference. No new independent geographic replication is created.

Among66 species×fold combinations in the two overlapping geographic frames,27 own-food sets change:9 each for A.lituratus, A.obscurus and C.perspicillata. Their respective new accepted food pairs in the global eligible-source set are4,5 and4; reference-specific held exclusions can change the exact set difference. Own resources change in27 combinations, opposing resources in54, same-guild resources in45 and background resources in54. All four resource terms remain unchanged for the12 species×fold combinations where84 is held. Full1,830-row before/after resource matrices are supplied without CF predictors or responses.

Therefore a fixed-six comparison can reuse all66 unchanged CF fits plus the72 unchanged BG-containing held84 fits. There are324 BG-containing model fits whose input matrix may change, before any additional author-resolution layer is considered. The saved baseline must be matched by exact inputs and model specification when reused.

## Sturnira tildae remains below the all-fold gate

| Held group | Old resolved names / all names | With current Munster audit | Accepted native taxa after | Gate |
|---|---:|---:|---:|---|
|79|8/11|16/20 =80.00%|16|Pass|
|80|8/11|16/20 =80.00%|16|Pass|
|82|3/5|11/14 =78.57%|11|**Fail**|
|83|8/11|16/20 =80.00%|16|Pass|
|84|5/6|5/6 =83.33%|5|Pass; Munster excluded|
|85|8/11|16/20 =80.00%|16|Pass|

At82, the unresolved names are Munster's Piper gaudichaudianum plus Solanum asperum and Solanum grandiflorum in old BPR158. The exact old raw rows are BPI2409 and BPI2413. Separately, the old S.tildae row BPI1429/BPR085 has original Solanum torvum and NeoBat current Solanum rudepannum. These are retained as source-name issues; no synonym or author repair is inferred in this audit. A later documented botanical author resolution would be a distinct input layer, not grounds to lower80% or remove unresolved names from the denominator.

The candidate food-support summary also contains units such as A.jamaicensis, A.planirostris and S.lilium that pass a food-count gate under their current ledger strings. **That does not confer guild-label or bat-taxon compatibility.** Historical remapping/splits and source-specific holds require the separate roster audit. No additional species is admitted by this food audit.

## NeoFrugivory intake decisions

The downloaded bat subset contains2,315 rows. Of these,1,752 are explicitly inherited from NeoBat,343 are Bredt secondary-compilation rows and15 are Stevenson secondary-citation rows. They are not new independent sources. The205 direct-primary candidates comprise83 Munster rows and122 rows from11 other study strings. The latter remain held pending primary interaction, full-reference geography, botanical and taxon verification.

Of the83 raw Munster strings,43 match a positive named Table2 cell under formatting-only bat/plant matching,16 match a zero Table2 cell, and24 have no exact match to a named positive or zero cell. Some names differ from the literal original bat names, and some plants do not occur in this selected table. These counts do not assert that every unmatched string is false elsewhere in the thesis. They establish that the raw83 cannot be imported as51 primary positive Table2 links. The raw records are preserved and the actual primary positive table is reconstructed independently.

The10 resolved plants have101 strict native-area rows. Five overlap the old native cache and match its complete area sets exactly. Rubus rosifolius Sm. remains a real positive observation for A.lituratus, but the fixed native-range backbone has no native American area for that taxon; Brazilian introduced records remain excluded. Native-only availability and the positive feeding observation are distinct facts.

## Deliverables

- `munster2011_food_candidate_ledger.csv`: all51 positive named cells, including7 unresolved records and explicit whole-reference group84 exclusion.
- `munster2011_resolved_native_areas.csv`:101 rows/10 accepted taxa; unresolved Piper excluded from the predictor lookup only.
- `candidate_species_all_fold_food_support.csv`, `candidate_food_support_summary.csv`: outcome-free support gates; no implied roster permission.
- `sturnira_tildae_all_fold_food_support.csv`: exact bottleneck with unresolved names and references.
- `fixed_six_food_set_changes.csv`, `fixed_six_updated_external_food_sets.csv`:66 exact set comparisons and updated fixed-six plant sets.
- `fixed_six_resource_predictor_changes.csv`, `fixed_six_resource_change_summary.csv`:1,830 resource-only rows and66 change summaries.
- `neofrugivory_munster_primary_overlap.csv`, `other_direct_primary_candidates_held.csv`, `direct_candidate_source_queue.csv`: explicit candidate/hold partitions.
- `food_support_receipt.json`, `audit_fg6_food_support.py`: hashes, source read allowlist and reproducible audit.

The source-ledger reconstruction reproduces all old FG4 six-species food-support counts exactly. The five original BPR125 Piper aduncum author repairs, thirteen Carollia brevicauda source-concept holds, twelve unsafe references and the two guild-classification references remain unchanged.
