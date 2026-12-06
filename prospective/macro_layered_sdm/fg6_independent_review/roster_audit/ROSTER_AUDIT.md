# FG6 input-only roster audit

2026-12-06 JST. All18 Delaval CF/UF rows, all10 previously recovered Marques2012 rows and all5 DiazB2023 fruit-guild rows were screened:33 source rows,23 distinct literal binomials. No mapped range fractions, response values, fitted models or new ecological outcomes were read. Existing FG4/FG5 files were not changed.

## Decision for the next analysis

The clearest prospective addition is **Sturnira tildae**. It has an explicit Delaval UF label, separate Henry2007 corroboration, an unchanged NeoBat name and an exact frozen range key. The earlier bounded taxonomy review found no concrete named split or contrary source reidentification affecting this unit. It may be added only after every unchanged food-support gate passes.

Adding it to the retained six would give canopy3species/2genera, understory4species/3genera:7species and5genera overall. **No genus would occur in both guilds.** This improves genus representation but does not remove genus–guild confounding. No independently supported opposite-guild congener comparison was found among these source rows.

The source ledger is exhaustive for the declared input pool, not a selected list based on model results. Raw food counts in the CSV are before source exclusions, native-name resolution and held-region exclusions; they must not be used as the final eligibility decision.

## Candidate handling

| Candidate | Guild/name evidence | Required handling |
|---|---|---|
| Existing6 FG5 units | Previously adjudicated | Preserve units and all exclusions, including13 historical Central American brevicauda food rows. Lituratus remains an explicitly historical broad unit. |
| Sturnira tildae | Delaval UF; Henry corroboration; exact names | Clear new-genus candidate, pending complete food gate. |
| Artibeus concolor | Delaval CF; literal matching names | Food support must pass; adds no new genus. |
| Ametrida centurio | Delaval CF; exact range/name | One named food in original NeoBat, before exclusions. |
| Phylloderma stenops | Delaval UF as printed | Keep unusual UF label; no surprise-based exclusion. Zero literal named fruit links in original NeoBat. |
| Vampyrodes caraccioli | Delaval UF as printed; literal range exists | Keep original label. Literal unit has zero foods; do not borrow records currently mapped to V.major, which has a separate range key. |
| Vampyriscus brocki | Literal Marques2012 CF and range key | No original NeoBat food links. Delaval's Vampyressa spelling is not silently aliased. |
| Artibeus planirostris | Literal Marques2012 CF | Do not transfer Delaval's jamaicensis label. Restrict any food admission to source-confirmed planirostris; only one named link survives literal original-name restriction in frozen NeoBat: BPI2544, Psidium guajava. |
| Uroderma bilobatum | Explicit source CF | NeoBat separates convexum while frozen range names do not. Concept grain must be resolved; no automatic pooling or label transfer. |
| Chiroderma trinitatum | Delaval CF | Gorgasi split affects trinitatum, not villosum. Frozen sources differ in split-name coverage; literal trinitatum has no named foods. |
| Historical A.jamaicensis, P.helleri, C.castanea | Published labels exist | Preserve source-series/taxon-concept holds. No geography-based conversion to planirostris, later Platyrrhinus species, or benkeithi. |
| A.gnomus, E.macconnelli, V.brocki generic-name variants | Explicit original Delaval labels | Proposed modern aliases remain documented candidates, not applied transformations. Food support is sparse or absent regardless. |
| DiazB D.anderseni and S.lilium | Published literature-derived VS | Additional source adoption/provenance and concept checks needed; no genus-based labels. Lilium/giannae remains unresolved. |

Phylloderma and Vampyrodes are not excluded because their labels are surprising. Delaval's common source-provenance limitations apply to all its species rows. Concrete identity issues and objective food gates are handled separately.

## Munster2011 original names

The four original names intersecting the proposed seven are Carollia perspicillata, Artibeus lituratus, Artibeus obscurus and Sturnira tildae. No new bat-name conversion is required for those operational units. Their named-plant entries still require author, native-area and source-geography gates.

The other columns—Artibeus cinereus, Artibeus fimbriatus and Sturnira lilium—are retained in the intake but are outside this proposed roster. Inclusion in a fruit study does not supply an independently validated canopy/understory label. No genus propagation or modern alias was made.

## Evidence and reproduction

- Delaval2005: https://doi.org/10.3406/revec.2005.1253 ; all18 original rows and definition audit retained in fg4_work/guild_sources.
- Henry2007: https://doi.org/10.1111/j.1365-2656.2007.01258.x ; explicit four-species understory list. This corroboration shares an author and source links with Delaval and is not an independent label vote.
- Marques2012: https://doi.org/10.3161/150811012X654862 ; source-series and taxonomy decisions retained in fg4_work/taxon_concept_audit.md.
- DiazB2023: https://doi.org/10.3389/ffgc.2023.1082427 ; original supplementary table and provenance limitations retained in fg4_work/guild_sources.

Run `python fg6_work/roster_audit/build_roster_audit.py` from the workspace root. Input hashes are recorded in roster_audit_receipt.json. The separate botanical identity adjudication is in PLANT_IDENTITY_REVIEW.md.
