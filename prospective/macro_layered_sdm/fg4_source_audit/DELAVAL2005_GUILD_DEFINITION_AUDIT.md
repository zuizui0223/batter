# Delaval 2005: complete source roster and definition audit

## Completed

`delaval2005_complete_cf_uf_roster.csv` transcribes all 18 CF/UF rows from Table I, p153: 12 CF and 6 UF. All original binomials and row codes are unchanged; no synonym mapping, inferred species, or outcome screening was applied. Source pages 153–155 were visually checked. `delaval2005_roster_receipt.json` records file hashes and transcription checks.

## Definitions and provenance

Primary paper: https://doi.org/10.3406/revec.2005.1253

Methods p151 assigns guilds using field observations plus literature; nomenclature follows Charles-Dominique et al. 2001. CF concerns fruits from trees at the “canopy and sub-canopy level of forests”; UF concerns “fruits of shrubby understorey plants”. These are feeding-resource guilds, not categories inferred here from capture-height counts.

The p155 footnote literally states: “CF is canopy frugivore, GF is understorey frugivore”. However, all six relevant table rows print UF. The CSV preserves UF and explicitly flags this discrepancy; UF's interpretation is supported by methods and species-specific discussion. Phylloderma stenops and Vampyrodes caraccioli remain UF as printed, with review flags. Their labels are not silently corrected or excluded.

Species-specific observation-versus-literature provenance is not enumerated. No genus-based missing-value imputation procedure is described in these methods; this does not prove that every label has an independent feeding observation. The classification and captures precede focal GEDI measurements.

## Henry 2007 corroboration and dependence

Primary paper: https://doi.org/10.1111/j.1365-2656.2007.01258.x

Methods, Study area, explicitly identifies Rhinophylla pumilio, Carollia brevicauda, C. perspicillata and Sturnira tildae as the local understorey fruit guild. Results, Bat abundance, reiterates these four species in the 267 captured understorey fruit bats. Species identification follows keys derived from Charles-Dominique et al. 2001 and Simmons & Voss 1998. The separate reservoir study corroborates the four labels, but shares an author with Delaval 2005 and cites that paper for food-resource descriptions. Therefore it is separate empirical corroboration, not wholly independent literature provenance or a second independent label vote.

## Exact source locations

- Delaval methods: p151, Space, time and food partitioning among vegetarian bats.
- Delaval original rows: Table I, p153, https://www.persee.fr/renderIllustration/revec_0249-7395_2005_num_60_2_T5_0153_0000_1.png
- Delaval table continuation: p154, https://www.persee.fr/renderIllustration/revec_0249-7395_2005_num_60_2_T5_0154_0000_1.png
- Delaval footnote: p155, https://www.persee.fr/renderIllustration/revec_0249-7395_2005_num_60_2_T5_0155_0000_1.png
- Delaval article: https://www.persee.fr/doc/revec_0249-7395_2005_num_60_2_1253
- Original local evidence is in `../taxon_audit_sources/`: p151 HTML/text and Table I p153/p154/p155 PNGs.

The full roster is a source-transcription deliverable. Eligibility for FG4, historical/current taxon concepts, contradictory external guild labels, and food support are separate parent-controlled gates.
