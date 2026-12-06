# Selected FG4 roster: bounded taxon-concept compatibility audit

Date: 2026-12-06. Scope: Delaval et al. (2005) French Guiana guild labels against the frozen NeoBat names and B54 range keys. No outcomes inspected; no interaction or range data changed.

## Decision-relevant finding

The concrete mismatch requiring a source-scoped decision is **Carollia brevicauda in historical Costa Rican diet sources**, because the frozen range table distinguishes C. brevicauda and C. sowelli but NeoBat retains old brevicauda names for those records. This does **not** invalidate Delaval's French Guiana brevicauda guild label.

Parent's agreed primary-analysis handling: retain the French Guiana guild label and hold **13 binomial fruit rows** (12 Costa Rica, 1 unresolved Panama) from the primary input. The Panama record is held as unresolved, **not declared sowelli**. No bat-name reassignment is proposed or applied here.

The proposed Chiroderma villosum/gorgasi conflict is a false alarm: **gorgasi was separated from trinitatum, not villosum**. The 2020 primary revision retains C. villosum as one polytypic species. A blanket voucher requirement for all selected names is not supported by this audit.

## Compatibility by focal name

| Delaval name | B54 key | Frozen NeoBat | Finding for the proposed unit |
|---|---|---|---|
| Artibeus obscurus | artibeus_obscurus | 11 rows retain that name | No concrete named split or source-specific contradictory reidentification found in this bounded search. Retain as a source-compatible operational unit; absence of a detected contradiction is not a proof that every specimen was correctly identified. |
| Artibeus lituratus | artibeus_lituratus | 239 rows under the name, including one original leading-space variant | A real lituratus/intermedius species-limit dispute exists. Neither frozen source has an intermedius key/name, so no different-grain split-key contradiction was demonstrated. A shared historical broad unit is defensible if explicitly described as such; it must not be advertised as a certified current narrow lituratus concept. |
| Chiroderma villosum | chiroderma_villosum | 28 unchanged villosum rows | Compatible with the 2020 revision. Its two subspecies remain within villosum. No villosum→gorgasi mapping occurs in NeoBat. |
| Carollia brevicauda | carollia_brevicauda | 62 unchanged rows | French Guiana guild label compatible; global diet aggregation has a concrete Central American old-name problem. Review the attached row list before joining all 62 records to the strict brevicauda range. |
| Carollia perspicillata | carollia_perspicillata | 396 identical-name rows plus 28 Carrolia spelling variants | No concrete named split or source-specific contrary reassignment found. Identification overlap with brevicauda is documented, but it does not establish a misidentification of these particular source records. No blanket exclusion or voucher gate. |
| Rhinophylla pumilio | rhinophylla_pumilio | 26 unchanged rows, plus two original pumilio rows currently mislabelled Platyrrhinus sp. | No concrete taxonomic split found. The two inconsistent database rows are transcription/mapping issues, separate from species delimitation. BPI0353 has primary support for correction; BPI0281 remains pending its original source. See the existing taxon_concept_audit.md. |
| Sturnira tildae | sturnira_tildae | 20 unchanged rows | No concrete named split or contradictory source reassignment found in this bounded search. Do not transfer the separate lilium/giannae issue to tildae. Guild evidence and coverage remain separate tasks. |

These row counts refer to all raw NeoBat interactions, not fruit-only eligibility, effective observations, or model results.

## Chiroderma: exact distinction

Garbino, Lim & Tavares (2020), *Systematics of big-eyed bats, genus Chiroderma Peters, 1860*, Zootaxa 4846(1):1–93, DOI [10.11646/zootaxa.4846.1.1](https://doi.org/10.11646/zootaxa.4846.1.1), explicitly retain villosum with subspecies villosum and jesupi. Their gorgasi treatment elevates a former trinitatum subspecies. The mainland villosum unit therefore does not acquire a gorgasi split from this revision.

Primary publisher abstract: https://www.mapress.com/zt/article/view/zootaxa.4846.1.1/0

Local checks:

- B54 has doriae, improvisum, salvini, trinitatum and villosum; no gorgasi or jesupi range key.
- NeoBat has one trinitatum→gorgasi record (BPR013, Bonaccorso 1979, Barro Colorado Island, Panama), and no villosum→gorgasi record.
- The missing gorgasi key could matter if trinitatum/gorgasi were selected. It is not a reason to reject selected villosum.

## Carollia brevicauda: concrete source-grain mismatch

Baker, Solari & Hoffmann (2002), *A new Central American species from the Carollia brevicauda complex*, Occasional Papers, Museum of Texas Tech University 217:1–12, distinguish the Central American clade, including western Panama, as sowelli and retain the eastern Panama–South America clade under brevicauda. Their examined brevicauda specimens include Guyana and Suriname. Thus the published change is relevant to historical Central American names, not a demonstrated invalidation of French Guiana brevicauda.

Primary PDF: https://www.depts.ttu.edu/nsrl/publications/downloads/OP217.pdf

Relevant printed pages: 1 (clade/name scope), 4 (sowelli description and distribution), 9 (examined specimens). The PDF has two preceding cover/editorial pages; printed p.1 is PDF index 2.

Frozen records retained under C. brevicauda:

| Country / source | Raw rows | Fruit rows present in frozen binomial table | Qualification |
|---|---:|---:|---|
| Costa Rica, BPR025 Cunningham 1995 | 1 | 0 | Nectarivory, outside a fruit-only analysis |
| Costa Rica, BPR031 Engriser 1995 | 1 | 1 | Monteverde; historical name subject to the split |
| Costa Rica, BPR088 Lopez & Vaughan 2004 | 3 | 3 | La Selva; publication after the split does not prove its identifications adopted it |
| Costa Rica, BPR117 Palmeirim et al. 1989 | 11 | 8 | La Selva; remaining three plant labels unresolved |
| Panama, BPR048 Giannini & Kalko 2004 | 1 | 1 | Barro Colorado; separate boundary review, not a blanket Panama→sowelli rule |

The four Costa Rican source groups total 16 raw rows and 12 binomial fruit rows. The additional Panama row has not been classified as sowelli. Baker et al. themselves retain a Panama brevicauda specimen (Altos de Campana), so a country-level reassignment would be unsound.

The attached CSV is a **review list**, not an accepted bat-species crosswalk. It preserves original and current names, source, locality and interaction type. No record has been relabelled using geography. This is enough to identify the material mismatch and scope an exclusion/sensitivity or a further source-level adjudication without discarding the French Guiana guild label or all brevicauda observations.

## Artibeus lituratus: disputed modern rank, no demonstrated frozen-input contradiction

Redondo et al. (2008), *Molecular systematics of the genus Artibeus (Chiroptera: Phyllostomidae)*, Molecular Phylogenetics and Evolution 49:44–58, DOI [10.1016/j.ympev.2008.07.001](https://doi.org/10.1016/j.ympev.2008.07.001), report molecular results supporting lituratus and intermedius as conspecific. Other treatments recognize intermedius; the 2025 primary genome publication explicitly summarizes the continuing disagreement.

Primary abstract: https://pubmed.ncbi.nlm.nih.gov/18662791/

Primary genome article: https://pmc.ncbi.nlm.nih.gov/articles/PMC12344409/

The local evidence is limited but relevant: B54 has lituratus and lacks intermedius; NeoBat likewise has no original or current intermedius label. This is **not proof** that B54's geometric range includes every intermedius population. It means the proposed automatic block from a mismatched named split was not substantiated. Preserve the frozen historical unit explicitly; do not silently claim a fully harmonized modern narrow species.

## Identification uncertainty is not a demonstrated mismatch

Lemos, Tavares & Moras (2020), *Character variation and taxonomy of short-tailed fruit bats from Carollia in Brazil*, DOI [10.3897/zoologia.37.e34587](https://doi.org/10.3897/zoologia.37.e34587), document overlap in diagnostic characters while retaining brevicauda and perspicillata as distinct species. That establishes a general identification limitation, not the misidentification of Delaval's specific records.

Primary text: https://www.scielo.br/j/zool/a/Y8Szq9Hqzs6g6Ms4gJctM5v/?lang=en

This audit does not impose a universal original-voucher requirement. The appropriate gate is a **concrete contradiction affecting the selected operational unit**. Delaval's Artibeus jamaicensis remains excluded from this exercise as instructed, pending its separate jamaicensis/planirostris issue.

## Local evidence and limits

Inputs read: fg3_work/inputs/neobat.zip (Records, References, Sites, binomial table), fg4_work/inputs/range_taxonomy.csv, and B54 source_mapping.csv for names only. B54 result files, fitted models, effect sizes and test outcomes were not read.

Companion files: selected_roster_taxon_keys.json; carollia_brevicauda_source_review.csv; taxon_audit_sources/baker2002_OP217.pdf. Original datasets were not changed.
