# FG3 executed decision — source support fails before ecological scoring

2026-12-06 JST. **Primary decision: SOURCE_SUPPORT_STOP.** The source pipeline ran successfully, but the canopy/understory resource-geography comparison does not have the required taxonomic and dietary support. This is not a null ecological effect. No FG3 regression, held prediction, p-value, or structure–resource interaction was computed.

## Execution and verification

Protocol commit bb45b18473f5a7e3f7858796fa1c0d96c0a1f806; source code c753c9cc04900d710bd99e1f75023e013ef3881c; workflow execution commit 7254560ae5e687e6afdda41cd464a8cd40996140. [Run 47642929285](https://github.com/zuizui0223/batter/actions/runs/47642929285), job146061198435: SUCCESS. Artifact15984726793, SHA25680ab9ae9910975f800114481515be41e47010c7ee023e1de4816ec718f3e823d, six source audit files. All original source hashes, archive CRCs, geographic keys, source row identities and WCVP censuses passed. An independently written local audit agreed exactly on every species/group support quantity. Remote and local source results also agreed exactly.

Only area/group/parent-count metadata were parsed from FG1. No bat outcome, prediction or previous effect was parsed or used. Archive integrity checks do traverse archive bytes. WCVPv16 extraction recovered57 exact-name rows,88 candidate metadata rows,51 accepted species candidates and845 candidate native-area records; candidates were not automatically assigned.

## Fixed-roster support

| Frame | Areas / sampled parent cells | Geographically eligible folds / held areas | Complete canopy roster | Complete understory roster | Decision |
|---|---:|---:|---|---|---|
| Core, WGSRPD79–84 |25 /1,094|5 /24|3 Artibeus species;1 genus|Carollia perspicillata;1 species,1 genus|STOP|
| Broad, WGSRPD79–85 |30 /1,153|6 /29|same|same|STOP|

The rule requires at least3species and2genera **per guild** after excluding all references associated with the whole held region, and at least3native food taxa with80% original-name coverage per species. Even allowing species to vary across folds would not help: zero folds in either frame meet both guilds' thresholds. No thresholds or rosters were loosened.

Before any geographic holdout, safe canopy food lists retain only A.planirostris, A.lituratus and A.obscurus at the80% threshold. Platyrrhinus helleri has10resolved of13original food names (76.9%); Uroderma bilobatum7/11 (63.6%); Vampyriscus brocki has no binomial food link in the frozen source. All five safe P.helleri references and all seven C.castanea references are in Central America, leaving no external list when that region is held. R.pumilio falls to7/9 (77.8%) in the northern and western South American folds. These values concern the available database, not absence of food consumption in nature.

The169NeoBat references span1957–2007, so the2012guild-classification article is not directly reused as a food-list reference. Twelve source references with nonunique/unmapped sites are excluded; full held-region exclusions use all2,571original interaction rows and200site records.

## Primary-source recovery and a bounded name-level diagnostic

The original Uieda & Vasconcellos-Neto paper, p.450, explicitly supplies the authors for **Solanum grandiflorum Ruiz & Pav.** and **S.asperum Rich.** ([primary PDF](https://www.scielo.br/j/rbzool/a/GQ3CtvLySWqntgwzrgRgWLJ/?format=pdf&ilang=en&lang=pt)). Pinned WCVPv16 metadata joins these authored names unambiguously to accepted IDs3031918/IPNI819358-1 and3031520/IPNI818335-1 respectively. The evidence is reference-specific: BPR158 only.

A separate, deliberately generous **nomenclatural diagnostic** applies these two rules to all four matching BPR158 fruit records (S.tildae and C.perspicillata), leaving the original ledger unchanged and retaining all other ambiguities. It reads no ecological outcomes. The all-fold understory roster rises from1species/1genus to2species/2genera (S.tildae plus C.perspicillata); canopy stays3species/1genus. Both frames still STOP, and zero individual folds meet both guilds' support. See `fg3_source_audit/nomenclatural_support_diagnostic.json` and the reproducible `fg3_source_evidence.py`.

These name rules are **not primary-model-approved biological identifications**. Historical use of an authored name is not a modern voucher redetermination. In particular, current [POWO S.grandiflorum Ruiz & Pav.](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:819358-1) lists a native range in Bolivia, Colombia, Ecuador and Peru, whereas the historical study was at Manaus. That discrepancy remains unresolved; geography must not be used to choose another homonym.

Other focal source records remain unresolved. BPR052 [Gorchov et al.1995, Table5 p.239](https://davidgorchov.weebly.com/uploads/1/0/8/3/108352869/gorchov_et_al_1995_oikos.pdf) confirms Uroderma's Piper aduncum/Solanum lanceolatum links but omits plant authors in the recovered table. BPR125 [Reis & Guillaumet1983](https://horizon.documentation.ird.fr/exl-doc/pleins_textes/pleins_textes_5/b_fdi_12-13/16708.pdf) confirms focal feeding links; author/voucher identity was not completed because direct access redirects to maintenance and indexed OCR is insufficient for an approved mapping. BPR018's historical Ficus retusa var.nitida lacks an author and itself has multiple concepts. No blanket name replacements were made.

For BPR085, the two-page [Lobova & Mori2004 primary article](https://www.nybg.org/botany/tlobova/Publications/Lobova_Trop_Ecol.pdf) did not substantiate the database's S.tildae–Solanum rudepannum record in recovered text. The article mentions S.torvum and Piper bartlingianum. This is **unresolved attribution**, not proof of a particular database error, and does not justify replacing the plant or accepting a hyphen correction as food-link evidence.

## Bat taxon concepts: limitation added to FG1/FG2

Marques, Ramos Pereira & Palmeirim2012 p.186 confirms the exact six/four historical guild names ([primary institutional PDF](https://www.mamiraua.org.br/documentos/57a444e38703111c2870cbdbe3f0d857.pdf)). The source is an Amazonian diet-composition analysis. It does not establish the identity of those historical taxon concepts across every contemporary range-cache and food-database name.

The raw NeoBat table contains14source-name/current-name/reference combinations affecting four focal source names. Examples are C.castanea→C.benkeithi and U.bilobatum→U.convexum; the table also contains two Rhinophylla pumilio→Platyrrhinus sp. records (BPI0281/BPR022 and BPI0353/BPR027), which cannot be treated as a validated synonymy. These are **documented raw-table discrepancies**, not all accepted taxonomic corrections. Save every case in `historical_bat_name_changes.csv`; no new bat reassignment was introduced.

Consequently, retain FG1/FG2 numerical outputs as exploratory computations under historical name-label matches. Their guild interpretation additionally depends on an unresolved source-specimen/taxon-concept crosswalk. Do not transfer these labels to benkeithi/incarum/convexum from geography alone, and do not promote the FG2 positive sensitivity arms into evidence of a general vertical feeding mechanism.

## Reopening condition

Reopen ecological scoring only after a documented taxon-concept crosswalk and source-specific food identities restore at least3species and2genera per guild on the fixed external-reference folds. The priority is independent, identifiable food records for a non-Artibeus canopy genus, plus a third persistent understory species. This needs source/voucher evidence; additional model fits or relaxed name-coverage thresholds do not resolve it. Main branch and original source ledgers remain unchanged.
