# Integrated DB v11: taxonomy and survey time series bulk extension

2026-12-21. v10 canonical workflow 50746529535 passed. v11 is append-only; v9's 50 landscapes / 31 Tier A forests and all v10 tables remain unchanged. No new height-stratified paired forest is claimed.

## Bulk sources
- BioTIME 2.0 (doi:10.1111/geb.70003): seven bat-specific studies from full 2025 metadata search, 16,266 downloaded raw rows. Original abundance and biomass units, sample identifiers and coordinates retained. Metadata 515 reports 1,585 rows, endpoint delivers 990; retained but held out. Honduras 675 and 834 overlap on 2,518 unique species/date/location cells; 675 held out, 834 only candidate representation, not independent verified replication. Candidate frame 12,744 rows in five studies; prior exposure and overlap with v9/Atlantic not yet excluded. No pooled abundance across units. Study licenses retained, contact fields dropped. ODbL sources retain attribution/share-alike requirements; separate source tables.
- BatMapPH, Tanalgo & Dela Cruz 2026, doi:10.15468/x8vxpr, version 1.593, CC0: 1,739 records, 74 literal species labels, no duplicated GBIF record key with v10 SEABCRU. Literature and field records not necessarily independent of previous sources; occurrence not abundance.
- MDD 2.0 (mammaldiversity/MDDv2_ms): 1,485 accepted species incl. 9 extinct, 6,688 nomenclature records, and 9,375 extant species × country/territory label pairs (352 source labels; not sovereign-country count). Country range lists are not site presence/absence.
- PHYLACINE 1.2 (doi:10.1002/ecy.2443): 1,162 bat trait records; mass, diet, life habit, endemism and method/source fields retained. Includes estimates and shared sources; not independent evidence of guild or height.

## Taxonomy
Bulk data now have 1,409 distinct literal name keys; 1,184 distinct accepted MDD species exact matched. 184 historical names have a unique candidate but are NOT automatically merged; current v9 alerts block matches. 304/334 v9 concept rows exactly matched to MDD with alerts excluded, 287 have at least one joined bulk source. Exact text matches do not resolve taxonomic concept differences. No unavailable guild assigned from diet or phylogeny.

All snapshot contents checksum-verified. MDD and PHYLACINE downloaded from fixed GitHub commits with SHA256 verification. BioTIME and BatMapPH local snapshots preserved. PREDICTS NHM API 403; not included. Local reduced fixture verification passed 165 old tables and 10 views; canonical replay required to release full database.

Run: bash prospective/vertical_db_integrated/v11/replay_v11.sh REPO WORKDIR
