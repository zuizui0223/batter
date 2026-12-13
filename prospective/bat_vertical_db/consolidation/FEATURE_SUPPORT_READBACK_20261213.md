# v0.8 structural coverage readback — 2026-12-13 JST

Initial executable commit 556edb98db3f5a12d765d38731069f31229bb31d; run 49094893469, artifact 16667749071. ZIP independently downloaded; SHA256 ac6cba64375c16011d09f51ec4755cc494c48f89e7dc827c11cc06656c9c7546 matched, CRC passed, SQLite integrity_check ok. Original 1458 binary and 2960 native observations preserved, 3446 source-specific trait values, 34 forest-environment-source rows, independent_holdout 0. Independent connected JS exact-key count replay also reproduced 729 pairs, 208 matching keys, mass 134, AR 83, PF 94, diet 108, unflagged digits 61, JDF29 29. Archived phylogenetic cov 121 and node ages 126 matching keys. Coordinate references 21/28, canopy 13, GEDI 11; no local matched structure in these inputs.

## Effective support: landscape and repeated-taxon counts
Filter stored pair_join_coverage on method, known counts, count_total >= 5 or >= 10, nonempty taxon_key and positive reported/nominal effort ratio. Joint = JDF29 + archived node-age key; GEDI = previously linked coarse PAVD; counts are structural only, do not treat all rows as admitted. SQL/Python readback after download.

| Method | Minimum records | Roster | Pairs | Landscapes | Landscapes with >=5 keys | Keys in >=3 landscapes |
|---|---:|---|---:|---:|---:|---:|
| capture | 5 | base | 302 | 20 | 18 | 33 |
| capture | 5 | joint | 142 | 18 | 11 | 17 |
| capture | 5 | joint+GEDI | 112 | 11 | 8 | 16 |
| capture | 10 | joint+GEDI | 77 | 11 | 5 | 12 |
| acoustic | 5 | base | 78 | 9 | 8 | 12 |
| acoustic | 5 | joint | 15 | 3 | 1 | 4 |
| acoustic | 5 | joint+GEDI | 11 | 2 | 1 | 0 |
| acoustic | 10 | joint+GEDI | 9 | 2 | 1 | 0 |

Capture >=5 joint+GEDI keys by landscape: Amana17, BDFFP11, Caparu1, Madre_Selva11, Mocoa5, Paracou23, Paranapiacaba2, Pinkaiti8, RioDoce8, Rio_Itaya5, SaltoMorato4. Acoustic: Amana7, BDFFP4. Within-landscape sample size is pooled across conditions/campaigns; this does not guarantee a common roster or complete support in each panel. No exclusion threshold selected from outcomes, no model fit. Need explicit method-specific observation/effort gate, accepted-concept review, common-roster and independent-campaign support before analysis. Coarse forest PAVD is not measured net microhabitat.

Initial MDD accepted table checksum passed; synonym CSV downloaded checksum passed but first implementation did not parse real headers. Initial 171 exact names, 32 unmatched, 5 qualified is preliminary. Patch 7523da522bebc72594ce444d970f3843fc6a3f25 uses actual v2.5 columns; no automated synonym merging. This note records initial verified output only; final rerun receipt must be checked separately. Main and operational SDM unchanged.
