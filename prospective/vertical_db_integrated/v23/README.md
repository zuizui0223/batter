# v23: multi-forest source-native intake (2026-12-23)

Base v22, Tier A 31; target 50 remains unmet (19 independent landscapes missing).
Source retrieval CI run 51258235733, artifact 17631298051. Actual PDF and DwC bytes audited; no new Tier A promotion.

* Guadeloupe: Table 9 p132 gives 9 sites × 11 taxon labels × 2 layers (198 binary detection cells). Preserve Artibeus sp. and possible/probable Eptesicus. Not counts; appendix activity pie diagrams lack exact underlying values. Row-level richness and taxon-level site union totals agree. Two printed marginal totals disagree with visible cell marks: upper Artibeus 7 vs 6, lower Myotis 5 vs 6. Main text p133 corroborates the row assignments (four upper-only Artibeus, three upper-only Myotis). Both printed and reconstructed marginal values preserved. Not an abundance validation endpoint.
* Philippines: downloaded original DwC archive, 190 source rows; all 190 exact occurrence IDs already in v12. Preserve original attributes, do not add to normalized occurrence count. No vertical layer column; terrain altitude is not net height.
* Apennines: existing 680 native two-layer acoustic-count cells, 20 nested plots, 18 meet exploratory >=5 detected taxa and both layers positive. No actual per-layer recording effort or detector height in native table. Not additional independent forests.
* Cévennes: 42 stands in 21 paired blocks across 3 massifs; source workbook retrieval failed. Differential detector models by layer. BDFFP: public Dryad metadata recovered, actual raw matrix still pending, 164 recording points nested in two sites in existing Amazon landscape.
* All v22 tables are retained; six new tables are appended. Site panels and Tier A landscapes are deliberately distinct.

Run `python build_v23.py BASE_V22.sqlite OUTPUT.sqlite RAW_DIR` with the source audit artifact extracted into RAW_DIR. Integrity check and exact source hashes are enforced. Result JSON records counts; no positive-only source selection.
