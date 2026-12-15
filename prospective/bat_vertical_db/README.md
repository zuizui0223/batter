# BatVerticalDB

## Latest completed analysis: v16 — 2026-12-15 JST

[Japanese results](consolidation/v16/readback/RESULTS_JA.md) · [Current state](consolidation/v16/STATE_ja.md) · [Method contract](consolidation/v16/CONTRACT.json) · [Independent numerical verification](consolidation/v16/readback/numerical_readback.json) · [Reproduction](consolidation/v16/README_REPRODUCE_JA.md)

Fixed v15 predictions were used to diagnose transfer support without refitting. In the primary forest-and-genus holdout (73 capture pairs, 19 taxon keys, 11 forests), mean distance to training traits was negatively associated with the all-trait gain beyond diet: Spearman rho = -0.360, -0.360 and -0.232 across the three effort assumptions. Every single-forest deletion retained the negative direction; these ranges are sensitivity analyses, not confidence intervals. Coordinate-wise range containment accounted for 43.90% of evaluation weight and 81.94% of net log-score gain under nominal effort. Range-exceeding rows also had positive mean gain.

All taxa and both beneficial and adverse contributions are retained. The two taxa with the largest combined weight (35.14%) contributed negatively to log-score gain, while improving MAE. Interval diagnostics show that improved point prediction does not establish uniformly improved predictive distributions; 90% and 95% interval rankings differ and intervals remain broad. A separate standard-library implementation passed 406,739 checks, with maximum absolute discrepancy 1.78e-15 and no raw-rank disagreement in 1,140 comparisons. Two documented verifier source-format corrections left all ten diagnostic CSV files byte-identical. The ecological observations remain previously exposed development data: no new independent holdout, causal mechanism or detection-corrected 3D-use claim is made.

## Previous completed analysis: v15 — 2026-12-15 JST

[Japanese results](consolidation/v15/readback/RESULTS_JA.md) · [Current state](consolidation/v15/STATE_ja.md) · [Frozen design](consolidation/v15/DESIGN_ja.md) · [Independent numerical readback](consolidation/v15/readback/numerical_readback.json)

The fixed 109 capture pairs were used to compare wing morphology/size (four predictors) and peak frequency (one predictor), conditional on plant diet and a common hierarchy. All 216 new fits passed diagnostics; separate posterior replay verified all predictions and paired comparisons. Under forest-and-genus holdout, neither conditional block increment had a descriptive log-score interval excluding zero in any effort scenario. Adding the wing/size block to diet reduced MAE by 4.80–4.98 percentage points, a secondary-endpoint result. The previously verified all-five-trait gain remains a frozen reference. These are retrospective predictions of recorded layer-specific capture allocation, with no new independent ecological holdout or detection-corrected occupancy claim.

## Intake v0.1 — 2026-12-12 JST

Development-only data integration, not prospective outcome holdout or a systematic-review closeout. Base a0c981a95adf7aaf7272d4e9f20ff3c67213c6aa, archive and ledger pinned in build.cjs. 427 branch names enumerated (pages 100/100/100/100/27); source-relevant branches and current ledger inspected, not all branch contents. VP3 already screened Hodgkison/Adams and Basham; avoid repeating that work. Pires absent from current inventory; all-branch campaign novelty unresolved. No main/atlas change.

## Files and reproducibility
- intake_counts.csv: original published table counts (Pires & Fabián 2013, Table 1 p125; Silva RC et al 2020 Table 1 p112), author/source credited, CC BY 4.0. Extracted from indexed PDF text. Visual screenshot attempts failed; no claim of independent double extraction. Captures are not individuals or true activity.
- intake_layers.csv: effort and height metadata; Catuaba upper effort unset on purpose; printed table 3456, prose 8640; actual layer boundaries uncertain. Both sources preserve original naming. Coordinates only approximate study locations.
- source_screen.csv: screening decisions, not a complete discovery census.
- build.cjs: deterministic integration, preserves missing cells, replaces only Catuaba in active generated view, keeps archive input unchanged. Existing labels are matching keys, not accepted taxonomy. No historical observation receives automatic primary/holdout status. JSONL output generated outside repository; do not publish it without rights/source review. Run from repository root (Node.js required). No fitting.
- BUILD_RECEIPT.json: actual execution of identical build function using connected JS and pinned source contents; standalone Node command not executed yet.

## Next gate
Re-read both original PDFs visually and resolve duplicate campaign histories; capture additional independent Old World and temperate landscapes, not more variants of the same Neotropical roster. Freeze new unseen sources for validation before extracting their outcomes. Check direct layer-specific efforts, native height definitions, species resolution, and forest/date identity. Separate capture vs acoustic channels; do not equate count with use. Until validated, no global macro or 3D SDM claim.
