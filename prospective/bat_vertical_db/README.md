# BatVerticalDB intake v0.1 — 2026-12-12 JST

Development-only data integration, not prospective outcome holdout or a systematic-review closeout. Base a0c981a95adf7aaf7272d4e9f20ff3c67213c6aa, archive and ledger pinned in build.cjs. 427 branch names enumerated (pages 100/100/100/100/27); source-relevant branches and current ledger inspected, not all branch contents. VP3 already screened Hodgkison/Adams and Basham; avoid repeating that work. Pires absent from current inventory; all-branch campaign novelty unresolved. No main/atlas change.

## Files and reproducibility
- intake_counts.csv: original published table counts (Pires & Fabián 2013, Table 1 p125; Silva RC et al 2020 Table 1 p112), author/source credited, CC BY 4.0. Extracted from indexed PDF text. Visual screenshot attempts failed; no claim of independent double extraction. Captures are not individuals or true activity.
- intake_layers.csv: effort and height metadata; Catuaba upper effort unset on purpose; printed table 3456, prose 8640; actual layer boundaries uncertain. Both sources preserve original naming. Coordinates only approximate study locations.
- source_screen.csv: screening decisions, not a complete discovery census.
- build.cjs: deterministic integration, preserves missing cells, replaces only Catuaba in active generated view, keeps archive input unchanged. Existing labels are matching keys, not accepted taxonomy. No historical observation receives automatic primary/holdout status. JSONL output generated outside repository; do not publish it without rights/source review. Run from repository root (Node.js required). No fitting.
- BUILD_RECEIPT.json: actual execution of identical build function using connected JS and pinned source contents; standalone Node command not executed yet.

## Next gate
Re-read both original PDFs visually and resolve duplicate campaign histories; capture additional independent Old World and temperate landscapes, not more variants of the same Neotropical roster. Freeze new unseen sources for validation before extracting their outcomes. Check direct layer-specific efforts, native height definitions, species resolution, and forest/date identity. Separate capture vs acoustic channels; do not equate count with use. Until validated, no global macro or 3D SDM claim.
