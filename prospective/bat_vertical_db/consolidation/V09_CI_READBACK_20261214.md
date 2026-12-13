# v0.9 verified execution — 2026-12-14 JST

Completed: explicit development cohorts, model specification, exact taxonomy spelling flags, verified 29-key phylogenetic covariance, common M0–M4 design and retrospective fold manifests.

- Executable commit: [07fbc9046fb986ecc427309b8c302aaeeb31d9a7](https://github.com/zuizui0223/batter/commit/07fbc9046fb986ecc427309b8c302aaeeb31d9a7).
- [Actions run 49179304310](https://github.com/zuizui0223/batter/actions/runs/49179304310), job 151288111546: all steps succeeded. CI summary exactly equals the local executed summary.
- Output artifact 16703611786, 1,036,550 bytes. GitHub-reported SHA256 dd13b23f5834f161d3ab9d598ca4a55b962f697708c710339d3639242c7b03db (not separately re-downloaded).
- Locally verified delivered bundle: BatVerticalDB_v09_design_20261214.zip, 1,455,614 bytes, SHA256 f3e6c9ed98633101ed16465c779a69f69f7808b0b881ce12d01b842dc8de6f18; ZIP CRC passed. Includes exact v08 input members, derived outputs, Japanese readme and execution receipt.

## Concrete state

Core capture comparison: 99 paired lower/upper observations, 29 archive keys, 20 genera, nine landscapes, ten campaigns and eleven panels. Fifteen keys recur in at least three landscapes. Diet alternative: 91 pairs, 24 keys, nine landscapes. Minimum-ten-record sensitivity: 67 pairs, 26 keys, nine landscapes. Direct accepted-spelling matches: 171, with historical candidate collisions retained separately. No rekeying.

Original 23 tables compare equal at every row; original 1,458 binary and 2,960 native cells retained. Source SQLite hash unchanged; derived SQLite integrity ok. Full fixed-effect design rank 8/8, condition number 6.59. Exact node-age-derived 29-key covariance matches archived JDF kernel within 2.22e-16.

Nine landscapes have supported leave-landscape folds. Eight have supported whole-panel species purges (Paracou fails). Seven have supported whole-panel genus purges (Amana and Paracou fail). Five-training-landscape/eight-key/five-genus floors remain unchanged. These are support counts, not prediction scores.

No model fitted; zero new independent holdouts. Next main objective: prior predictive and computational checks for the declared beta-binomial hierarchy, then the frozen developmental M0–M4 comparison. Coarse GEDI and source/taxonomic limits still constrain ecological and operational interpretation.

See [v0.9 README](v09/README.md) and [model specification](v09/MODEL_SPEC.md).
