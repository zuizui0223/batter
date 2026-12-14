# Compact DSEL6 outputs

These tables describe the fixed, saved DSEL5 predictions. They do not contain new fitted models. `COPY_MANIFEST.json` gives the exact source identities of copied compact outputs; the data archive's `results/` directory holds the complete context/category contributions and all execution logs.

`primary_family_table.tsv` keeps source and target arithmetic means distinct from the saved predictions. Loss means are computed context by context before averaging. `gain_budgets.tsv` forms positive and negative budgets from the already averaged category gains, before the display-only Other grouping. `display_top8_other.tsv` preserves both allocations and the separate signed remainders.

`validation_summary.json` summarizes the full main identity log and records its SHA256. The full `validation_receipt.json` is in the data archive. This main check covers all nine saved settings; the independently reconstructed and compared primary results are documented in `../review/`.

`plotting_receipt.json` records the final figure's inputs and output hashes. The figure is generated from saved display rows without re-ranking or refitting. Read `../DECISION.md` for the scientific interpretation and its limits.
