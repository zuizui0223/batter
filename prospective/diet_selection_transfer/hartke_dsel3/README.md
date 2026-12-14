# Reproduce DSEL3

This directory contains the frozen protocol, exact executed analysis, compact results, and independent review code. The complete source and prediction tables are distributed in `batter_dsel3_plecotus_temporal_20261214.zip`; the archive keeps research inputs/results and links to this repository for code.

Read [DECISION.md](DECISION.md) for results and [STATE.md](STATE.md) for continuation. [PROTOCOL.md](PROTOCOL.md) and [config.json](config.json) were committed before scores in `6485af0fb5e4190126170d02c3a152dee4b4dade` and remain unchanged. The analysis script's executed SHA256 is `384d69308eb0256b8578b246a2e2563f5dbd43b71d021c7f19c8fab76ae92cf7`.

## Analysis

From the repository root, replace `DELIVERY` and `NEW_OUTPUT` below with directories. Use a new output directory to preserve the distributed results. Required libraries are Python3, numpy and pandas; exact executed versions and input hashes are in the delivered `results/environment.json` and `results/result.json`.

```bash
python prospective/diet_selection_transfer/hartke_dsel3/analyze_hartke.py \
  --source DELIVERY/source \
  --output NEW_OUTPUT
```

The source directory must contain `taxonomy_crosswalk.tsv` and `extracted/guano_MT_comm_matrix.csv`, `extracted/community_matrix_metadata.csv`. These are supplied with the exact validated hashes. All settings run from the frozen config; the default protocol and config are read next to the script. The source is a processed binary taxon-detection matrix. Raw sequencing is not reprocessed.

## Reports and independent reconstruction

`report_and_plot.py` reads saved scores and plots; it never refits models. Its command-line options are available with `--help`. The independently executed review scripts and post-score descriptive script preserve their exact workspace paths, recorded as constants in their headers. To replay them elsewhere, relocate those input/output constants to the supplied data and cloned repository; do not change statistical definitions. Exact original code hashes and executed environments are recorded in the delivered review receipts.

Review status: PASS, with exact agreement of all reconstructed prediction and resource vectors. The report scripts also recomputed equal-colony summaries directly from saved context losses. These checks concern implementation and joins, not additional ecological replication.

Source: Hartke et al. (2026), DOI10.1002/ece3.73509; Zenodo10.5281/zenodo.17831245, CC-BY4.0. Published and deposited taxon counts differ and are not silently reconciled; see DECISION.md.
