# EXT14 — Ecological claim readout from archived trophic responses

2026-12-06 JST. **Completed post-outcome source-and-claim review. No new ecological hypothesis test or independent replication.**

## 1. Ecological decision

Remove the interpretation that established opposing plant- and invertebrate-feeding responses compensate to explain a null total-richness association. The archived component point estimates have opposing global signs, but their marginal intervals both contain zero, the point sign combination occurs in only three of six regional windows, and the vertebrate plus unknown-classification allocations account for most of the remaining total point coefficient. Joint component bootstrap draws were not archived. No derived or simultaneous interval is invented.

Retain the original exploratory conditional association between foliage structure and mean reported plant-diet score: 0.359452, original marginal 95% interval [0.019717, 0.629945], on 3,119 cells in four windows, with three positive regional point estimates and a negative estimate in East Asia. This is a distinct outcome and support from the full-roster allocation. Resource-supply and flight-space mechanisms remain unidentified by these measurements.

The governing [decision](../STAGE_B59_EXT14_ECOLOGICAL_TROPHIC_CLAIM_DECISION.md), [main question and evidence](../ECOLOGICAL_MAIN_QUESTION_AND_EVIDENCE_20261206.md), and [replacement Results text](ECOLOGICAL_RESULTS_REPLACEMENT.md) preserve these boundaries. The original failed B58B primary hypotheses and EXT12/13 adoption gates are unchanged.

## 2. Source and verification

The exact original successful B58E archive is retained at `sources/b58e_original.zip` (50,037 bytes; artifact 15970036152, run [47607681357](https://github.com/zuizui0223/batter/actions/runs/47607681357)). SHA256: `21239b35813c27bc69813f263398b0e9f650f85fe17e262db934feb6471e4465`. Its four members are `result.json`, `diet_only.json`, `plant_family_null.csv`, and `plant_genus_null.csv`. The CSVs are separate original permutation nulls, not component bootstrap draws.

The specification and reader code were fixed at commit `310c9858f818effd75e0d1064240042a986dd6eb` after source outcomes had been seen; this does not make the analysis prospective. The extraction ran once with exit code 0. It produced 35 full-roster association rows, 7 point-contrast rows, 20 conditional association rows and 6 support-status rows. Production checked 111 arithmetic relations. A separate implementation read the original ZIP directly and passed 1,018 checks, including exact equality of 383 copied numeric values. Maximum arithmetic error was `9.658940314238862e-15` against a `1e-12` tolerance. New fits, bootstraps, permutations and tests: zero.

The fixed source-text snapshot and byte-exact original source are distinguished in `source_text_provenance.json`. The original B58E source code is contextual evidence; EXT14 does not import or execute it. Absolute paths in execution receipts record the actual run location. Portable relative paths and hashes are supplied by this package and its release manifest.

## 3. Contents

| Material | Files |
|---|---|
| Exact source, availability and support | `sources/`, `b58e_saved_draw_audit.*`, `europe_source_sanity.*`, `source_text_provenance.json` |
| Original coefficients and point-only contrasts | `results/full_roster_associations.csv`, `results/conditional_plant_associations.csv`, `results/trophic_point_contrasts.csv`, `results/conditional_support.csv` |
| Machine-readable decisions and provenance | `results/result.json`, `results/source_receipts.json`, `results/output_manifest.json`, `claim_evidence_ledger.json`, `execution_receipt.json` |
| Independent and presentation checks | `protocol_review.json`, `code_review.json`, `independent_review.json`, `interpretation_review.json`, `presentation/visual_review.json`, `presentation/plot_metadata.json` |
| Reusable presentation and code | `ECOLOGICAL_RESULTS_REPLACEMENT.md`, `presentation/forest_trophic_evidence.png`, `.svg`, `readout_ecological_contrast.py`, `independent_reader.py`, `plot_ecological_associations.py` |

The Europe check reads source taxon profiles and mandatory coverage conditions. It does not reconstruct the complete original H2 roster, fit an environmental association or substitute a new support mask. The original Europe `STOP` and absent Australasia conditional record remain distinct.

## 4. Reuse without the original model pipeline

The existing CSVs, JSON and figure are sufficient to review the claim. To verify those CSVs against the archived JSON from a repository checkout, use the Python standard-library independent reader:

```bash
python prospective/macro_layered_sdm/ext14_ecological_trophic_claim/independent_reader.py \
  --archive prospective/macro_layered_sdm/ext14_ecological_trophic_claim/sources/b58e_original.zip \
  --outputs prospective/macro_layered_sdm/ext14_ecological_trophic_claim/results \
  --report /tmp/ext14_independent_review.json
```

The exact extraction command is recorded in `execution_receipt.json`. It reads the saved summaries only and rejects a nonempty output directory. The plotting script accepts `--results`, `--output`, and `--source-receipt`; it uses matplotlib, numpy and pandas, validates the source intervals and rejects clipped endpoints. Source hashes and exact plotted values are recorded in the presentation metadata. No command here reconstructs the missing joint component draws.

## 5. Completed scope and remaining scientific question

Completed: the archived evidence, its uncertainty limits, the manuscript claim and the ecological main question are aligned and saved. This is not another prediction-improvement stage. EXT12/13 remain supporting evidence about trait completion and prediction.

The unresolved scientific question is which independently measured contrast can distinguish food-resource geography from physical flight-space constraints and regional lineage composition. The current source proxies do not jointly observe local food availability, usable airspace and realized height use. Adding a more accurate prediction from the same proxies would not, by itself, identify those paths.
