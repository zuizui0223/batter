# BatVerticalDB v0.9 — explicit development cohorts and model design

Date: 2026-12-14 JST. Completed: corrected v0.8 readback, explicit inclusion/exclusion tables, common M0–M4 rows, validated 29-key phylogeny, and fixed retrospective fold manifests. **No ecological model fitted.** Next executable stage: prior predictive and computational validation of the count-model specification, followed by the declared developmental comparison. Ecological/operational promotion remains separately gated.

## Actual completed result

| Candidate set | Paired comparisons | Archive keys | Landscapes |
|---|---:|---:|---:|
| Capture, source/effort/count gates | 256 | 96 | 17 |
| Complete JDF traits + node ages | 120 | 29 | 15 |
| JDF + node ages + GEDI, same-panel >=2 keys | 99 | 29 | 9 |
| Diet alternative on its own common roster | 91 | 24 | 9 |
| Minimum 10 records, otherwise main rules | 67 | 26 | 9 |

One paired comparison is one archive taxon × campaign × condition lower/upper observation, not a species dyad. The 99-row cohort spans 20 genera, 10 campaigns and 11 panels; 15 keys occur in >=3 landscapes. All M0–M4 models use these identical rows. Madre Selva's three panels remain one held-out landscape.

Direct accepted-name spelling matches number **171**: 165 without additional candidates plus six with authorless historical candidate collisions. The old mutually exclusive `multiple_name_candidates` state must not erase a direct accepted-name match. New columns preserve both facts. No counts or traits were renamed, merged or imputed; historical concepts remain unverified.

The precomputed BM covariance has only 27 of the 29 required keys. The exact 20-draw node-age archive supplies all 29. Its reconstructed covariance differs from the pinned JDF matrix by at most 2.22e-16, with minimum eigenvalue 0.03085. The eight-column full fixed-effect design has rank eight, condition number 6.59, and maximum absolute pairwise trait correlation 0.804. This establishes numerical design support, not coefficient identifiability or biological effects.

## Retrospective fold support, not scores

| Holdout | Supported panel folds | Supported landscapes | Unsupported landscapes |
|---|---:|---:|---|
| Entire landscape | 11/11 | 9/9 | None |
| Landscape + all focal-panel species | 10/11 | 8/9 | Paracou |
| Landscape + all focal-panel genera | 9/11 | 7/9 | Amana, Paracou |

Training floors stay at five landscapes, eight taxon keys and five genera. Test panels need two keys. The builder reapplies the same-panel rule after training purges. All failed folds and train-only scaling are saved. Passing support floors is not a fitted or successful validation result.

## Reproduce

Obtain the input artifact identified by `input_manifest.json`, verify its member hashes, then run:

```bash
python prepare.py --input-dir /absolute/path/to/v08_members --out-dir /absolute/path/to/fresh_v09_output
```

Requirements: Python 3.12 and NumPy 2.2.6 in the workflow. The builder runs without network. Its source inputs are exactly pinned. The workflow downloads the existing corrected artifact from run 49095075621, checks all input hashes, and produces the design artifact. Upstream Actions retention is finite; the delivered bundle also retains those exact source bytes.

Original 23 database tables are checked for all-row equality, the source SQLite hash must remain unchanged, and derived SQLite integrity must be `ok`. New tables are prefixed `v09_`. Source rights, original admission flags, capture-event units, and acoustic-record units remain unchanged. Raw derivative tables are delivered as internal artifacts rather than copied into repository source.

See `MODEL_SPEC.md` for the count model, M0–M4 definitions, single GEDI descriptor/interaction, sensitivity policies, and remaining interpretive limits. First-capture sensitivities must use `lower_first_capture_count` and `upper_first_capture_count`; the original count fields intentionally retain source-reported capture events.
