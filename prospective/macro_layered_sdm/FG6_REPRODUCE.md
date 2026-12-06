# Reproduce the completed FG6 extension

The result is complete. Start with `deliverables/FG6_RESULT_JA.md`, `FG6_primary_comparison.csv` and the two figures. The primary seven-species understory panel passes the fixed within-guild descriptive consistency rule; canopy and the between-guild direction rule do not. The strict new-study-only six-species control already passes within-understory consistency. Do not describe this as a calibrated significance test or independent confirmation.

## 1. Saved and immutable evidence

- Protocol commit: `e1ffed29c0fbe21ce1c5d96bb1d7e156a9894dd9`.
- Executed code commit: `02b065f3d423ca3620bb484e2acc0bdd521aae73`.
- Executed code SHA256: `6a21c786060df6fb81d8377510001c6e2f06cdc101c939c0fab41216782e835c`.
- Frozen input ZIP SHA256: `f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e`.
- Successful CI run: https://github.com/zuizui0223/batter/actions/runs/47653853108 . Artifact15989656818, archived as `inputs/fg6_verified.zip`.
- CI artifact SHA256: `1c8d46c2fdffd7225d1de09b1e1930833a1c91de181a14e427fa3e0215af4147`.

The protocol and input archive were committed before new ecological execution. Code was committed before the full run. `protocol_freeze_receipt.json`, `FG6_EXECUTION_RECEIPT.json`, `FG6_CI_REPRODUCIBILITY.json` and the independent reviews record the checks. Twenty-two nonmanifest outputs are byte-identical between local NumPy2.3.5 and CI NumPy2.2.6; manifests differ in runtime metadata. No FG4/FG5 model was refitted.

The portable bundle contains `fg6_work/` plus the minimal sibling paths used by the independent source-input audit. All source data required by the main frozen-input builder and scorer are included. Original manual source-reading and roster audit code is retained as historical provenance; some of those earlier scripts refer to the larger FG3/FG4 research workspace. Their completed evidence tables and receipts are included here.

## 2. Reproduce the analysis from the frozen matrix

From the bundle's `fg6_work/` directory, Python3.12 with NumPy2.2.6, pandas2.2.3 and SciPy1.17.0 reproduces CI. Matplotlib is needed only for figures. Use one BLAS thread, as in the recorded execution.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python fg6_resource_extension.py inputs replay_fg6
```

This validates the exact protocol/helper/archive hashes, retains saved FG5 fits when the full design and response match, and fits only changed/new FG6 cases. Expected counts:5,795 input rows,1,007 held prediction rows,1,463 logical evaluations;1,067 new fits,342 FG5 reuse evaluations,54 FG6 reuse evaluations. Historical FG5 BFGS coefficients were not archived; their saved numerical certificates are preserved. Every new fit includes both Newton and BFGS coefficient sets.

For a source/design-only check that does not decode S. tildae responses or fit models:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python fg6_resource_extension.py inputs replay_input_audit --audit-only
```

The full analysis does not call the previous FG4/FG5 prepare/score routines. Existing protocol constants inside those unchanged helper files describe their historical analyses; the FG6 scorer checks their exact code hashes and imports only the frozen solver/definitions.

## 3. Reconstruct the source-only input and review saved outputs

The source-only builder reads original food/site/native-name tables and the old environmental matrix, without reading bat responses or ecological scores:

```bash
python fg6_prepare_inputs.py inputs replay_frozen_inputs
```

Compare the resulting manifest member hashes with `frozen_inputs/manifest.json`. The builder also checks separately reconstructed food sets, reference support and resource matrices in `food_audit/`. These comparisons do not choose ecological results.

The independent score and coefficient auditors do not import the main scorer or refit models:

```bash
python score_review/verify_fg6_scores.py --results-ready --root . --fg5-zip inputs/fg5.zip
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python numerical_review/verify_fg6_numerics.py --fits-complete --root . --out replay_numerical_review
```

They read the archived `fg6_results/` outputs. The scoring reviewer recreates its own files under `score_review/`; keep the bundle archive as the immutable original. The independent source-input audit expects the minimal sibling FG3/FG4/FG5 paths supplied by this bundle:

```bash
python input_independent_review/audit_frozen_inputs.py
```

## 4. Output map and interpretation

| Location | Content |
|---|---|
| `deliverables/` | Japanese result report,20 primary guild/frame/arm rows,120 MSE contrast rows,fold gains,14 species summaries,decomposition,PNG/SVG figures |
| `fg6_results/` | All saved responses,held predictions,eta,model diagnostics,both new coefficient sets,all-arm MSE/CE losses,result and hashed manifest |
| `frozen_inputs/` and `fg6_frozen_inputs.zip` |5,795 full design rows,whole-reference food sets,support denominators,native table,updated ledger |
| `food_audit/`, `roster_audit/`, `design_audit/` | Primary-source,identity,cohort and fixed-arm evidence |
| `input_independent_review/`, `scorer_static_review/` | Independent input reconstruction,static code and narrative reviews |
| `score_review/`, `numerical_review/` | Independent saved-output scoring and coefficient/cache reconstruction |
| `inputs/` | Exact pinned historical artifacts and successful FG6 CI archive |

The primary contrast is opposing-model MSE minus own-model MSE. Relative gain uses the opposing-model MSE as denominator. Four-term decomposition uses absolute gains only. Expanded7 common-six results keep seven-species resource pools. Equal weights are area→species→held-region means. Leave-one-region ranges are not confidence intervals.

BFGS termination flags remain false/status2/precision-loss, including all new fits. All actual-gradient and independent-agreement gates pass; flags are not relabeled as optimizer success. The independent auditor reconstructed all1,463 primary coefficients and all1,121 available reference evaluations, including every new fit. Missing historical reference coefficients remain an explicit limitation.

The source-scoped S. asperum reassessment is an assignment of two existing observations under a historical authored operational unit; it is not a modern voucher redetermination or new feeding observation. S. grandiflorum and P. gaudichaudianum holds remain. No new model search, alternative height threshold, label permutation, penalty tuning or roster selection is part of this completed stage.
