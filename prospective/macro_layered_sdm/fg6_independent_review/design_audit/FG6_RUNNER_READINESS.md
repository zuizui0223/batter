# FG6 runner handoff

2026-12-06 JST. Implementation complete, pending root's protocol/input pin substitution and independent static review. **The scorer has not been imported or executed. No new species response was read and no ecological model was fitted by this implementation task.** Validation so far is Python AST syntax and source-level review only.

File: `fg6_work/fg6_resource_extension.py`.

Pre-pin source SHA256: `bc29a2d2ad1f8fce879fff8f9a0aaff1d9547f4a95c07fe2547bb48556c7b1b9` (38,238 bytes). Root must recompute the hash after filling pins; this hash does not identify the eventual executed version.

## Fill before any execution

- `PROTOCOL_COMMIT`: committed FG6 protocol SHA.
- `PROTOCOL_SHA`: SHA256 of `FG6_RESOURCE_EXTENSION_PROTOCOL.md`.
- `FROZEN_INPUT_SHA`: SHA256 of `fg6_frozen_inputs.zip`, containing `design.csv`.

Place unchanged `fg5_bounded_response.py`, `fg4_expanded_guild_macro.py` and `fg5_independent_solver.py` beside the runner. Their exact source pins are enforced. The frozen FG5 helper is imported only inside the full scoring path, and neither its `prepare` nor its `score` is called.

Invocation is `python fg6_resource_extension.py ROOT_INPUT_DIR OUT_DIR [--audit-only]`. The input directory contains `fg4.zip`, `fg5.zip`, `b54.zip`, and `b58f.zip`, all checked against the supplied immutable SHA256 and CRC. Protocol and frozen-design gates precede the new response decode. Audit-only validates the source-only matrix and writes its receipt without decoding S. tildae.

## Implemented design and response gates

- Three fitted arms: `munster6`, `updated6`, `expanded7`; baseline name is `baseline6`; derived subset name is `expanded7_common6`.
- Exactly5,795 source-only rows:1,830 +1,830 +2,135. Exactly1,007 new-arm held rows:318 +318 +371.
- Frozen schema includes `background_native_taxa`. Counts must be finite integers, background union size must be at least each species' own set size, and each arm/fold has one union size. The legacy FG5 design is explicitly permitted to omit that metadata column.
- Exact saved FG5 environmental values, role labels and parent counts are checked across all three arms. Guild labels, species, geographic frames, folds and support rectangles are asserted.
- Old six-species responses are read from the original FG4 CSV with the same default parser used by FG5. This preserves the actual prior fitted response doubles. New input/design/prediction CSVs use `float_precision='round_trip'`.
- The new response decode uses only the S. tildae row of the pinned B54 packed cache and the exact B58F parent-to-area membership. It saves the full63×7 response table. No old species' B54 response is decoded or refitted.

## Exact reuse and numerical verification

The old FG5 cache contains462 model fits keyed by frame, held group, species and model. Its input signature includes the ordered area/role keys, predictor column identities, full numeric matrix, response values, penalty, standardization convention and frozen helper versions. Cache reuse requires exact numerical equality; no tolerance or rounding is used to decide whether a model can be reused. Signed zeros alone are canonicalized in the hash consistently with numeric equality.

For every reused fit, training means/SDs and kept columns must agree exactly. Saved Newton coefficients are used to recompute the objective, gradient, held eta and probability. The stricter final Newton gradient gate is retained. Reported reused probabilities/etas are the original cached values, not newly rounded replacements. The cache also reuses identical fits across FG6 arms.

Changed inputs use the unchanged FG5 Newton implementation and independent BFGS helper, preserving all gradient/objective/prediction/coefficient agreement gates. Both solvers' coefficients and scaling arrays are saved for new fits. Historical FG5 reference coefficients were not archived; their absence remains explicit rather than being fabricated. All original reference termination flags and messages are retained, including precision-loss flags.

There must be1,463 logical model evaluations:462 +462 +539. Each has an origin (`new_fit`, `reused_fg5`, or `reused_fg6`) and source arm/fit/fingerprint. The physical new-fit count is measured from those origins. Failures record their arm/frame/species/model and input fingerprint in `fit_failure.json`; there is no automatic fallback, threshold change or selective deletion.

## Scoring and saved files

- `held_predictions.csv`:1,007 rows, all seven probabilities and eta values.
- `fit_diagnostics.csv` and `fitted_parameters.json`:1,463 logical evaluations, complete reuse provenance and available coefficients.
- `baseline_fg5_predictions.csv`: original FG5 prediction bytes.
- `expanded7_common6_predictions.csv`: the original six species' subset of the seven-species fits and pools.
- Five per-arm species-fold MSE tables and five fractional-cross-entropy tables. Four arms/subsets have66 rows each; expanded7 has77.
- `result.json`: all six fixed contrasts, species-equal/guild/fold summaries, within-guild and separately directed between-guild consistency flags, baseline replay errors and numerical certificates.
- `sequential_gain_decomposition.csv`: absolute gain changes along baseline6→munster6→updated6→expanded7_common6→expanded7, with telescoping identity checks.
- `sequential_underlying_mse_changes.csv`: both own/opposing MSE changes supporting each contrast change.
- `species_area_mapped_fraction.csv`, copied environmental and frozen-design tables, input receipt and source/output manifest.

The baseline's complete MSE and cross-entropy summaries must reproduce the saved FG5 result within1e-12 without refitting. The expanded guild aggregation supports three canopy and four understory species; it does not inherit FG5's hard-coded three-species or66-score assertions. All old and new arms retain the same descriptive consistency rule, with expanded7 fixed as the primary arm. Percentage improvements are not telescopically decomposed.
