# Independent review of frozen FG6 inputs

**PASS. No blocking input or preparation-code error found.** This review did not import the preparer or fitting code, open a response/prediction table, read a range response, or fit any model. It independently reconstructed the source ledger, reference geography, food sets, resolution denominators and resource values from the fixed source inputs.

Reviewed preparer SHA256: `9413f57a8ea4c4c3ccc21c3667751f7771b7a7fcc805ef1c0968a42735f3c0cf`.

## Verified census and cohorts

| Arm | Cohort | Full design rows | Held rows | Food memberships | Species×fold support rows |
|---|---|---:|---:|---:|---:|
|munster6|Original3canopy+3understory|1,830|318|2,419|66|
|updated6|Original3canopy+3understory|1,830|318|2,428|66|
|expanded7|Original3canopy+4understory, adding S.tildae|2,135|371|2,581|77|
|Total||5,795|1,007|7,428|209|

All expected keys are present, without duplicate design, food-membership or support keys. The full updated source ledger contains1,299 rows; its row multiplicities match an independent reconstruction.

## Source and support checks

- Preserved all13 old Carollia source-concept holds and all5 original source-specific Piper repairs. Exactly BPI2408 and BPI2409 from BPR158 receive the new S.asperum3031520 rule. Every unrelated source row is unchanged.
- Reconstructed whole-reference geography from original records plus site metadata. All12 unsafe references and both classification references remain excluded. Every supporting reference is external to its held geographic group.
- Reconstructed all51 positive named Munster primary cells, including44 resolved and7 unresolved records. Original occurrence counts are metadata, not model weights. The combined ledger renders those integers as `N.0`; this harmless serialization difference was normalized only for the ledger-comparison check.
- Confirmed every original-name denominator independently, including90 relevant species×fold conditions where unresolved Munster P.gaudichaudianum must remain represented. Coverage differences are exactly0. All209 admitted species×fold combinations meet the unchanged integer rule `resolved_names*5 >= original_names*4` and at least3 accepted native taxa.
- Reconstructed native distributions from the original cache, the previous Piper addition, the10 resolved Munster taxa and the19 S.asperum rows. The final table matches the expected taxon-area set.

## Design checks

Resource values reconstructed from native area sets differ by at most **2.22e-16**. All CF13 and upper-half predictor values match the frozen environmental input exactly. The column `y` is the inherited CF geographic predictor, verified against that input; it is not a newly read bat response.

Opposing and same-guild means use the actual cohort sizes:3/3 in the six-species arms and3/4 in the seven-species arm. The background is the unique accepted-taxon union of the arm's cohort, not the union of all bat records in the source ledger. Every `own_native_taxa` and `background_native_taxa` count matches its corresponding set.

For `munster6` and `updated6`, all CF values and all four resource predictors when84 is held are **exactly identical to the saved FG5 input design**. The whole Munster reference and BPR158 are excluded in those folds. Expanded7 legitimately changes comparator/background pools when S.tildae is added; the same-six negative control must not be imposed on that enlarged-cohort design.

## No response leakage in the preparer

Static inspection confirms that the only explicit FG4/FG5 archived tables parsed are source support, external food sets, area predictors and the saved predictor-only design. Three archived Munster botanical/source tables are also parsed. The shared source loader is pinned to its previously reviewed allowlisted implementation. No range NPZ is parsed, no response or saved model-prediction table is opened, and no fitting module is imported.

All nine frozen file hashes and the preparer/source-loader hashes match the manifest. The source ledger retains some historical cached fields, including original `has_native_area` values; the actual admission and resource code correctly consults the current validated native-ID table. These historical flags should not be substituted for that table in downstream code.

This is a preparation/input audit. It does not certify any later response extraction, model fit, ecological interpretation or modern voucher identification. The source-author reassessment itself is documented in the separate plant-identity reviews and remains a distinct input layer from strict Munster-only intake.

Reproduce with `python fg6_work/input_independent_review/audit_frozen_inputs.py`. Machine-readable results and hashes are in `frozen_input_audit_receipt.json`.
