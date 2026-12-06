# B60F — Consolidated resource-prediction results and continuation boundary

Prepared 2026-12-06 (Asia/Tokyo), after every B60C/D/E outcome is known. This is a **visualization and evidence-accounting specification**, not a preregistration of a new ecological test. Incoming decision commit `4e530024d5cf8acbee2bdcdaf296ae06e517f4cf`; repository `zuizui0223/batter`, branch `prospective/macro-foliage-richness-20261206`.

## 1. One deliverable and its purpose

Make the completed B60C–E sequence reviewable as one result package: original regional aggregation, the fixed conditional food comparison, and exact attribution of that already-known composition error difference. Preserve the adverse outcomes and the data-support boundary in the same figure and tables as the favorable outcomes.

These stages reuse the same B58H held-group forecasts. They are not three independent replications. No new model, forecast, endpoint, taxon/area selection, significance test, random draw or confidence interval is added. Existing descriptive one-group-deletion ranges remain sensitivity summaries. Closing this package does not adopt any regional or 3D FD model.

## 2. Immutable completed inputs

Check archive size, SHA-256, ZIP CRC and unique member basenames before use. Verify every entry in each prior output manifest.

| Stage | Actions artifact | Bytes | ZIP SHA-256 | Result SHA-256 |
|---|---:|---:|---|---|
| B60C | 15986602221 | 124417 | 6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223 | cddd7513004cdee9b64c8a7905b61cb522346065645e75cdd84e80956fb7fd6f |
| B60D | 15986724165 | 208148 | 4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8 | 4e9c0a0e8bf8679e02f2490d761b228382f298e429a272a49f9c10d15d49c17b |
| B60E | 15987612986 | 102586 | ce7446378a3f04bd02b79fa935dd31b8648c6bbb2f65c9e4f829bc7b796cb8f4 | 024ac95bcf2f7b4a6db0769bdf4fd519fe1dcc28170a8d9ee236727768a69824 |

There are 17, 20 and 18 prior manifest entries, respectively. Saved JSON summaries and per-group CSVs supply the values; no fitting or raw prediction rescoring is needed. The source lineage and individual source hashes must travel with the outputs.

## 3. Fixed content

1. **Full four-model error matrix.** CF retains the original environmental/forest predictors, including foliage entropy; B adds the original shared documented-food union fraction; R adds the focal species' strict documented-food fraction; BR adds both. The shared union includes focal-species food and is not all regional flora. Its original fold-specific 14-species definition is retained. No new model ranking is used to choose a model.
2. **Exactly the three saved contrasts.** B60C CF→R is provenance/context. B60D B→BR is the focal conditional addition; B→R is the diagnostic replacement. Keep their labels separate for all three endpoints: mapped-mass squared error, fixed12 squared Hellinger error, and fixed8 regional wing-Q squared error. Save original gains, relative reductions, eligible area/group counts, positive-group counts and deletion ranges.
3. **The exact B60E composition attribution.** Preserve total, genus-proportion, within-genus subtotal, conditional-profile, overlap-weight and support-transition terms. Only genus-proportion, conditional-profile, overlap-weight and support-transition terms are additive peers. Retain all six genera in data, including the zero within terms of the two singleton genera. Do not describe the 72.0428% signed net-gain share as an additional accuracy improvement or explained ecological variance.
4. **Support and limitations.** Mapped mass uses 58 areas/11 groups. Normalized composition and wing Q use 27 observed-nonempty areas/six groups, with 12 and eight measured-wing species respectively. All 31 mapped-empty areas remain visible in the support census. All genus contributions retain the full 27-area/six-group denominator. Broad transfer remains `SUPPORT_STOP`, six informative groups below the unchanged minimum of eight.

The static figure uses independent absolute error axes for the three endpoints, followed by the four additive composition components and signed conditional-profile contributions of the four multispecies genera. Show the zero line for signed gains, all adverse genus contributions, original support, and the conditional positive-group counts. Explicitly preserve that B and BR have larger wing-Q errors than CF. Cross-endpoint error scales or percentages are not comparable measures of ecological importance. No decorative uncertainty bars or inferred heights.

## 4. Cross-stage and presentation validation

Recompute only summaries of the saved group tables: equal-group errors/gains, positive-group counts, one-group-deletion ranges and the existing additive identities. Confirm C/D common CF and R values, D/E focal composition totals and group values, and consistent rosters/support. Numerical equality tolerance is 1e-11; computational sign handling stays identical to the original stage. Undefined group endpoints remain undefined and are not converted to zero. Validate row cardinality and distinct stage/contrast keys; duplicated input information is not new replication.

Provide a separate verifier using standard-library parsing and scalar sums without importing the synthesis code. It checks source hashes, the complete numerical tables, figure-data values/labels, support and machine-readable claim flags. Inspect a rendered figure to ensure readable labels and no clipping. Existing C/D/E independent audits remain separate; do not add their comparison counts to claim new independent observations.

## 5. Outputs and continuation conditions

Save the executable synthesis, static SVG/PNG/PDF, exact model/contrast/component/genus/group/support tables, figure data, source receipts, cross-stage checks, output manifest and machine-readable result. Save a separate independent verifier/audit and a concise decision with a claim ledger. Record `new_models_fit=false`, `new_endpoint_scores=false`, `new_hypothesis_tests=false`, `independent_ecological_replications_added=0`, and the unchanged support stop. All work stays on the existing work branch.

After this synthesis, no further subdivision or saved-model-column search on these same rows is required. A distinct follow-up first needs a support-only inventory of genuinely unused geography, traceable interaction references and measured traits, with dependence and taxonomic coverage checked before outcome scoring. Eight informative groups is a minimum necessary support criterion for the existing broad transfer claim, not sufficient proof of independent validation. The present fixed roster has positive observed mass in only groups 79/80/82/83/84/85; the other five existing groups are mapped-empty. Feasibility of extending this roster to additional informative groups is unknown. A changed roster or target population requires a separately defined study, not a retroactive relaxation of C–E.

Resource-identity inference additionally needs a suitable independently supported identity-control design; the descriptive B60E attribution does not overturn B58H's unsupported strict identity null. A vertical mechanism or calibrated 3D SDM additionally needs matched measured bat height or comparable stratum observations with known effort/detection and vegetation context. Neither additional accounting nor range-weighted regional composition supplies those missing measurements.
