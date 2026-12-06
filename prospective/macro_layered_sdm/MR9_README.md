# MR9 geographic component analysis

Completed 2026-12-06 JST. The bundled DECISION.md gives the result and its limits. This analysis separates changes in raw matched-pair resource distance into shared-pair resource context, relative mapped weights, and pair membership / food eligibility / common opportunity mass.

## Reproduce

Extract MR9_GEOGRAPHIC_COMPONENTS_BUNDLE.zip and enter its MR9 directory. The compact inputs contain the exact five pinned member files recovered from the verified MR8 archive, including the original MR4 contrasts. The provenance file identifies the parent archive and member hashes. No workflow artifact download is needed.

Python 3.12.16 with requirements.txt was used:

```bash
python code/mr9_geographic_components.py inputs outputs
python code/render_mr9_components.py outputs
```

The code checks input hashes before calculation. It does not fit earlier models or rerun their null tests.

## Files

| File | Contents |
|---|---|
| outputs/within_area_pair_components.csv | All 107 same-broad-group candidate area pairs, both metrics, support, exact components and weights |
| outputs/archived_cross_area_pair_components.csv | All 393 original MR4 cross-group candidate area pairs, both metrics, support and common-roster components |
| outputs/common_pair_detail.csv | Exact common-pair inputs and conditional weights for every evaluable comparison |
| outputs/unshared_pair_audit.csv | Why a matched pair is absent from the opposite endpoint's matched roster |
| outputs/component_summary.csv | Lineage/scope/metric/target absolute component summaries, coverage and cancellation |
| outputs/group_component_summary.csv | The same component summaries by broad group or group pair |
| outputs/result.json | Full numerical result, provenance, checks and limits |
| outputs/mr9_resource_components.png / .svg | Main four-panel figure; primary bars and fixed representativeness sensitivity markers |
| manifest.json | SHA256 and bytes for all bundle files except the manifest itself |

Context, weight and membership are exact accounting terms, not fitted causal effects. Their absolute magnitudes can cancel and do not constitute explained variance. Within-group component estimates retain the original mass of shared pairs. The cross-group supplement has its own archived MR4 window, reference exclusions and weights; it cannot attribute the full MR8 map difference.

Missing shared rosters stay undefined. Single-pair comparisons are flagged. Representative sensitivity requires at least 5 common pairs / 4 species and, for the within-group analysis, at least 50% of each endpoint's original matched weight. Unsupported sensitivity subsets remain unsupported. All source inference gates remain unchanged.

## Frozen provenance

Protocol commit ae57fb794c6ef99b0e4521bf546e2c0548595876; parent result commit 44a827e5812860c0a9e6d0fa8809dbb6e4ca4462. MR8 source bundle SHA256 b640b5a12d0ea309856faafa6a147dd6c4629ce0202edfa0c957e9e9363cc535.
