# DSEL5 independent primary review

**Status: PASS — primary setting only.** The independent reconstruction was completed from the four pinned source files before reading main outputs. The main implementation was never read or imported. No sensitivity or aligned smaller-extract benchmark was independently reimplemented.

## Frozen identity

- Protocol/config commit: `4a6de53f85f5d2f16568b05a0e74e71de1185491`.
- Protocol SHA256: `6dba29a9f71f643efb7a6865bbb00c70a876082274dbec22732b37ce4f34cf4e`.
- Config SHA256: `60e8b4ec812b5e15a25562f496816667cdef1f90ab136c2e759e91463d3b659a`.
- Independent code SHA256: `6d95961f955877757fe731cbe7ab0e7e3bf55d83bb6cb570bec7faf16e5da1e4`.
- Comparison code SHA256: `dc065453c8ccb6bc3e0cbf1556285bb86a33245513b3cc7484bac5ed5df398d5`.

All four input SHA256 values matched the frozen config; the full Swiss CSV also matched its provider MD5. Exact source hashes and environment versions are in `independent_primary_receipt.json`.

## Completed verification

| Check | Scope |
|---|---|
| Fixed known-family dictionary and support flags | 352 union keys: 335 Hartke keys and 110 Swiss metadata keys |
| Source membership and profiles | 185 retained EP; 20 complete colony-round vectors; all source EP eligibility flags |
| Source centroid and prediction construction | Four mean-square-root colony vectors; eight species/model prediction vectors; no premature colony-vector normalization |
| Source donor identity and weights | Eight species/model donor sets; 80 donor-context membership and weight rows |
| Target admission | All 284 original sample metadata records and the 75 retained primary pools |
| Target responses and single-specimen check | All 75 compositions and raw label counts; all four full vectors for TA31-03 |
| Target weights | Equal dates within colony, equal colonies within species, equal two species; total weight 1, each species 0.5 |
| Losses and reductions | 300 H2/TV scores; 28 colony, eight species, four species-balanced overall and four equal-colony descriptive means |
| Frozen interpretation gates | Both named primary H2 contrasts and their overall/species/colony consistency conditions |

All 23 comparison checks passed at absolute tolerance `1e-12`. The largest numerical difference was `5.551115123125783e-17`. The main score table was also independently reduced through dates → colonies → species and matched the primary summary.

## Verified primary outcome

The table below is the frozen species-balanced overall estimand. H2 and TV are losses; lower is better.

| Model | H2 | TV |
|---|---:|---:|
| MATCHED | 0.340378731 | 0.485506817 |
| POOL | 0.318617204 | 0.466060805 |
| SWAPPED | 0.368085480 | 0.537025569 |
| U | 0.873092880 | 0.978337351 |

| Target species | MATCHED H2 | POOL H2 | SWAPPED H2 |
|---|---:|---:|---:|
| Plecotus auritus | 0.410630831 | 0.318777697 | 0.296682601 |
| Plecotus austriacus | 0.270126631 | 0.318456710 | 0.439488360 |

MATCHED has worse overall H2 than POOL by 0.021761528 (a −6.829991% reduction with POOL as denominator). MATCHED has better overall H2 than SWAPPED by 0.027706749 (a 7.527259% reduction with SWAPPED as denominator). For BOTH contrasts only one of two species and two of seven colony means favor MATCHED. Consequently BOTH frozen broad descriptive transfer gates fail. The positive overall MATCHED–SWAPPED contrast cannot substitute for the failed species/colony consistency requirement.

This is a retrospective comparison across the German 2022 and Swiss 2015 studies, not a chronological forecast, species-identification accuracy, causal species effect, or evidence about measured local food availability. The fixed German profiles are transferred without target dietary training, but taxonomy metadata define a known closed output dictionary. Different primers, extraction/pooling units, regions and seasons remain part of the transfer problem.

## Scope and reproducibility

`independent_primary_review.py` contains the source-only reconstruction. `compare_main_outputs.py` contains the direct comparisons to the main primary outputs. Input/code/output hashes and all 23 checks are retained in `independent_primary_receipt.json` and `main_comparison_receipt.json`. CSV and compressed CSV records retain source and target memberships, profiles, predictions, scores and exact weights.

The earlier pre-score review and addendum remain historical snapshots. The final protocol supplies the authoritative dictionary spelling and model name POOL. The current completed state is this report and the PASS receipts. No further model, setting, threshold, taxonomy change or extra scientific endpoint was introduced by the independent review.
