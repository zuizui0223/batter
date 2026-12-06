# Voice × vegetation: capture provenance and acoustic profile join

Date: 2026-12-06 JST. Base: `d2c5cd72950225e32e5fd27b936d37399b3d9524`.

## Current objective

Recover the exact 11-forest, 39-species capture model reported in the conversation;
preserve its inputs, implementation, outputs and permutation specification if found;
then attach existing acoustic observations to the already archived GEDI profiles.
This stage performs data recovery, a spatial join and a support audit. It does not
refit a successful capture analysis or search acoustic outcomes for a favourable
vegetation definition.

The conversation reports an aspect-ratio main effect of +0.84 and a peak-frequency
× upper-vegetation effect of −0.52. These are **reported values, not values verified
from executable model output in this stage**. The original model, transformations,
standardisation and definition of upper vegetation must be recovered before an
exact acoustic coefficient or prediction can be compared with them. Earlier
11-forest analyses in the repository use different species sets and estimands.

## Fixed data operations

1. Preserve every acoustic row in the pinned `field_inventory.csv`, including
   zeros and rows without trait, coordinate or profile support. Do not replace
   the already archived counts with a newly selected subset.
2. Use coordinates with a documented source and retain their grain: detector,
   station, study, park or regional proxy. Missing coordinates remain missing.
   A study/park coordinate is not the coordinate of every recorder in that study.
3. Use the original GEDI V95B ZIP, artifact `15686265288`, SHA256
   `c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3`.
   The NPZ member SHA256 is
   `1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77`.
   This is a previously selected forest-domain archive, not all global GEDI
   coverage. It contains 167,361 complete profiles at 12 km in EPSG:6933,
   sixteen contiguous 5 m bands from 0 to 80 m, for 2019-04-17–2023-03-16.
4. Transform the documented WGS84 point to EPSG:6933 using explicit longitude,
   latitude order. Join only its containing native cell. Do not fill from a
   nearby cell, infer absence from missing profile support, or silently extrapolate
   beyond GEDI's latitude domain. Preserve all sixteen PAVD values and counts.
   No new definition of "upper vegetation" is selected in this stage.
5. Attach reported peak frequency and reported aspect ratio from the pinned
   Conenna-derived capture table by exact species name. This table is a subset
   for an earlier tropical capture analysis and does not cover European species.
   Also attach the existing broader acoustic trait table (`functional_layer_manuscript/traits.csv`),
   keeping its peak frequency and physical wing measurements in separate columns.
   Report coverage separately for the two sources; do not coalesce or substitute
   them silently. Retain missing values. No taxonomic or trait imputation.

## Verification and outputs

Verify ZIP/member hashes, all required schemas, unique join keys, input counts,
and the count of output rows. Independently verify the coordinates, sixteen
profile values and minimum per-band support of the eleven previously saved capture
forest profiles. This is an input/geometry verification, not a model rerun.

Write a forest support table, complete site profiles, all acoustic rows with
explicit missingness and trait coverage, an input/output hash manifest and a
machine-readable decision. Exact grid lookup does not make a coarse coordinate
precise. Multiple species in one forest do not provide additional independent
forest-structure replicates.

## Interpretation fixed before outcome analysis

- Ground-only recordings (including the already joined Polesia data) address
  site-use/recorded activity and cannot reproduce an upper-versus-lower allocation
  response. They are not added to the height-resolved panel.
- An above-canopy detector samples a different environment from a detector
  within the canopy. Retain that distinction. Upper and lower detectors at
  different horizontal sites also confound height with site.
- A regional 12 km profile is a macroecological structural covariate, not measured
  foliage at a net or microphone. Mismatched observation dates remain explicit.
- Reproduction in recordings would test transfer across observation methods and
  species pools. It would not by itself separate biological use from acoustic
  detection: frequency × vegetation can affect recording range directly.
- A detection-adjusted ecological claim requires independent calibration or an
  identifiable observation model with suitable repeated effort, device and height
  information. Repeated observations alone do not automatically identify the
  same interaction in both the state and detection components.
- A claim that the effect occurs "only above" requires a direct upper-minus-lower
  coefficient contrast, including covariance; different separate p-values do
  not constitute that test.
- The reported sensitivity list has 11 + 8 + 2 = 21 specified cases. Retain the
  stated total of 24 as unresolved until the original case-level output identifies
  the additional three cases.
- Joint shuffling of wing, mass and call traits preserves their mutual correlation
  but may break their association with phylogeny and tests a different null from
  a conditional test of one interaction. Record the actual permutation unit,
  null, tail, number of draws, seed and failed fits before interpreting its p-value.

## Primary methodological sources

- GEDI source product: https://doi.org/10.3334/ORNLDAAC/2339
- Entling et al. (2025 online; 2026 issue), experimental habitat/frequency effects
  on recorder sound levels: https://doi.org/10.1111/aab.70042
- Adams et al. (2012), detector/frequency-dependent detection:
  https://doi.org/10.1111/j.2041-210X.2012.00244.x
- Gomes et al. (2020), Nouragues paired tower design and station coordinate:
  https://doi.org/10.7717/peerj.10591

## Completion boundary

Complete the join and its checks with currently available data. If the exact
capture model cannot be recovered, preserve the user-reported numbers with that
provenance and request the original analysis bundle once. Do not manufacture a
replacement implementation and describe it as the original frozen analysis.
