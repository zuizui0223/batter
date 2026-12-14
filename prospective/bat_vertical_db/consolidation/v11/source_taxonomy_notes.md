# v11 source and taxonomy sensitivity audit

Audit date: 2026-12-14 JST. Scope: read-only comparison of the v09 specification, executable cohort rules, frozen membership, taxonomy audit, and the exact pinned source ledger. No original observations, taxon identifiers, source flags, or model code were changed.

## Execution decisions

The five requested core-subset rosters below reproduce the v09 executable definitions with **zero membership disagreements**. The first-capture roster also reproduces exactly, but cannot support the planned core-domain comparison. A nominal-effort exclusion was planned in v09 prose without an executable roster; the pinned ledger supplies an unambiguous Amana exclusion, now operationalized before v11 fits as `capture_gedi_no_nominal_amana_n5`. Madre Selva 2012 scheduled effort is a separate category and separate sensitivity.

The reference `capture_gedi_core_n5` has 99 pairs, 29 archive taxon keys, 20 genera, 9 landscapes, 10 campaigns, and 11 panels. A panel is landscape × campaign × condition × method; each retained panel must have at least two eligible keys. All counts below refer to archive keys, not independently certified contemporary species concepts.

| Cohort suffix after `capture_gedi_` | Pairs | Keys | Genera | Landscapes | Campaigns | Panels | Exact change from core |
|---|---:|---:|---:|---:|---:|---:|---|
| `exact_spelling_n5` | 96 | 28 | 19 | 9 | 10 | 11 | Remove `tonatia_saurophila` at Amana, BDFFP, and Paracou |
| `exact_no_collision_n5` | 95 | 27 | 19 | 9 | 10 | 11 | Those three rows plus `artibeus_jamaicensis` at Paracou |
| `no_gap_placement_n5` | 91 | 29 | 20 | 8 | 9 | 10 | Remove all eight RioDoce rows |
| `without_madre2012_n5` | 82 | 29 | 20 | 9 | 9 | 9 | Remove seven flooded2012 and ten nonflooded2012 rows |
| `no_unverified_zero_n5` | 76 | 26 | 17 | 8 | 9 | 10 | Remove 22 flagged rows plus one row through the two-key panel floor |
| `no_nominal_amana_n5` (first roster in v11) | 82 | 27 | 20 | 8 | 9 | 10 | Remove all 17 Amana rows; lose `carollia_castanea` and `myotis_albescens` |

Source problems already excluded from the core are PedrasGrandes (year/stratum confounding), Tolima (unverified effort ratio), Pinkaiti (cell/margin discrepancy and rounded reconstructed effort), and Catuaba (0.625 versus 0.25 ratio conflict). The listed sensitivities must not be described as newly correcting those exclusions. Expansion to Pinkaiti or the n1 roster is outside the current v11 core-subset batch.

## Taxonomy: spelling and historical collisions are different flags

`exact_accepted_spelling` means a direct accepted-name string link exists in the frozen taxonomy candidate table. It is not a field-identification or historical concept verification. `tonatia_saurophila` has no such link and zero name candidates in that snapshot. Its three core rows are the entire difference between core and exact-spelling membership.

`historical_name_collision` is `candidate_count > 1` for the authorless name lookup. `artibeus_jamaicensis` has both an exact link to `Artibeus_jamaicensis` and the historical candidate `Ariteus_flavescens`; it therefore remains in exact-spelling and is removed by exact-plus-no-collision. The frozen no-collision cohort **also requires exact spelling**; it is not a standalone collision-only filter. The collision does not establish that the field observation is misidentified. No automatic synonym merge or rekey is warranted. Every one of the 99 core rows still has `concept_verified = 0` after these flags are applied.

## Source placement, campaigns, and effort

The placement dictionary flags Makiling (`different_gap_and_ground_locations`) and RioDoce (`upper_nets_preferentially_in_gaps`). Makiling has no rows in the core, so `no_gap_placement` is exactly RioDoce deletion. The name means removal of recorded placement flags; it does not certify that all remaining studies are free of placement or detectability differences.

`without_madre2012` removes campaign ID `Madre_Selva_2012`, not the whole Madre Selva landscape. The seven eligible rows of the older pooled campaign remain. The two removed 2012 habitat panels are not two independent landscape replicates. The 2012 ratio is 1.5 and effort quality `scheduled_m2h`; changing this cohort also changes the campaign and habitat coverage.

The [pinned field-source ledger](https://github.com/zuizui0223/batter/blob/7523da522bebc72594ce444d970f3843fc6a3f25/manuscripts/forest_structure_resources/FIELD_SOURCE_LEDGER_v1.0.2.csv) explicitly classifies **capture Amana** as `nominal_net_number`: three upper versus ten lower nets, archived ratio 0.30, exposure not independently calibrated, and habitat/season effort not separately recovered for the pooled inventory. This evidence was already pinned by v09; the v11 exclusion is not selected from model outcomes. The original local bytes are retained in `FIELD_SOURCE_LEDGER_v1.0.2.csv`; the Git blob hash was independently reproduced as `5464efb57a4ea15a6caf24d505cae6fd044f2a1c`, and SHA-256 is `b64a07f918859a4dba96ad0229e2d0d007b6cb0e80c947c59dbc6a741835a4aa` (see `source_ledger_receipt.json`).

**Label mismatch:** the pair-level `effort_quality` for Amana is only `archive_original`, so a substring search for nominal in that column or its effort note misses the source-level classification. The core effort-quality counts are 63 `archive_original`, 17 `scheduled_m2h`, 14 `reported_m2h`, and 5 `verified_conversion`. Neither `archive_original` nor missing absolute square-metre-hours means nominal by itself. A valid reported ratio can support the conditional model without an absolute area-hour total. Do not silently combine Madre2012 scheduled effort with Amana nominal effort, or interpret all remaining ratios as independently calibrated.

## Zero-status and count-definition limits

`no_unverified_zero` tests whether either cell has count status `archive_zero_unverified`. Its 22 direct exclusions occur at Amana (3), BDFFP (5), Mocoa (3), Paracou (7), Paranapiacaba (1), RioDoce (2), and SaltoMorato (1). `Paranapiacaba|capture|pooled|sturnira_lilium` is then also excluded because it is the sole remaining eligible key in that panel, removing the landscape entirely. The lost keys are `micronycteris_megalotis`, `pteronotus_parnellii`, and `trachops_cirrhosus`.

This roster is **not a positive-both-strata roster**: it retains the source-verified upper zero for `carollia_brevicauda` in Madre Selva 2012 (lower 5, upper 0). V09 prose discusses a broader zero/positive diagnostic; the frozen executable roster implements this narrower provenance-status exclusion. It changes the observed-response distribution and taxonomic/geographic support, so improvement cannot be attributed only to source quality. Do not delete additional verified zeros under this label.

`capture_first_capture_known_n5` contains 18 pairs, 15 keys, 13 genera, and two landscapes/panels: Guaribas_SEMA3 (14 pairs) and MorroSaoPedro (4). It requires a known first-capture total ≥5, not an event total ≥5, and does not require JDF or GEDI. Its overlap with the core is **zero**; only 11 rows have complete JDF and none have GEDI. Two landscapes cannot meet the frozen ≥5-training-landscape floor. Record the comparison as unsupported; do not fill missing first captures or treat the 18 rows as a subset of the 99-row analysis. If used descriptively, its response is the separate first-capture fields. The generic pair table's archived event-count columns remain unchanged: for example MorroSaoPedro lower `glossophaga_soricina` is 26 events versus 18 first captures, and lower `sturnira_lilium` is 47 versus 26.

## Comparison interpretation and provenance

Within each eligible variant, M1 and M2 must share evaluation rows and folds. Rebuild training membership, panel support, and training-only scaling under the frozen support floors. Smaller test panels can purge fewer keys/genera in strict CV and thereby restore training observations; restricted v10 versus v11 differences include refitting, exclusions, scaling, and training coverage. They are not isolated causal effects of taxonomy or source quality. Report unsupported folds and incomplete or failed fits; do not lower floors to recover a comparison. All results remain development analyses of previously exposed data.

Independent roster reconstruction used `work/v09/prepare.py`, `cohort_definitions.json`, `pair_decisions_v09.csv`, `cohort_membership.csv`, `taxonomy_status_v09.csv`, and `MODEL_SPEC.md` in `work/v09_output_checked`. SHA-256 receipt for the principal frozen inputs:

| File | SHA-256 |
|---|---|
| `MODEL_SPEC.md` | `2d5e99558d002a7af6da8c6bdf7819df3b9a49d5ffaf337880a18fb5a4bb6e13` |
| `cohort_definitions.json` | `5648aa4efbc72c752414dde4309c5878ca1dc07e4e67a294c616ac10114c291c` |
| `cohort_membership.csv` | `8d6dcd1d7b5880e475bbbb3dd30635953faf43116c6a27d5bb96c3d8bd66befa` |
| `pair_decisions_v09.csv` | `35cdcd64fad85c7210da2eb05773922d238ac83b79518e622a37123899a5a96d` |
| `taxonomy_status_v09.csv` | `4581ce13e3d13698016595ee68ed8d0939a51d097b8d6d41d16e7b455219a043` |
| `capture_gedi_core_n5.csv` | `e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d` |
