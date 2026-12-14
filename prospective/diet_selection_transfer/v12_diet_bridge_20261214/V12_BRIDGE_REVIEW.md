# BatVerticalDB v12 → diet-selection bridge admission audit

Date: 2026-12-14 JST. Read-only audit. No v12 model was fitted, rerun, retuned, or edited. The active diet continuation is DSEL4; no n1/Pinkaiti branch was started here.

## Decision

The current DSEL measured-diet/resource cases cannot be directly merged with the completed v12 cohort. The DSEL species roster is Epomophorus gambianus, Eptesicus fuscus, Myotis lucifugus, Plecotus austriacus, and Plecotus auritus. None occurs among the actual 24 v12 taxon keys. A same-genus match, such as Myotis lucifugus to Myotis albescens/nigricans, is not an acceptable substitute for an exact species match. Even a species match alone would not establish matched individuals, sites, seasons, or resource samples.

This zero intersection was computed against the independently source-checked `dsel_species_roster.tsv`, preserving each dataset's source basis and local site codes. `compact/dsel_v12_exact_species_join.csv` contains all five rejected exact-key joins; `v12_bridge_receipt.json` records the roster SHA256, 5-versus-24 key counts, and the empty intersection. WI is labelled a diet-only candidate in the DSEL roster; it was not retroactively added to DSEL3's paired data.

The useful connection is conceptual: v12 tests capture stratification with species-level trait predictors; DSEL tests measured dietary composition and, in earlier paired stages, available food. These are complementary observations, not a shared-individual or shared-resource test of a vertical feeding mechanism.

## Verified source identity

- Repository: `zuizui0223/batter`.
- v12 final readback commit: `a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf`.
- Input Actions run: `49179304310`; artifact ID: `16703611786`; name: `bat-vertical-db-v09-design`.
- Downloaded archive size: 1,036,550 bytes. SHA256: `dd13b23f5834f161d3ab9d598ca4a55b962f697708c710339d3639242c7b03db`, matching GitHub metadata. All member CRC checks passed. No 324 MB package was downloaded.
- Decoded v12 frozen design manifest SHA256: `5c1d4e880021c1b59ff3904c5f8b57c82aa380b4e6b9eecc96679fc3ae2d0933`, matching CONTRACT.
- `capture_gedi_diet_n5.csv`: 91 rows × 78 columns; SHA256 `ce587c60982cee4c0d3552979a00e0c2de28c1f89e1d3278b7826baf3da43720`, matching v12 input pin.
- `capture_gedi_core_n5.csv`: SHA256 `e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d`, matching v12 input pin.

The original small CSVs are retained in `source_artifact/extracted/`; source metadata and verified hashes are in `source_receipt.json` and `v12_bridge_receipt.json`. The SQLite source was opened read-only.

## Actual observation and key schema

The shared v12 cohort has 91 paired capture rows, 24 taxon keys, 16 genera, 9 landscapes, 10 campaigns, and 11 panels. All 91 pair IDs are unique. The response is recorded upper-versus-lower capture events, with effort adjustment. It is neither a continuous height measurement nor a detection-corrected estimate of an individual bat's vertical use.

| Field | Meaning or limitation |
|---|---|
| `pair_id` | Actual pattern is `landscape_id|method|condition|taxon_key`, e.g. `Amana|capture|pooled|artibeus_concolor`. It does not encode the full campaign ID. |
| `panel_id` | `landscape_id|campaign_id|condition|method`. Preserve campaign separately. |
| `taxon_key` | Species-level archive key; not an individual or dietary sample key. |
| `lower_count`, `upper_count`, `count_total` | Source-recorded capture events; `count_unit=capture_record`. Some recapture status remains unverified. |
| `effort_ratio` | Upper/lower effort ratio; the model uses its log as an offset. |
| `plant_diet_fraction` | Species-level source-coded diet trait, constant within every taxon. |
| `source_url`, `source_locator` | Capture source provenance, retained in compact exports. |
| absent fields | Individual ID, guano/diet sample ID, resource sample ID, sample collection date, paired food availability, observed local consumption, and food height distribution. |

The input CSV has no exact observation date column. The accompanying SQLite native-observation table supplies no dates for the represented Amana/BDFFP native records; other study periods may exist in original publications but are not a shared machine join key in this cohort. This audit does not assert that the original publications lack dates.

## Geography and coordinate qualification

| Landscape | Pairs | Taxa | Campaigns | Panels |
|---|---:|---:|---:|---:|
| Amana | 16 | 16 | 1 | 1 |
| BDFFP | 10 | 10 | 1 | 1 |
| Madre_Selva | 23 | 10 | 2 | 3 |
| Mocoa | 4 | 4 | 1 | 1 |
| Paracou | 20 | 20 | 1 | 1 |
| Paranapiacaba | 2 | 2 | 1 | 1 |
| RioDoce | 8 | 8 | 1 | 1 |
| Rio_Itaya | 5 | 5 | 1 | 1 |
| SaltoMorato | 3 | 3 | 1 | 1 |

`compact/v12_coordinate_candidates.csv` preserves all 14 candidate coordinates and their source/scope fields rather than silently picking precise net positions. Most are archived coarse forest references. SaltoMorato's explicit coordinate is a reserve reference from another survey; the target survey's net plots remain unresolved. These coordinates do not support a shared resource/feeding location join to Ghana, Wisconsin, or Eifel DSEL data.

## What the v12 diet variable represents

`plant_diet_fraction = (det_fruit + det_nect + det_seed + det_plantother) / 100`.

All ten source diet categories come from the archived `functional` source, blob `4918c802c8eced5472e6e6bf791ee597abd6973f`, using exact archive taxon keys. Its source metadata retains `concept_gate=unreviewed` and `source_native_no_conversion`. This is an archived trait-source flag, not a new adjudication by this audit.

The actual CSV confirms zero taxa with within-key variation in plant fraction. There are no measured local food counts or availability gradients behind the 91 repeated values. A new food-availability or diet-height analysis cannot be manufactured by treating these repeated traits as 91 independent dietary observations.

## Already completed v12 question and results

The four models share the effort offset and landscape, phylogenetic-taxon, and iid-taxon terms. B adds no fixed trait; T adds five wing/acoustic traits; D adds plant diet fraction; TD adds both. The five traits are log forearm length, log third-digit/forearm ratio, log fifth-digit/forearm ratio, log aspect ratio, and log peak frequency. GEDI is retained for cohort/support checks but is not a fixed-effect predictor in these v12 models.

The primary contrasts are TD−T (diet beyond traits) and TD−D (traits beyond diet). The completed run has 104 final fits, all passing diagnostics, and 0 newly independent holdouts. It is a retrospective development analysis; D and the TD−D/D−B contrasts were added after v11 outcomes but before v12 fitting.

| Holdout | Adding diet to traits: log-score change | Adding diet to traits: MAE reduction, pp | Adding traits to diet: log-score change | Adding traits to diet: MAE reduction, pp |
|---|---:|---:|---:|---:|
| Forest | +0.0061 | +0.15 | +0.0125 | +0.62 |
| Forest + panel species | −0.0300 | −1.19 | +0.0597 | +4.45 |
| Forest + panel genera | −0.0758 | −1.65 | +0.1566 | +7.42 |

All primary log-score contrast descriptive 95% intervals span zero. Traits beyond diet have positive species/genus holdout MAE reductions; adding plant fraction beyond traits has no consistent improvement and mean loss increases under species/genus holdout. These findings do not establish that diet is irrelevant, that flight traits act independently of diet, or that a local resource mechanism has been tested. Forest-bootstrap intervals are descriptive because forests are few, training sets overlap, and these are outcome-exposed development data.

## Diet continuation admitted by this audit

DSEL4 can examine whether own-colony past dietary composition predicts future composition better than past data from another colony of the same bat species. Hartke's WI colony can contribute its measured guano data to that diet-only question despite failed insect traps, without inventing resource values or changing the completed DSEL3 paired analysis. SELF versus SAME must use identical historical rounds and one donor colony each; colony/species/geography limitations and retrospective status remain explicit.

This is a new comparator analysis within the measured-diet source. It cannot be presented as a diet-resource-vertical integration or as a new independent validation of v12. No extra v12 fits or n1/Pinkaiti admission were performed in this audit.

## Source links

- [v12 design](https://github.com/zuizui0223/batter/blob/a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf/prospective/bat_vertical_db/consolidation/v12/DESIGN_ja.md)
- [v12 contract](https://github.com/zuizui0223/batter/blob/a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf/prospective/bat_vertical_db/consolidation/v12/CONTRACT.json)
- [v12 completed results](https://github.com/zuizui0223/batter/blob/a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf/prospective/bat_vertical_db/consolidation/v12/readback/RESULTS_JA.md)
- [v12 state](https://github.com/zuizui0223/batter/blob/a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf/prospective/bat_vertical_db/consolidation/v12/STATE_ja.md)
- [exact input artifact run](https://github.com/zuizui0223/batter/actions/runs/49179304310)
