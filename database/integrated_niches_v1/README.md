# Integrated bat niche database v1 — 2026-12-29

This is a cross-branch **database release**, not a new significance test. The existing `database/tables` is unchanged. PR183 is the parent; immutable source blobs from PR166 (including PR165), PR172 (including PR170), PR180 (including PR174/178), and PR184 are copied under `inputs/`. All 59 receipt files are checked against their original Git blob SHA before any build. The PR183 sources remain at their existing paths.

## Rebuild

From repository root, with Python 3 / pandas installed:

```bash
python database/integrated_niches_v1/build.py
```

Produces `database/integrated_niches_v1/generated/BatNicheDB_Integrated_v1.sqlite` and CSV exports. A complete successful local build took 88 tables, 4 SQL views and passed SQLite integrity_check. The selected materialized CSVs and coverage reports are checked in under `snapshot/`; the SQLite is a reproducible generated file, not a separately maintained binary.

## Key tables and admissible comparisons

- `species_master`: one row per 1,476 MDD species (155 fields); PR177 values remain intact, all PR179 values retained with `ext__` prefix. 1,485 canonical taxa retained separately (9 outside backbone). Shared fields reconcile except guild: 12 nectar-feeding species are 'other' in PR177 vs 'nectar' in PR179; this is an explicit difference in classification, not substituted data. Primary coverage uses PR177 guilds. Full DIII and DV measured in 192 species, peak frequency in 512, primary climate in 902.
- `vertical_binary`: 635 effort-aware panel-species-method rows, at n>=5: 105 capture species / 23 landscapes, 46 acoustic species / 9 landscapes. Union 141 species; source-specific observational processes. `vertical_native_three_layer` (101 rows) is an alternative representation, not independent sampling.
- `trophic_profiles`: 22,338 source-specific study/consumer/endpoint/gate rows (6,625 bat, 15,713 bird); 194 bats with nonmissing profile values. Multiple measurements/endpoints/coverage versions, overlapping source studies and bird comparison are NOT summed as independent records. Plant maximum stature is not measured fruiting height; prey size percentile is not millimetres. Original source columns are authoritative for units, coverage and breadth.
- `src_canonical_*`: exact snapshots of the existing DB (15,066 food links, 7,507 resource rows, 13,452 layer records, 1,047 site records including nested/metadata units, 1,366 source records). `src_resource_height_165`: 3,086 measured resource-height taxon/protocol rows across source surveys; rank and protocol must be kept separate, no addition to overlapping canonical resource records.
- `apennines_bat`, `apennines_resource`, `swiss_bat`, `swiss_resource`: matched 20 Italian plots (resolved at plot only) and 33 Swiss plots at 66 plot-years (insect collection round matched to acoustic monitoring). 53 plots in **two study landscapes**, not 53 forests. Four Swiss prey masks overlap, and three groups are acoustic guilds, not species. The Swiss resource table is deduplicated across the four guild rows. No consumed prey observations in either paired study.
- Regional PR182: 252 diet sample units across Montana/Geneva, plus local Carollia/Nyctalus/Plecotus wing measurements, Molossus acoustic summaries, Nouragues height records. Source-native local and inherited traits retained separately. No row has all four local evidence types. PR184: 170 historical metacarpal records, 7 provisional full-digit candidates (none primary eligible), 10,728 Humboldt species-night-appendix rows plus Illinois and Indiana derived summaries. None of nine linkage species qualifies as a complete primary local bundle.
- Earlier analysis evidence: PR170 (27 fruit-bat species, 2,662 mapped grid cells, 351 species pairs, 24 forest CV results per predictor, survey temperature comparisons), PR172 (1,115 species rows, three niche-axis comparisons, contrasts), PR173 (5,563 congeneric pair rows and source-deduplicated documented food dyads), PR177 (2,464 derived within-panel pair rows), PR179 (AfroBat cohort membership and prey-order profiles). Original inputs and model results are retained as source-native snapshots, not treated as additional independent samples. PR170/172 metrics and proxies are not overwritten by the newer common-support definitions.
- `context_registry`: 912 source-specific contexts. No join based only on a similar locality label. `taxon_crosswalk`: exact normalized accepted key, unresolved names remain unresolved. `input_catalog`, `table_catalog`, `species_field_reconciliation`: provenance, grain, coverage and conflicting classifications.

## SQL example

```sql
-- Compare on the identical species × source/unit support, inside method.
SELECT * FROM vertical_with_species WHERE n >= 5 AND method = 'capture';

-- Species-level overlap, never a jointly sampled local observation.
SELECT * FROM species_coverage WHERE all_species_level_axes = 1;

-- Plot-local resource context, one outcome per group, not per prey mask.
SELECT * FROM swiss_paired WHERE upper_active + lower_active > 0;

-- Comparative diet endpoints. Pick one endpoint and dataset before fitting.
SELECT * FROM trophic_with_species WHERE endpoint = 'fruit_width_mm';
```

The strict complete species-level intersection (primary climate, both full digits, peak, a nonmissing standardized trophic profile, and vertical n>=5) is 42 species (11 fruit, 16 insect, 15 other). This is NOT 42 local co-observed species and is not the effective sample size of a combined model. In the PR183 model-membership snapshot, comparisons retain source/method/trait cohort. Do not multiply diet × vertical rows by species and call them independent evidence.

## Verification / status

See `snapshot/summary.json`, `coverage.csv`, `reconciliation.csv`, `input_catalog.csv`, `unmatched_taxa.csv` and `table_catalog.csv`. No statistical result or new sampling claim follows merely from integration. Positive and negative tests still retain their branch-specific support; model inference at global species, forest, and local resource levels must remain distinct.
