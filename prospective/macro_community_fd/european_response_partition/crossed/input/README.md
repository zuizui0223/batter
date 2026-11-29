# One-snapshot, crossed-latitude sampling support

Use the fixed European GBIF snapshot of 1 August 2026 (download DOI 10.15468/dl.8yrbe7), restricted to records dated 17 April 2019 through 16 March 2023. Use the previously defined ten species, six climate variables, five WorldCover fractions, mapped RH98 and R50. Starting from the pinned join of location, date, species, forest coverage, roost/captive context and legacy taxonomy, remove explicit roost records and require at least one remaining observation. Forest cells require ≥30% tree cover and RH98 >5 m, common environmental coverage and ≥95% native profile coverage. Both latitude domains come from this one snapshot; original detection, disjointness and training-membership flags are not treated as sampling weights. There are no explicit captive flags amongst the underlying records.

The original environmental table supplies three cell flags. In EPSG:6933 the line at 51.6° N is at y=5744.097385 km. The southern set comprises whole original 1 km cells inside the latitude calibration range. Northern cells are wholly north of the boundary. Twelve otherwise eligible aggregation rows (50 screened records) in cells crossing the line are excluded. Independently computed latitude flags match all original rows. The 200 km geographic blocks may span the border while 1 km cells are unique to their respective domains.

The archived pair generator is executed independently on each region's eligible ten-species rows, with its original random seed and cap of 128 comparisons per species-pair, provider, year and block. Exact duplicate species/cell rows within matched groups do not count twice. A comparison pairs two different species at two different recorded cells; it uses no assumed absences. The only modifications to the pinned upstream sampler are to attach year and the original two-dimensional block labels. The arrays of sampled pairs, feature values, block assignment and provider labels reproduce the unmodified implementation exactly on each of the two new datasets. Dataset keys distinguish GBIF publishing datasets, not necessarily organizations, observers or methods.

| Selection on both sides | S comparisons | N comparisons | S/N blocks | Shared datasets | Shared species pairs¹ |
|---|---:|---:|---:|---:|---:|
| Any paired records | 28,712 | 65,456 | 41/50 | 6 (33 S, 23 N) | 45 |
| Same dataset/year | 27,167 | 16,870 | 32/23 | 6 | 41 |
| Same dataset and species pair | 25,269 | 16,863 | 25/23 | 6 | 40 |
| Same dataset/year and species pair | 22,363 | 16,414 | 21/22 | 6 | 40 |
| Same dataset/year, species pair and physical 200 km block | 17,761 | 12,108 | 6/6 | 4 | 36 |

¹ A pair represented in both regional selections. Only the bottom three designs additionally require the provider (and, where specified, year and block) to be the same for that individual species pair.

The main crossed 332 dataset/year/pair strata span 20 dataset-years, 930 southern / 732 northern sampled endpoint cells, and 8 physical 200 km blocks that appear on both sides. Counts include all comparisons passing the relevant selection; the estimator balances providers and matching strata. One shared dataset contributes only 15 rows on each side and another only one matching year/pair combination, so sample size must not be mistaken for source replication. See species_support.csv and shared_source_support.csv for the main design's counts and manifest.json for the full admission and validation audit. The narrower same-geography sensitivity has 274 shared dataset/year/pair/block strata; 9 species have data on both sides.

From the parent European response directory, use python north/input/prepare.py to restore the pinned archives if absent, then run OPENBLAS_NUM_THREADS=1 python crossed/input/audit.py. The load_data() API returns both in-memory regional arrays, the indexed roster and the feature order; source identifiers and coordinates are not written to the results. The northward canopy product uses extrapolated structure from the same mapped source.
