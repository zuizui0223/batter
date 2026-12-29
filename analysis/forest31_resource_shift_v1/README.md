# Forest31 within-species resource shifts (v1)
Extends PR187 (46b60355b12f69e5247888576c0e4d2b0c070a18) without changing its 31-forest denominator, 30 eligible forests, 141 taxa, or 360 forest × method × species rows. Input sources are provenance-keyed; local food use, plant maximum stature, vegetation strata, ground fruitfall, and actual insect catch counts by layer are separate evidence classes.

## Rebuild
From repo root, after rebuilding the parent integrated DB:
```sh
python database/integrated_niches_v1/build.py
python analysis/forest31_resource_shift_v1/analyze.py --db database/integrated_niches_v1/generated/BatNicheDB_Integrated_v1.sqlite
python analysis/forest31_resource_shift_v1/validate.py
```
Requires Python 3, pandas, numpy. Optional PDF extractor: pdfplumber. SQLite is generated, not committed; raw article PDFs not redistributed. All CSV inputs and results required for rebuild are included. Use the new coverage flags, not the inherited PR187 coverage flags, for this extension. See SOURCES.md and RESULT.md.

- `inputs/`: source table transcriptions and checksums.
- `outputs/coverage31.csv`: fixed forest denominator, source-level availability.
- `outputs/local_diet_ledger.csv.gz`: source-period and evidence status; plant links, not food quantities.
- `outputs/insect_layer_quantities.csv`: measured trap catches with incomparable taxonomic scope preserved.
- `outputs/direct_resource_pair_support.csv`: all same-species/same-method candidates with measured insect resources in two forests; strict admissibility explicit.
- `outputs/within_species_results.csv` and membership/pairs (committed as .csv.gz): species-weighted within-species slopes and forest leave-one-out (descriptive), forest FE sensitivity, method-separated structure contrasts. No pairwise p-values because forest/species reuse gives dependent pairs.
- `outputs/Forest31_resource_shift.sqlite`: generated parallel extension; source tables prefixed source_, results are independent tables, no overwrite of primary DB.
