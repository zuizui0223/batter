# Forest31 common-frame functional niche bridge v1 (2026-12-29)

A reproducible extension to PR185, based on its exact Tier A forest scope. The 31 forests are never replaced by a larger but incomparable collection. The species-level master is 1,476 MDD species. The eligible effort-corrected panel is 30 forests, 141 species and 360 unique forest × method × species rows, n ≥ 5; Tolima remains in coverage but lacks the required effort. Capture and acoustics are separate responses.

## Rebuild

From the repository root after checking out this branch:

```sh
python database/integrated_niches_v1/build.py
python analysis/forest31_macro_bridge_v1/analyze.py --db database/integrated_niches_v1/generated/BatNicheDB_Integrated_v1.sqlite --bootstrap 600
python analysis/forest31_macro_bridge_v1/validate.py
```

Python 3 with pandas, numpy, scipy. The generated SQLite extension, `outputs/Forest31_bridge.sqlite`, contains both the source and derived tables. It can be joined to the PR185 DB via forest and accepted bat_key, but does not overwrite canonical evidence. All materialized CSVs and the source summaries required for an offline rebuild are committed; SQLite itself is generated. Raw source recovery is optional; see SOURCES.md and prepare_sources.py.

- `forest31_coverage.csv`: all 31, including missing and noncomparable data.
- `global_functional_species.csv.gz`: exactly one row per MDD taxon.
- `forest_species_bridge.csv.gz`: exactly one row per eligible forest, method, species; no many-to-many linkage multiplication.
- `local_diet_evidence.csv.gz`: local/named vs spatial-near evidence, not same-period inference.
- `model_support.csv`, `model_membership.csv.gz`, `model_coefficients.csv`, `leave_group_influence.csv`: denominators, positive/negative and non-estimable analyses retained.
- `host_standing_stem_context.csv`: possible plant host abundance, not fruit or prey biomass.

**Question:** Does trophic niche measured outside the vertical surveys correspond to within-forest vertical use, and is this relation independent of climate, wing traits, sound and vegetation structure? This is an ecological comparison, not a model-selection or holdout accuracy contest. See RESULT.md for the results and limits.
