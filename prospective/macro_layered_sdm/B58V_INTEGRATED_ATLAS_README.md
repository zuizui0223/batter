# Integrated macro vertical scenario atlas (B58V v0.1)

## Scientific status
An evidence-indexed spatial atlas on the original PHYLACINE EPSG:6933 142 × 360 native grid (~96.5 km), with measured absolute foliage profiles and explicitly uncalibrated relative-height scenarios. This is not an estimated occupancy/abundance model, true 3D distribution, resource-conditioned feeding-height model, or validation of the original foliage-diversity hypotheses.

## Evidence ledger
| Source decision | Retained result | Boundary |
|---|---|---|
| B55 | 88.48% signed geographic variance allocation to family composition for coarse strategy; strict donor reconstruction gains from family/genus in all six regions | Known target taxonomy, not predicting occurrence; Europe exception; signed covariance allocation not causal variance |
| B57 | Sensory within-family geographic CWM variance exceeds restricted expectation (ratio 2.063, adjusted p=.009) | Concentrated in East Asia; compiled source heterogeneity; not height filtering or global convergence |
| B58B | Global foliage entropy increments for richness and strategy breadth fail primary gates | No universal positive FHD mechanism; pending height calibration |
| B58E | Conditional plant diet fraction positive in exploratory four-region subset; African fruit score positive in independent compiled traits | East Asian reversal; trait scores not direct resource abundance; post-outcome exploratory |
| B58H | Strict held-region fruit resource forecast gain 27.13% (14 spp., 11 folds); nectar secondary 20.20% | Range fraction at botanical-area grain, not occupancy; strict species-identity null unsupported; no direct fruit vs nectar comparison |
| B58IJ/KL/OP | Raw body/resource stature or size associations | Family-conditioned transfer not robust; plant stature not reproductive-organ height |
| B58Q | Diet composition does not reliably improve observed vertical capture prediction | Capture is not feeding height; Salto fecal data same campaign |
| B58R | Geographic restriction changes documented food overlap in both directions | Six broad groups, original primary support stop; no competition inference |
| B58S | Marginal species height use does not identify joint resource-height overlap | Pairwise scenario bounds, not simultaneous community extrema or real separation |
| B58TU | Independent isotope analysis and direct-height source audit | No matched feeding/resource height dataset; no isotope-to-height conversion |

## Files in the B58V Actions artifact
- global_native_parent_atlas.csv.gz: native-cell mapped species pool, known strategy fractions, coverage, CWM and Rao Q per separate trait domain, evidence-support flags, botanical area and original forest-region keys.
- forest_environment_original.csv.gz: unchanged B58B quality-parent source rows; forest_foliage_profiles.csv.gz: mean normalized foliage mass and mean PAVD in 16 absolute 5 m bins (0–80 m), same exact GEDI aggregation.
- forest_two_band_scenarios.csv.gz: relative upper/lower hypothetical species-equivalent mass and detection-odds sensitivity bounds (K=1,2,4); missing traits not assigned. Mean full-pool upper fraction bound includes all unknown trait species. Known wing FD and its between-band fraction only for measured-wing subset. No altitude cutoff or empirical flight kernel.
- archived_B48_paired_map_scenarios.csv.gz: exact saved B48 independent-map matched-cohort scenarios, not substituted for B58V full-roster outputs. Match by native parent ID and forest-region flag.
- fruit_held_area_forecasts.csv.gz, nectar_secondary_held_area_forecasts.csv.gz and *_strict_resource_fraction.csv.gz: exact stored held-area forecasts and list fractions; preserve raw ridge outputs and missing values. These are area values, not fine-cell probabilities.
- parent_botanical_area_crosswalk.csv; *_documented_resource_height_pair_bounds.csv.gz and *_resource_overlap_area_summary.csv: B58S saved pair bounds at botanical-area grain, no height point estimates.
- global_mapped_composition.tif, forest_foliage_profiles.tif, forest_two_band_scenarios.tif, evidence_support_masks.tif: aggregate GIS layers. Use raster_manifest.json for band names, interpretation and valid pixel counts. EPSG:6933. Nodata -9999; zero in support flags only means not in support. No raw species range maps included.
- source_taxon_catalogue.csv: literal source names/traits and count of mapped range cells. No distribution masks.
- atlas_overview.png: projected evidence/conditional scenario preview.
- result.json: exact source receipts, readback audits and actual output coverage.
- query_species.py: local source-pinned exporter. Supply original authorized range/trait archives and B58B scored parents as range.zip, b57.zip, b58b.zip in INPUT. Example: python query_species.py INPUT OUTPUT --species artibeus_lituratus --scenario WL --K 2. Exports only mapped forest-quality cells and hypothetical two-band weights. Missing wing traits have upper bound [0,1], nominal NA; no invented height. Workflow internally tests known/missing trait cases, not redistribute source species masks.

## Interpretation
The common key is parent_id = row * 360 + col on the exact original native equal-area grid. Each table's estimand and support must remain separate. Mapped ranges do not establish local coexistence; GEDI mean vegetation profiles are not accessible flight volumes; documented partner distributions are not food abundance; K is a sensitivity parameter, not measured error. No multiply-by-resource score for vertical allocation without identified conditional resource use. No claims of validated 3D FD or restored primary hypothesis support. No main merge.
