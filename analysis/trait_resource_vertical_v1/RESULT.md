# Trait–resource–vertical prediction pilot

## Main result
**Documented resource type improves held-forest prediction of effort-corrected vertical captures; a trait-derived fine resource type is not yet validated.** Distinguish the two steps, and distinguish consumed-resource type from resource availability at height.

## Stage A — resource prediction
NeoBat: 250 exact plant binomials with consistent tree/shrub labels, 1,235 eligible labelled raw rows across all bats. Other record channels: 1,903 exact names matched (not independent studies by definition). Fruit Phyllostomidae with >=5 unique study×plant links and >=2 studies: 25 NeoBat and 23 other; 18 shared, mean absolute difference 0.140 and r=.785 for study-equal fractions. Fractions are documented link composition, not biomass, fruit height, resource supply, or preference relative to availability.

Leave-genus-out fixed ridge, species-equal MSE (lower is better):
| Trait block | Species/genera | Intercept | Mass | Traits |
|---|---:|---:|---:|---:|
| DIII/DV + mass | 16/9 | .10939 | .23113 | .22933 |
| Peak/band + mass | 17/8 | .11954 | .25596 | .23370 |
| Joint | 13/7 | .13052 | .32093 | .32287 |
No reliable fine resource-type forecast. Cross-source exact-label restriction is nonrandom, species counts are small. The almost negative-perfect correlations of the crossfitted intercept are a property of fold-dependent means, not biological correlations.

## Stage B — exact capture count likelihood
PR151 effort-known native two-layer records, n>=5, matched complete cases (one species×forest/panel row, no imputed food). Average negative Bernoulli log score over rows, then forests, using actual native net effort offset; lower is better. For each feature set the classification models score identical held observations. The main forest holdout permits repeat species elsewhere; colder forest+genus holdout removes both from capture training and held genus from diet training. Diet label remains species-level, not local.

| Block | Rows/species/forests | Forest-only: traits | + documented diet | + predicted diet | + crossfit mean (no trait diet signal) |
|---|---:|---:|---:|---:|---:|
| DIII/DV/mass | 87/13/18 | .683892 | .643946 | .665815 | .640966 |
| Peak/band/mass | 110/15/18 | .694777 | .642771 | .670147 | .652645 |
| Joint | 85/11/18 | .690170 | .648740 | .669433 | .649952 |

Documented diet gains +.03995 (12/18 forests), +.05201 (14/18), +.04143 (14/18) relative to direct traits, respectively. They also beat intercept alone (+.03968, +.04272, +.03514) and resource-only models without traits perform comparably. All three trait blocks share data; not independent replications. Forest+genus holdout: joint trait-only loss 1.12036 and documented-diet-added .68625 vs intercept .72150, whereas predicted-diet-added 1.14820. Positive measured-diet increments for other joint cohort splits and lower count threshold are in capture_gains.csv; no selection after fitting. Within-panel standardized OLS association with documented tree fraction (same rows): morphology +.093, acoustic +.178, joint +.088, descriptive without inference.

GEDI-matched 11 forests: direct trait and landscape PAVD plus documented diet gains .06829/.08732/.07053 for morph/acoustic/joint in held forests (matched 66/86/65 rows). This is effect of the diet covariate conditional on PAVD, **not** evidence that GEDI itself added predictive value, or a direct fruit-height surface. Only two climate-matched forests for all three feature sets (15/20/15 rows), too few for the planned climate fit. Broad annual point climate is not layer microclimate.

Post-fit negative control: crossfit training-mean-only proxy (each genus excluded) plus direct traits outperforms the trait-derived fine diet proxy in each forest-holdout specification; gains for trait-predicted vs null are -.02485/-.01750/-.01948. Mean-only proxy can encode omitted genus composition even without food-trait prediction. Reject the claim that the apparent predicted-diet gain establishes mechanism or diet recovery. Initial 13,760 predictions for all 8 models reproduced exactly when adding two null controls.

## Coarse resource type (separate post-fit exploration)
Canonical diet percentage codes (EltonTraits/PHYLACINE compiled; source codes may include inferred values). Not comparable to measured dietary mass, and no source-derived absences invented. Held-genus prediction with conventional geometry (mass, forearm, wing loading, AR) vs mass, on common taxa: fruit 439 taxa/161 genera, MSE .0913→.0749; invertebrates 444 taxa/161 genera, .1105→.0878. Peak/band/mass: fruit 139 taxa, .1159→.0890; invertebrates 140, .1299→.0870. The joint feature block is eight variables (mass, DIII, DV, peak, band, forearm, AR, WL); 74 species/44 genera/7 families: fruit .1220→.0535, invertebrates .1367→.0575. Relative DIII/DV alone added no improvement over mass for either. Family holdout largely weak or negative beyond mass, and nectar/vertebrate outcomes unresolved. Thus broad diet class is partially predictable within the sampled phylogenetic space, not a universal trait-to-food mapping.

## Actual resource surface and climate boundary
Canonical resources table 7,507 rows. Only literal resource site matched to layer records: Apennines; 20 plots × two strata × 23 insect species = 920 resource rows, 14 identified bat species, 7 with >=1 exact documented prey species in traps, only 1–2 distinct matched prey each; no plot-layer bat effort or dated join in DB. These are partial recorded resource types rather than complete usable prey portfolios. Amanã habitat crosswalk: 24 fruiting-plant rows (four genera), three habitat labels; resource bank/matrix subdivisions not explicitly matched with the seasonal bat panels, no dates, two habitat types lack low-layer sampled fruiting plants in the selected genera, cannot extrapolate as zero food. No site-season matched, effort-qualified complete resource field for joint climate×resource model established here. Climate-only, trait-only, measured and predicted food labels are not interchangeable with actual three-dimensional resource-niche mapping. No new forests/canonical data changes.

## Reproduction
From repository root on this branch: `OPENBLAS_NUM_THREADS=1 python analysis/trait_resource_vertical_v1/run.py`; `OPENBLAS_NUM_THREADS=1 python analysis/trait_resource_vertical_v1/coarse_diet.py`; `python analysis/trait_resource_vertical_v1/validate.py`. Saved aggregates, prediction files (compressed for archive), per-forest scores, exact SHA receipts, full pre-fit plan and post-fit amendment. Validation independently recomputed effort offset predictions, scores, crossfit null, and held-group identities. Models exploratory, no causal or occupancy inference; no new forest validation or main merge.
