# Direct trait–prey interaction and independently measured moth-resource proxy

**Decision:** independent moth trap counts validate a substantial regional resource signal in source-excluded GBIF reporting, including a moderate signal among jointly positive observations. The direct functional interaction model does not establish species-specific transfer. General prey portfolios add macro SDM information, but the joint trait model does not outperform them. The next central task is to estimate food **selection conditional on actual available food**, rather than fit diet-use alone.

## 1. Independent standardized quantity evidence (major new source)

Finnish Environment Institute (Syke), *Finnish National Moth Monitoring*, DOI 10.15468/j82xqf, CC BY 4.0; source Darwin Core Archive from https://gbif.laji.fi/archive/HR.4511, SHA-256 in catch_receipt.json. Official standardized light-trap programme, checked weekly. Archive 1,268,801 occurrence rows. Consistent historical 2010–2019 Finland subset: 368,498 valid unique count records, 13,167 documented catch events, 93 coordinate-defined sites, 492 site-years, 41 1° cells, 2,666,928 counted individuals. All events have >0 catches (no empty trap-night denominator); actual count/event is a standardized catch proxy, not true ambient density or biomass. No duplicate occurrence IDs or inconsistent event metadata. 600 exactly matched Logghe moth species, 2,232,646 individuals (83.72% of counted individuals). Equal site-year averages of count per recorded event; no observer-specific data or raw site coordinates exported. All 41 cells meet the pre-fit >=20 events and >=3 years rule.

82/82 live GBIF queries reconciled for the previous 100 exact candidate Lepidoptera, same Finland geographic cells and 2010–2019 years. Total record counts 263,034; source Nocturna counts 40,676; dataset-excluded remaining 222,358. Count subtraction is by same-query speciesKey facet, not subtracting individual counts. 40 cells have independent nonzero reporting; 19_60 has zero GBIF records under FI filter (may reflect Åland country coding; no inference of absence), excluded from relative comparisons. 68 of 100 candidates caught on this support; 63 have >=5 positive catch cells.

| Comparison | Median Spearman r | Units |
|---|---:|---:|
| Within cell, across taxa: source-excluded GBIF count vs capture rate | .8231 | 40 cells |
| Within cell, across taxa: GBIF incidence vs capture rate | .6789 | 40 cells |
| Across cells, within taxon: independent count vs catch rate | .6923 | 63 taxa |
| Across cells, within taxon: relative independent reporting vs relative catch | .5537 | 63 taxa |
| **Post-result diagnostic**, both positive: within cell | .5878 | 38 cells |
| **Post-result diagnostic**, both positive: across cells within taxon | .3940 | 63 taxa |
| Both positive: relative reporting vs relative catch across cells | .3457 | 63 taxa |

Using the unexcluded GBIF dataset inflates median correlations (.8672 within-cell and .7482 within-taxon). Source-only vs actual catches within cell r=.9973: direct evidence that shared-source circularity matters. Positive-support results attenuate the apparent overall signal; interpretation is ordinal/relative resource information, not calibrated abundance. Country-level dataset facet audit identifies Finnish Insect Database and Notebook as largest other datasets; direct Nocturna source excluded, possible cross-dataset contributor/record overlap cannot be completely ruled out. Light traps taxon-selective; one national scheme, no external country or non-Lepidoptera generalization. GBIF occurrence records remain affected by reporting effort.

## 2. Direct diet-use model (frozen before fitting)

Logghe et al. 2025 DOI 10.15468/75g5z9, CC BY-NC 4.0, independently compiled full universe of 4,874 candidate taxa. Training labels: strict European BatPest links (DOI 10.5281/zenodo.7821119), prior 143 matched taxa, 21 bat species / 9 genera with complete mass, DIII, DV and acoustic traits. Study-balanced documented prey distribution; unrecorded links unlabeled, not true absences. Entire genera withheld. Fixed ridge softmax, no hyperparameter tuning; training-only generic prior plus documented prey main effects and trait × prey interactions. Full pool is not a measured available food pool at each study.

| Model (held-genus 21 species) | Diet log loss | Within-order log loss | Top20 observed mass |
|---|---:|---:|---:|
| Generic | 5.32478 | 4.51928 | .46179 |
| Bat traits × prey order | 5.34596 | 4.51919 | .45796 |
| Mass × full prey features | 5.31410 | 4.50124 | .49207 |
| Digits+mass × full prey features | 5.31882 | 4.48963 | .49202 |
| Joint full | 5.37615 | 4.56166 | .50905 |

Primary joint vs order: Δ within-order log loss −.04247 (9/21 positive); equal-held-genus gain −.0107. Total log loss −.03019. Sharper top20 retrieval (+.0511) does not establish better overall probabilities. No primary evidence of independent DIII/DV/acoustic prediction. Family holdout has 5 species only due training-size gate; restricted sensitivity, not generality.

Independent sample-level diet collections: Andriollo Plecotus (DOI 10.5281/zenodo.5076026) and Nyctalus (DOI 10.5281/zenodo.10142005), 4 bats, 291 samples (all include at least one exact trait-matched prey), 2,968 matched sample-prey detections of 4,746, 2 held genera. Train excludes entire test genus, not merely samples. 57.2% observed diet mass novel to BatPest training. Generic vs joint full: log loss 8.4746 vs 8.5026, novel-taxon rank percentile .8383 vs .4542. Joint trait model not supported for novel food. Generic learned prey commonness / traits remain useful but do not demonstrate bat-specific selection. Study selection, pest focus, and prey availability confounding are material.

## 3. Macro bridge on prior 280 cells / 18 geographic blocks / fixed 16 bats

Projected held-genus diet weights onto the 143 geographically documented prey; median retained predicted mass .9494 joint, .9526 generic (projection cannot represent missing prey surface). Identical 1° bat-documentation outcomes and climate + paired reporting controls across arms. 241,920 held predictions verified.

| Fine-grain raw weighted incidence | AUC | Held log loss |
|---|---:|---:|
| Reporting baseline | .77329 | .46119 |
| Generic prey portfolio | .78123 | .44919 |
| Mass full | .78089 | .44995 |
| Joint full | .77970 | .45220 |
| Known study-balanced diet (oracle) | .77419 | .46637 |

Generic portfolio vs reporting Δlog loss +.01200, descriptive geographic block interval +.00218 to +.02508. Joint vs generic −.00301 (−.0054 to −.0012). Coarse raw generic vs reporting +.00840 (+.00052,+.01893). Conditional incidence/log-count variants do not establish a joint increment beyond generic or order. No claim that feature gains are causal or a realized 3D niche. Both generic and order-conditioned scores also reflect common prey availability and documentation patterns.

On real Nocturna catch surfaces (600 matched moth taxa), median joint vs generic rank correlation .972 raw and .945 relative; relative catch score correlation with total caught individuals .125 vs .629 raw. Distinct relative resource signal exists, but actual quantity does not by itself rescue the direct functional prediction. Common bat/catch geography only 20 1° cells, 3 8° blocks; just 1 fixed species has >=10 positive and >=10 background cells. No standardized-catch SDM was forced.

## Limitations and next methodological step

Availability and selection must be distinguished: P(documented consumed prey | bat traits, study) combines accessible prey, selection, and detection. Fit P(selection | bat traits × prey traits, available prey) with co-located or comparable standardized prey surveys, rather than interpret marginal diet preference as intrinsic. Expand independently measured resource quantity across regions and taxa, test structured prey availability against diet at study/site scale, then climate × resource availability for horizontal distribution. Forest vertical placement requires separate resource-height surveys, vegetation-space constraints, microclimate and detection, not merely adding a z coordinate. Nocturna counts are catch per event conditional on recorded events; not total true insect abundance.

## Reproduction

Run prepare.py, fit_diet.py, macro_bridge.py, nocturna.py, acquire_proxy.py, catch_compare.py, positive_support_diagnostic.py, validate.py. Source ZIPs are not redistributed; scripts retrieve official archives and check pinned hashes. GBIF queries are mutable, frozen facet receipts and aggregated counts are retained, do not overwrite them for replay. Source-derived Logghe selected trait fields used only in the user's noncommercial research, attributed under CC BY-NC 4.0. Data/source licenses retained; direct original records not redistributed. Model outputs/data integrity verified by validate.py; primary diet, macro and proxy checks passed. Descriptive correlations and block intervals are not independent inferential tests.
