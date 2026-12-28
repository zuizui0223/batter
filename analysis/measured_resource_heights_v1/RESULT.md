# Measured resource heights and source-qualified insect diet transfer

**Decision:** partial support for flight traits predicting coarse insect order scores, especially DIII, but no support for transferring that predicted score into local vertical activity. Do not claim a validated 3D resource SDM.

## Actual fruit height extension
Hazell et al., Figshare DOI 10.6084/m9.figshare.30043075.v1, original `mwplant_with_fruit_means.xlsx`, sheet Ripe Only, archived artifact 15978184699 (workflow run 47628170522). 1,062 unique ripe-plant observations, 1,059 valid nonnegative ordered fruit-height intervals; 618 plants with strict two-word plant names, 90 distinct name strings (not synonym reconciled), 6 elevations. Aggregated actual fruit minimum/maximum heights, not tree height. Midpoints are interval summaries, not individual fruit heights; zero lower height retained as recorded. The published headline species/morphospecies count is not the number of strict binomials or raw labels. No crop quantity used because fruits were counted/estimated differently and interval distribution is unknown.

| Source | plant species with heights | matched food plants | matched bat species | exact bat–plant links | bats with >=3 matched plants | median coverage of documented exact fruit portfolio |
|---|---:|---:|---:|---:|---:|---:|
| PNG, Mt Wilhelm | 90 | 7 | 14 | 17 | 1 | 4.77% |
| Borneo, Shanahan 2000 fig crop interval data already in canonical DB | 42 strict names | 8 | 16 | 22 | 3 | 5.44% |

Food links limited to canonical explicit fruit category (not seed, flower or generic plant). 58 bats with 1,188 unique strict bat–plant links. These source-specific height envelopes are cross-region proxies, not same-site food fields. Some consumers do not occur in the resource survey region; no geographic co-occurrence inferred. Do not pool elevations/sites or claim a direct bat forecaster from these incomplete portfolios. Aggregated profiles, elevation tables and exact links saved separately; canonical DB untouched.

## Trait -> documented coarse order score
AfroBaT (DOI 10.6084/m9.figshare.23587260; paper DOI 10.1038/s41597-023-02472-w): 123 species, 45 genera, with at least one positive ordinal score in the five trap orders. The source codes 1 possible/occasional and 2 typical; possible phylogenetic imputation in source. Canonical extraction only provides positive entries, not true absences or consumed biomass. Deduplicate 3 identical order records with max (no conflicting entries). BatPest excluded: order suffix inconsistent with some taxa (e.g. Chinavia hilaris labeled Lepidoptera), requires source-taxonomy audit.

Fixed-ridge leave-genus-out cross-entropy against normalized smoothed ordinal vector (0.5 added to all five scores), species equal, matched complete cases:
| traits | species/genera | training-mean | mass only | full |
|---|---:|---:|---:|---:|
| mass, forearm, AR, WL | 76/35 | 1.54693 | 1.54397 | 1.54515 |
| peak, band, duration | 27/15 | 1.57962 | — | 1.57996 |
| mass, DIII, DV | 23/15 | 1.57468 | 1.56961 | 1.56506 |

Exploratory post-fit digit sensitivity: on the same 23 species, adding DIII alone to mass gives +0.00529 nats/species (12/15 genera), DV +0.00073 (9/15), joint +0.00455 (11/15). Joint genus-equal gain vs mass +0.00461, deletion of any one genus +0.00288 to +0.00645. DIII-alone vs mass holds at smoothing 0.1, 0.5, 1.0. Leave-family-out (7 families, 11 Vespertilionidae; four singleton families) joint +0.00906 and DIII alone +0.00823 vs mass at 0.5; joint vs mean +0.01250. Family-level support remains sparse; not an independent dataset. DV adds no stable improvement beyond DIII (genus/family-equal gains near zero or negative); no claim of independent role, and no causal diet preference. Gains small and against source codes that may contain imputed values, not measured intake. The relative DIII and DV inputs are existing union_total trait measures, not digit III/V ratio.

## Local insect-order resource bridge
Cistrone et al. DOI 10.1016/j.foreco.2026.124382, original mmc1/mmc2 from workflow artifact 16483420774. 20 plots, 40 trap rows, 23 insect taxa, 1,123 insects. All 920 plot-layer-taxon counts exactly reproduce canonical data. 80 plot-layer-night acoustic rows, 1,301 passes, 17 acoustic taxa/groups including unidentified. One trap per stratum and two nominal recorded nights per stratum. Trap height 1.00–1.31 m ground and 8.61–11.80 m canopy; recorder heights are distinct, not present as numeric plot-level column. Actual trap hours/recorder uptime unverified, no effort correction beyond nominal repeated design. Original paper already demonstrates trophic stratification; this is a separate prediction test using externally scored diets.

Primary eligible exact names with independent AfroBaT diet codes and activity in >=3 plots: Barbastella barbastellus, Nyctalus leisleri, Pipistrellus pipistrellus, 40 positive species/plot pairs, 19 held plots, 692 passes. The comparison conditional on a positive paired total predicts observed canopy pass fraction, not occurrence or abundance. Cross-region AfroBaT scores mean documented typicality, not quantitative local consumption. Equal score weight by plot and positive species pair. No independent forest holdout. Five order counts used after explicit taxonomic map.

| model | held-plot loss |
|---|---:|
| species intercepts + canopy openness contrast | 0.76283 |
| + total insect abundance contrast | 0.80783 |
| + documented diet-weighted contrast (without total) | 0.79327 |
| + total and diet-weighted contrasts | 0.81963 |
| + total and uniform-order contrast | 0.81414 |

Primary diet increment over total: -0.01179 nats, 9/19 held plots, delete-one-plot range -0.01281 to -0.00763. Exact mapping permuted over 3 taxa, 5/6 profiles tie/exceed observed gain (p=0.8333). Including cf. mystacinus (58 rows, 918 passes, 19 plots) does not reverse result; increment -0.00732 (24 permutations, p=0.7917). Pseudocount 0.1/0.5/1 sensitivity negative in both cohorts. Thus this test does not reproduce the added-value link beyond known species positions and openness. Insect groups, trap attraction, unobserved prey, microclimate and local dietary variation are not controlled by source codes.

Crossfit morphology-derived diet contrast against genus-held training-mean weight yields +0.00022, but relative to total alone -0.00284. Post-fit digit bridge on identical 3 species: diet predicted by mass+DIII+DV worsens vs training-mean (-0.00742), mass-derived (-0.00278), and total-only (-0.01020). No validated end-to-end trait -> order -> measured vertical resource -> use chain.

## Interpretation and next gate
Broad climate niche is a horizontal environmental constraint; within forests resource use can mediate vertical niches, alongside microclimate, vegetation, flight accessibility, competition and detectability. Neither climate-only SDM nor two vertical capture strata alone establish a volumetric niche. Retain PR154's separately positive documented tree/shrub result, but it measures coarse food-type links, not local fruit availability. This extension narrows the missing link: species-resolved independently observed diets and matched local/time resource profiles, not another broad food-type proxy. Need more independent forests and little/no transfer across arbitrary geographic food ranges. No full climate × resource model fitted, no new forest-level replications, no canonical edits or merge.

## Reproduction
From repo root, obtain source artifact ZIPs 15978184699 and 16483420774 through authorized archived GitHub workflow artifacts, name them respectively `15978184699.zip`, `16483420774.zip` in a directory. These were previously recovered in the repository's archived runs; no new source file downloads falsely attributed to this analysis. Source workbook SHA-256 and canonical input fingerprints in source_receipts.csv. Then:
```
OPENBLAS_NUM_THREADS=1 python analysis/measured_resource_heights_v1/run.py --artifacts /path/to/archives
OPENBLAS_NUM_THREADS=1 python analysis/measured_resource_heights_v1/digit_sensitivity.py
python analysis/measured_resource_heights_v1/validate.py
```
Raw source workbooks not re-uploaded; archive retains derived tables and results. Sensitivity is post-fit; plan and digit feature block frozen in two parent commits. Source SHA checks, numerical scores, counts, paired support and exact permutations independently validated. No new GitHub Actions run in this iteration; all computation completed locally using source files.
