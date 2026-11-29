# North American acoustic observations and mapped regional strategy composition

A global climate-analog model trained on the five other regions and calibrated with independent North American map blocks predicted the functional composition of the detected BatAMP species more accurately than a target-region map mean in all 13 sampled coarse blocks. The acoustic species list was narrow: 93.9% of its block-weighted detected strategy mass was assigned to invertebrate diet × source stratum A. This is an external comparison against recorded species labels, conditional on surveyed locations and the matched trait roster.

## Original two-grain test and supported secondary test

The first, prospectively fixed two-grain observational test had a support stop. Of 411 matched survey units in 76 cells, 409 units monitored at least five of the 234 mapped-roster species for equal numbers of nights. At least 80% of each cell's locally mapped roster was monitored in 308 units. Fourteen had no detections; the normalized detection composition was available for 294 units in 203 sites and 69 cells. In these units, 23 species were monitored and 19 detected. They represented five and three distinct species-level strategy profiles, respectively. At the fine 5 × 5 native-cell grain, the five original map folds contained 17/0/10/37/5 survey cells over 24 blocks. One fold had no survey cells. The 10 × 10 grain contained 17/7/16/23/6 cells across 13 blocks. The original all-fold, both-grain validation remains unsupported.

After inspecting those support counts, the coarse-only comparison was specified in commit df83eec0be156aaab371fa7bd3013be0a6c59f34 before inspecting any observational model scores. The predictor and mapping folds, observation sample and weights remained fixed. The North America archive-wide mapped A/T scores were reproduced from the original raster and trait sources at both grains before scoring the external observations. Survey records were kept out of predictor training and calibration. Provenance overlap between historical range expertise and individual survey programs cannot be ruled out.

## Model comparisons on the same sampled footprint

T is the mean in the target region's original disjoint **map** calibration blocks. A adds the source-trained climate analog, shifted to match the same mapped calibration mean. Within each observed site/source/type/month the menu represents equal counts of reported monitored nights, which need not be the same calendar nights. Within each retained unit the response is the mean reported strategy of species detected at least once. Units are averaged within sites, sites within cells and cells within blocks. The monitored-menu control averages over all species in the unit's eligible monitored list. Local potential assemblages in the same cells supply the mapped comparator.

| Coarse-grain outcome | MSE T | MSE A | Relative error reduction | Blocks with lower error | Gain after any one block omitted |
|---|---:|---:|---:|---:|---:|
| Detected BatAMP species | 0.147432 | 0.088730 | 39.82% | 13/13 | 0.05229–0.06344 |
| Monitored species list | 0.092829 | 0.059092 | 36.34% | 9/13 | 0.02655–0.03804 |
| Mapped potential assemblages | 0.096934 | 0.063314 | 34.68% | 10/13 | 0.02418–0.03914 |

The paired difference in absolute improvement (detected gain minus monitored-menu gain) was +0.02497 squared-error units, positive in 10 of 13 blocks and tied in three. The mean after deleting one block ranged from +0.02075 to +0.02705. This checks how detections departed from the local monitoring menu in the direction of the climate adjustment. The species list alone also exhibited a large gain and acoustic detectability may vary by species, habitat, recorder, or protocol. No inference about true absences, functional composition of unrecorded species or causal filtering was made.

The block-weighted fractions of functional composition assigned to invertebrate diet × A were 93.92% for detected species, 85.32% for the monitored lists and 85.08% for the mapped assemblages. Results describe a low-dimensional, insectivore-dominated observation portfolio in sampled North American cells and do not test the full diversity of the worldwide diet-by-stratum portfolios.

## Reproducibility

The design was fixed at 9e0885cc1b3658d97c210fa19c9fb6a29476b1d9. The primary support file is archived at a113dc49e9a3015a0cffcc3e2902a09e356dc67a. The secondary execution used code 91d6404f73ba34a2069f48b078ef4305ef054896. ZIP SHA-256 values are 96199a993be00b18298e0dabde55abcf10ae696ee858ba9f3aba6088fe6bf274 and 6ab90aebf830a7b00e9c6882d5376dc4a892bf14b28d23cd48b767598980ccc6. Both passed file integrity and ZIP verification. The two machine-readable result files and their scripts are in this directory.

[Primary run](https://github.com/zuizui0223/batter/actions/runs/46240467678) · [Secondary run](https://github.com/zuizui0223/batter/actions/runs/46240699395) · [BatAMP source and rules for interpreting positive records and non-detections](https://github.com/astutespruce/batamp-viz/blob/15e2bf60d63aea0246fcec178ebd152b4164f367/analysis/README.md)
