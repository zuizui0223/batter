# Wing digit proportions and echolocation bandwidth predict vertical allocation in forest bats

Research article draft 1 • 23 December 2026 • Retrospective analysis

## Abstract

Can functional traits recover a missing vertical dimension when observations of a species are unavailable? We combined the ratio of third to fifth digit length and search-call bandwidth with paired lower- and upper-stratum records for 41 bat taxa across 25 forests. Holding out entire forests, the joint model reduced mean absolute error in upper-stratum share from 31.1 to 25.6 percentage points for captures and from 32.3 to 18.2 for acoustic activity. Gains persisted when each focal species was also withheld. Digit proportions alone recovered most of the gain for captures, whereas bandwidth alone slightly exceeded joint performance for acoustic activity. Capture histories from other forests predicted captures better than both traits together. We projected the capture model onto mapped horizontal scores for 18 species. On the four forests with at least three matched mapped taxa, adding the two traits did not improve predictions of joint species and stratum composition. Functional traits offer information about vertical allocation for species lacking observations, with limited evidence for improving community maps.

## Introduction

A horizontal range map places two species in the same forest even when one is repeatedly encountered near the ground and the other high above it. Reconstructing their vertical distributions raises two questions. Can the ordering of species be predicted from their traits? Can those traits also predict how much of the observed activity or capture intensity falls in each layer? A correct ordering alone permits many different degrees of vertical overlap.

Wing digit proportions describe part of wing geometry. Echolocation bandwidth describes a different aspect of how bats interact with their surroundings. Narrower search calls and relatively longer third digits might each accompany greater use of open upper strata. Their information may overlap, especially where both traits track the same foraging strategies. Call structure can also affect the probability of acoustic detection at different heights.

An earlier analysis of this archive across 34 landscapes estimated a negative association of call bandwidth with vertical rank in aerial insectivores and a positive association of digit ratio with rank in phyllostomids. The estimated guild contrasts were uncertain (bandwidth P = 0.46, digit ratio P = 0.13). We therefore ask how much each trait contributes to prediction under matched sampling, without assigning an exclusive predictor to either guild. We compare transfer to a withheld forest with the harder case in which all records of a focal species are also removed. Finally, we examine whether individual allocation gains persist when horizontal and vertical scores are combined.

## Methods

### Data and endpoints

We screened the 31 Tier A landscapes of BatVerticalDB v24. We used paired, effort-resolved records, kept pooled Madre Selva instead of overlapping subpanels, and excluded duplicated species-layer keys and incomplete pairs. We retained taxonomic matches to both traits following the archived current-name and Eptesicus mappings. We excluded high-duty-cycle groups as defined in the prior bandwidth analysis because narrow constant-frequency calls can serve a different sensory strategy. Measurements are log D3/D5 and log search-phase bandwidth in kHz. The ratio draws on the European identification key and archived digit measurements from multiple protocols. It is a digit-length ratio, not an isolated phalanx length. Call data derive from the Collen compilation via Castro et al. (2024). These species values do not measure local individual variation.

For counts U and L and positive layer efforts eU and eL, the response was q = (U/eU)/(U/eU + L/eL). We required at least five total records for each species in a panel and two eligible species per panel. We analysed captures and acoustic activity separately. Both are observation-based proportions. Nets and microphones sample different processes and their layer heights differ among sources.

### Transfer tests

We fitted separate fractional logistic regressions with intercept only, either trait, or both. Predictors were standardized across unique training species. Each forest contributed unit weight divided equally among panels and then among species. The objective was summed weighted binary cross-entropy with a 0.05 times squared slope penalty. A history comparator averaged same-species shares over other forests after averaging panels within forest, falling back to the training intercept when unavailable. We also report an exploratory equal mixture of history and joint predictions.

For each forest we removed every panel from that forest before fitting. We also removed each target species from all training forests in a second analysis. In this second analysis each species has a different training set, so we report absolute error only. We averaged within panels and then forests. Rank accuracy scores non-tied observed pairs, awarding half credit for predicted ties. We resampled paired forest scores 10,000 times to describe uncertainty. Intervals are conditional on this set of species and overlapping training folds. We repeated analyses at thresholds of one and ten records and separately within the dominant family of each method. All comparisons are exploratory. The source archive informed predictor selection before these tests.

### Spatial projection

For each mapped species s we partitioned its archived horizontal score H(s,x) into H(s,x)(1−q_s) and H(s,x)q_s. We used the legacy horizontal field retained in MD-SDM2 to align with the frozen forest scores. The field is a relative suitability index. The vertical model uses fixed species traits, so the share for one species stays constant across space. Variation in community layer profiles arises from changing horizontal weights and taxonomic support. We retained missing support as missing and checked that layers sum to H. The grid uses 17,007 locations nested within 481 horizontal parent cells.

We evaluated composition separately with held-forest vertical predictions and fixed horizontal scores. We normalized H over the observed matched roster, required three matched species, and compared predicted and observed species-by-layer masses using total variation distance (half the summed absolute difference). Observed masses use effort-adjusted rates. We also supplied uniform weights and, diagnostically, observed pooled intensity. This evaluates the vertical component conditional on roster and horizontal inputs. It does not independently test the horizontal range model or predict local absences.

## Results

### The two traits contribute unequally to prediction

The matched sample included 111 capture records at the species-panel level (24 taxa, 18 forests) and 46 acoustic records (21 taxa, nine forests). Four species and two forests appeared in both methods. Of the capture rows, 101 represented phyllostomids. Of the acoustic rows, 35 represented vespertilionids.

| Predictor | Capture error (pp) | Acoustic error (pp) | Capture order (%) | Acoustic order (%) |
|---|---:|---:|---:|---:|
| Common share | 31.15 | 32.30 | 50.0 | 50.0 |
| Digit ratio | 26.33 | 25.64 | 74.5 | 60.9 |
| Bandwidth | 30.39 | 17.92 | 58.8 | 62.8 |
| Both | 25.60 | 18.25 | 74.2 | 62.8 |
| History | 22.71 | 23.95 | 72.8 | 74.0 |

The joint model improved on the common share in 14 of 18 capture forests and eight of nine acoustic forests. Mean improvements were 5.55 percentage points (forest bootstrap 95% interval 2.89 to 8.24) and 14.06 (7.84 to 20.26). The additional gain over digit ratio alone in captures was 0.73 points (−0.04 to 1.56). In acoustic records, adding digit ratio to bandwidth increased error by 0.33 points. Full-data standardized slopes for digit ratio and bandwidth were +1.19 and −0.48 for captures and +0.03 and −1.28 for acoustic activity.

In phyllostomid captures alone (19 species, 18 forests), joint error was 24.95 points versus 25.96 for digit ratio alone. This exploratory increment of 1.01 points (0.19 to 1.84) is small. In vespertilionid acoustic data (14 species, five forests), bandwidth alone yielded 21.58 versus 22.47 jointly. Neither subset separates family effects from method effects.

### Transfer without species history

When both the forest and focal species were withheld, joint error was 26.14 versus 32.29 points for the common prediction in captures and 18.60 versus 32.74 in acoustic activity. These gains persisted despite the absence of focal-species observations. At ten records per species-panel in the ordinary forest holdout, joint errors were 25.62 and 19.18 points, respectively.

### From allocation to community composition

The spatial product contains 257,173 supported species-location combinations for 18 taxa. No location supported all 18. Four forests with 19 mapped species-panel rows qualified for the matched test. Mean total variation was 0.404 with a common share, 0.403 with digit ratio, 0.401 with bandwidth, and 0.406 with both. With observed pooled intensity supplied to the joint model, error fell to 0.266. The wider evaluation including an additional unmapped taxon retained six forests and produced 0.443 versus 0.425 for common and joint allocation. Changing the roster also changed eligible forests, limiting direct comparison.

![Held-forest performance and two-layer projection](figure.png)

**Figure 1.** Mean absolute errors for capture and acoustic activity (A, B). Orange bars remove the target species as well as the forest, so history falls back to the common share. Lower and upper relative scores for *Carollia perspicillata* (C, D) use identical horizontal support and the same colour scale. Blank areas lack mapped support. Scores within a parent cell repeat at native locations.

## Discussion

The strongest use case is estimating vertical allocation for a species that lacks local or historical observations. For captures, observations of the same species elsewhere retained information beyond these two traits. In acoustic data, bandwidth predicted the magnitude of upper activity better than history, while history recovered more pairwise orderings. Predicting position and predicting separation therefore favour different sources of information.

The method contrast cannot establish a sensory versus locomotor division among guilds. Most captured species belonged to one family, and call bandwidth may affect recording distance and identification. Different digit measurement protocols, selective trait coverage and the inclusion of low counts further constrain interpretation. The separate prospective phyllostomid test has yet to acquire an eligible independent dataset.

The spatial projection makes the limitation explicit. Species-specific allocation cannot repair errors in relative horizontal weights. Even a perfect ordering can coexist with an inaccurate community composition. Evaluating forest-dependent allocation will require matched vegetation measurements and replicated, effort-resolved sampling to separate variation in detection from local shifts in use. Current maps describe two survey strata and cannot support inference on continuous flight altitude.

## Data and citations for completion

The accompanying README links the frozen data sources, prior rank models, validation tables and map archive. Source provenance is retained in the repository. Author list, full bibliographic reconciliation, source-specific reuse statements and journal formatting remain open before submission.