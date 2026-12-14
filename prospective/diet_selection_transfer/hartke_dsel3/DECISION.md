# DSEL3 decision: Plecotus diet history and contemporaneous resources

Date: 2026-12-14 (Asia/Tokyo). Status: completed and independently checked.
Pre-score protocol commit: `6485af0fb5e4190126170d02c3a152dee4b4dade`.
Executed analysis SHA256: `384d69308eb0256b8578b246a2e2563f5dbd43b71d021c7f19c8fab76ae92cf7`.

## Decision

Earlier diet observations predict later guano taxon-detection composition substantially better than the contemporaneous Malaise-trap profile alone. The loss-aligned diet-history model H reduces squared Hellinger error by **58.1908% relative to A**, winning in all three colony means and all eight future test contexts. Arithmetic diet history D and last-observed diet L also beat A in all three colonies and all eight contexts, reducing error by 55.9030% and 52.6138%, respectively.

The same colony's diet history also improves on other colonies' past diet: **H versus P reduces error by 13.5498%**, with three of three colony means and six of eight contexts favoring H. This is evidence that colony-associated history is useful. It does **not** identify a colony effect separate from bat species or geography: P includes the other bat species, and species are segregated among colonies.

The incremental value of contemporaneous measured resources is not established. The selection-corrected current-resource model S improves on D by only 0.4015% in the aggregate, but is **5.0483% worse than H** and **7.0430% worse than S0**, which applies the same learned correction to past mean resources. S fails the frozen requirement to beat D, H, L, M and S0 both overall and in every colony. Preserve the positive history results and this boundary together. Do not interpret failure of this particular resource correction as absence of prey choice or absence of biological resource effects.

## Frozen design and support

- Source: Hartke et al., article [10.1002/ece3.73509](https://doi.org/10.1002/ece3.73509); processed data [10.5281/zenodo.17831245](https://doi.org/10.5281/zenodo.17831245).
- Primary endpoint: relative taxon-detection composition across **335 fixed family categories**, including an unassigned family within Hymenoptera. The universe comes from all 3,623 source taxa, not only shared diet/trap detections. Binary detections are not insect counts or biomass.
- Primary support: **17 paired colony-rounds, 155 EP single-pellet samples and 180 complete-night trap bottles**. BE7 lacks 04–06 and is excluded. WI has guano without matched traps and is excluded explicitly.
- Test support: **3 colonies and 8 future colony-rounds**: BE5–6, FL5–7 and NP5–7. Rolling fits use at least three eligible earlier rounds. Each target's diet is held out from all models; other-colony model P also uses only earlier rounds.
- Each physical trap site and night bin receives equal effort weight before closure. Losses are averaged equally over test rounds within a colony and then equally over colonies. Current traps are collected during the held interval: this is conditional held-diet prediction, not a forecast available before that interval.

## Primary prediction errors

Lower values are better. H2 is squared Hellinger error; TV is total variation. All nine models share the same test contexts.

| Model | Definition | H2 | TV |
|---|---|---:|---:|
| U | Uniform composition | 0.814992 | 0.953068 |
| A | Contemporaneous resource profile | 0.699607 | 0.865964 |
| D | Mean earlier diet | 0.308505 | 0.467617 |
| H | Hellinger centroid of earlier diet | 0.292500 | 0.469165 |
| L | Last observed diet | 0.331517 | 0.478561 |
| M | Equal mixture of A and D | 0.430306 | 0.618989 |
| S | Current resources times learned historical correction | 0.307267 | 0.513638 |
| S0 | Past mean resources times the same correction | 0.287050 | 0.474358 |
| P | Hellinger centroid of other colonies' earlier diet | 0.338345 | 0.525717 |

### Colony-level boundary

Percentages below are reductions in H2 relative to the named comparator, computed from each colony's mean loss. These are descriptive comparisons, not independent population estimates.

| Colony | Species | Test rounds | H | S | S0 | H vs P | S vs S0 |
|---|---|---:|---:|---:|---:|---:|---:|
| BE | P. austriacus | 2 | 0.212494 | 0.171435 | 0.188064 | +21.5917% | +8.8419% |
| FL | P. austriacus | 3 | 0.277329 | 0.259264 | 0.261050 | +9.8248% | +0.6844% |
| NP | P. auritus | 3 | 0.387677 | 0.491101 | 0.412035 | +11.1811% | −19.1890% |

Current resource correction helps BE and FL in colony-average H2 but worsens NP. There is only one paired P. auritus colony, so this pattern cannot identify a species-specific mechanism. TV is less favorable to S: S is worse than H and S0 in two of three colony means.

## Prespecified sensitivity results

All ten settings were fixed before scoring; no settings were chosen by their outcome. Family resolution remains primary. Across all **nine family-level settings, S has higher aggregate H2 than S0**.

| Setting | Future contexts | H | S | S0 |
|---|---:|---:|---:|---:|
| Primary | 8 | 0.292500 | 0.307267 | 0.287050 |
| Smoothing 0.01 | 8 | 0.290980 | 0.314883 | 0.288210 |
| Smoothing 0.05 | 8 | 0.298823 | 0.302004 | 0.294973 |
| EP plus pooled SP | 8 | 0.271091 | 0.275421 | 0.260245 |
| Equal closed-sample compositions | 8 | 0.312177 | 0.317763 | 0.297134 |
| Five common night bins | 9 | 0.292383 | 0.341296 | 0.305479 |
| Identical physical sites across each fold | 7 | 0.305698 | 0.358677 | 0.288320 |
| Fixed early rounds 2–4 to late rounds 5–7 | 8 | 0.324923 | 0.324655 | 0.310287 |
| Flagged nonprey labels excluded | 8 | 0.292184 | 0.307178 | 0.286958 |
| Order resolution, 34 categories | 8 | 0.109663 | 0.106504 | 0.112515 |

The common-site sensitivity recomputes both historical and current resources using each fold's unchanged site intersection. FL7 has no such intersection and is excluded rather than rescued by dropping earlier training rounds. The common-five-bin sensitivity adds BE7, so it evaluates a different target set.

At order resolution S improves H2 over H by 2.8805% and over S0 by 5.3421%, but only two of three colony means favor S, and TV does not beat H. The small fixed-early/late advantage of S over H is 0.0825%; S still loses to S0. Neither result replaces the primary family endpoint or passes the frozen incremental-resource gate.

The taxonomy-only exclusion sensitivity removes Ischnopsyllidae and the exact label Demodex folliculorum. It removes nine detections from nine source samples: one retained FL4 EP sample and eight WI samples already outside the paired analysis. Support is unchanged; the label universe becomes 333 families. This is not comprehensive decontamination and does not establish that each flagged detection is contamination.

## Source discrepancies retained

- The supplied processed matrices contain 3,623 total taxa and 2,534 night/guano taxa, versus 3,483 and 2,382 in the publication. Excluding WI leaves 3,613 and 2,523, so WI alone does not reconcile the discrepancy. Use the inspected deposited matrices; do not silently alter them to match printed counts.
- Metadata prose gives 2024, whereas explicit round dates and the article give 2022. The analysis uses ordinal rounds and imposes no date correction. Processed matrices contain rounds 2–7; metadata's round 8 is not reconstructed.
- Metadata describes SP pools of five pellets; the article states five to ten. Each SP pool is one sample in the sensitivity, never several independent bats.
- WI retained guano has no corresponding successful traps. Missing sites or bins are not zero availability.
- Source retrieval used standard HTTP Range responses: 288,695 bytes and eight extracted ZIP members with verified member CRC. The full 4.4 GB ZIP was not downloaded and its full-file MD5 was not verified. Exact analysis input SHA256 hashes are in the protocol and result receipt.

## Verification and interpretation limits

Independent direct-source reconstruction passed without importing the main implementation: all 3,015 FL5 model/category probabilities matched exactly, H2 maximum difference was 1.11e−16, and TV matched exactly. All 17 primary diet/resource context vectors matched. All 80 evaluated folds and 909 training memberships were time-isolated. Common-site training resource values (8,710) and target values (2,345) matched exactly, and FL7 was correctly excluded. See [review/REVIEW.md](review/REVIEW.md) and [review/comparison_checks.json](review/comparison_checks.json). A separate reporting script reconstructed all 90 summary rows from the 720 context/model scores, with maximum differences 2.22e−16 for H2 and 3.33e−16 for TV. These are implementation checks, not additional ecological replication.

Three colonies in one short seasonal sequence do not support a universal transfer claim or population-level inference. Repeated pellets are not identified individual bats; later rolling folds share training history. Malaise traps and guano have different detection and ecological sampling processes, and an arthropod DNA detection does not prove direct ingestion. The source-level taxonomic dictionary is fixed, so this is not open-vocabulary validation. Species, geography and colony are confounded. There are no individual-diet, height, vertical-niche or causal prey-preference claims.

The publication already reports diet and time-of-day associations; the present contribution is the explicitly held-out predictive comparison. Keep the completed Ghana DSEL1B and Wray DSEL2 stages frozen. No models, thresholds, taxa, support gates or endpoints were changed after DSEL3 scores were inspected.

## Records

Exact compact outputs are in [results/](results/): `result.json`, `summary_scores.tsv`, `colony_scores.tsv`, `comparisons.tsv` and `setting_support.tsv`. Full source data, memberships, profiles, learned parameters, predictions and reporting/descriptive tables belong to the saved DSEL3 data/result deliverable. `analyze_hartke.py` is the executed analysis; `report_and_plot.py` only recomputes and plots saved losses. `descriptive/derive_description.py` produces explicitly post-score descriptions and fits no new model.
