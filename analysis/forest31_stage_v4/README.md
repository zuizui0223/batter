# Forest31 v4: Why a shared resource pool does not produce observed vertical niche partition

**2026-12-29; extends PR193 commit 7e5d7902ab4682e52ee34920e0f20e4cc3573a40.** Exploratory extension; fixed 31-forest frame; no change to #192 primary documented-diet conclusions. Three questions: whether sensory and post-encounter behavioral constraints can be distinguished experimentally; how much vertical sorting the current physical opportunity indices generate given identical resources; whether an experimentally measured food cue creates a larger resource-specific separation.

## 1. Direct behavioral stage evidence

Trawling bats exploit an echo-acoustic ground effect (2013), https://doi.org/10.3389/fphys.2013.00065. Published Figures 2–3 provide attack and conditional correct-target rates by individual, surface and target height. Printed denominators transcribed, bar heights independently converted to integer numerators; 83 plotted bars reproduce the transcribed integers (maximum count rounding residual <0.19). Fig2 labels must denote trial totals (nonzero labels on zero-height bars); Fig3 labels denote executed attacks. Plotted numbers sum to 348 lab and 221 field trials, whereas article text reports 347 and 218; use explicitly FIGURE-derived counts, do NOT silently alter them or claim exact raw data. Fig3 shows only 20/35/50 cm and 295 laboratory attacks (197 correct), whereas pooled text reports 313/206; no guessing 10cm correct-target outcomes. Field individuals not distinguishable. Reconstructed cell aggregates, not original raw trials.

Correct-target action rate = attack initiation per defined trial × correct target conditional on attack. Initiation conditional on a defined trial is a detection/decision proxy, NOT an unconditioned detection probability. Correct target is not final prey capture. The two-factor symmetric difference decomposition is algebraic, not mediation. Field water vs grass:

| Height | attack water | attack grass | correct given attack water | correct given attack grass | correct action water vs grass | upstream component of reduction |
|---|---:|---:|---:|---:|---:|---:|
| 20 cm | 28/28 | 6/25 | 24/28 | 5/6 | .857 vs .200 | .642 of .657 (97.8%) |
| 35 cm | 29/29 | 15/22 | 24/29 | 10/15 | .828 vs .455 | .238 of .373 (63.7%) |
| 50 cm | 24/24 | 23/23 | 21/24 | 17/23 | .875 vs .739 | 0 of .136 |

At 20 cm the field disparity is principally in initiation, not target discrimination among attacks. At 50 cm all the descriptive gap is downstream of initiation. Lab paired individuals and native conditions retained separately (five individuals). No cross-species wing causal test or inference to forests. The centimetre-scale experimental clutter cannot be assigned to GEDI PAVD. Do not directly transfer experimental probabilities to 3D forest voxels. Actual moth capture outcome from #193 is a separate endpoint and source.

## 2. Common resource counterfactual: physical accessibility is not enough

Freeze all 15 forest31 fruit guild taxa with complete peak frequency/wing geometry (#193). Use independent local candidate plant records with existing support gates, height distributions and diameter, without ANY external diet centroid or local capture in constructing surfaces. Source availability is plant presence/count proxy, not measured ripe fruit abundance. 31 x15 registered targets per panel, 285 modeled columns (15 taxa ×19 forests, 15 km), 225 at 5 km, 105 named counts. Four arms on identical plant support: resource only (common allocation by design), acoustic, wing, joint. #193 equation/parameters reused (fruit target-size and source-level scenarios, unknown width 20 mm, 0.5 mixed acoustic channel, nominal threshold 20 dB where ABR unavailable); retained resource mass below 30m tracked. Climate × normalized vertical distribution and distinct unnormalized resource-stage index exported. No use of height responses in construction.

15km: 204 observed captured species pairs from 17 forests (201 non-tied observed); median observed |upper-share gap| = .272658. Median modeled |gap|: acoustic .000296, wing .001553, joint .001813. Directions on non-tied pairs: 50.2%, 55.2%, 57.7% (dependent pair summaries, not IID tests). Same resource alone gives zero species differentiation by definition. Across eight fixed scenarios, including 5× stronger wing obstruction coefficient, joint median gap ranges .000859–.018422 vs observed .272658. Five km and named-count panels remain far smaller than observed. **Scale failure of this representation**, not evidence echolocation or wings have no ecological effect. Missing sensory/mechanical calibration, true food quantities and mismatch of relative canopy split vs survey strata are limitations.

Exact common support with #193 documented diet (173 pairs /17 forests): median modeled |gap| .079700 from documented food alone vs .002477 from this joint same-resource trait model; direction 70.5% vs 58.4% (ties included denominator). Equal-forest medians of median gaps: observed .30749, documented diet .08999, joint same-resource .00576. Shared forest data, NOT independent replication of #192. No true causal proportions.

## 3. Actual fruit sensory cues add a missing route

Parolin et al. (2015) https://doi.org/10.1590/0001-3765201520140519, published Table I: 923 foraging attempts across eight A. lituratus and six C. perspicillata, four repeated attraction pairs (not 923 independent animals). Oil versus oil is primary identical-format sensory assay: A. lituratus Piper hispidum/Ficus insipida 9/30; C. perspicillata 87/65. Relative odor-attraction weights 23.1%/76.9% and 57.2%/42.8%. Not fitted from wild diet or vertical use; **relative attempt weights**, not probabilities of detection.

Apply weights to independent local resource-height profiles, only two tested plant species as primary, and both must exist. Three 15km eligible forests with both exact plants; only RioDoce with both bat species observed. In single matched forest upper-share separation (Artibeus minus Carollia): physical acoustic×wing .02395, odor only .26682, all .29655, observed .70838. Common food baseline zero. Separate genus extrapolation sensitivity (NOT validated cue transfer to untested plants): eight observed paired forests with both Ficus/Piper genus records at 15km. Observed direction Artibeus above Carollia in all eight. Oil-oil weights alone same direction in 8/8, median predicted gap .18187; physical access alone 7/8, median .01285; jointly 8/8, median .21840. Four assay variants and pooled attempts all yield positive odor-derived gap on these eight. At 5km four paired forests, named counts one; not independent data. Exact and genus arms never pooled. Restricted two-resource pool, neither resource completeness nor global trait-to-diet model. Choice may represent attraction, learning or other stages, not just detection; acoustic×odor multiplication is a scenario, not calibrated integration.

## 4. Within-genus scent and food portfolio

Original Santana et al. GitHub release V1.0, https://doi.org/10.5281/zenodo.5068213: 22 Piper plants ×249 VOC compounds, three Carollia species diet shares (66 plant×bat values), abundance for 19 plants; source tree included. Reanalysis of existing finding, not independent experiment. On 19 plants, mean diet share positively associated with compound richness after controlling source abundance (partial rank r=.665, residual permutation nominal p=.0046, all leave-one plant .596–.735); source phylogenetic GLS with fixed lambda 0/.5/1 preserves effect, standardized rank beta .656/.689/.729 (nominal p .0026/.0047/.0095). Secondary scent metrics and contrasts exploratory, multiple comparisons. Plant abundance not contemporaneous for every record. Shared diet overlap 0.752–0.854 across three congeners. Only FOUR exact plants in 15km Forest31 resource database (19 site×plant matches in 11 forests). No missing compounds imputed and no transfer of scent coefficients to unmeasured plants. Sensory resource trait evidence, not bat olfactory morphology.

## Boundaries / run

Positive: real cue-specific behavior and stage-specific performance can differ with identical resources and treatment; independent odor weights produce larger vertical sorting in a limited matched test. Negative: current acoustic/wing geometry with common food cannot generate observed vertical spacing. Next evidence: multispecies independently measured sensory detection and actual capture conditional on detection, coupled to measured prey density and near-prey clutter by forest layer. No comprehensive contemporaneous multilayer resource inventory newly acquired. No generalization from single-species trawling or two-species cue assay. 

From repo root:
- python analysis/forest31_stage_v4/analyze.py
- python analysis/forest31_stage_v4/robustness.py
- python analysis/forest31_stage_v4/validate.py
- optional published figure re-digitization: python analysis/forest31_stage_v4/digitize.py RAW_DIRECTORY (download figure URLs listed in source receipts; Pillow).

Python numpy, pandas, scipy. No new downloads needed for analysis. All sources and parent hashes documented. No merge to main.
