# Regional observed niche expansion v1 — 2026-12-29

**Status:** New public sample-based data recovered and analyzed; not a global fully matched causal test. Stacked on #181, no parent data overwritten. Strongest new result is regional/context variation and a repeated diet breadth direction despite regional digit-measurement disagreement.

## 1. Raw food data and actual region blocks

252 usable food units: 156 individual fecal samples from 7 Montana bat species across 3 author-defined 5 km hubs, 96 pooled fecal samples from 3 Geneva-region Plecotus across 9 colonies. Two rank representations (order, family) of same food units, not 504 independent samples. Montana matches author geo/depth gate (156/234) exactly; all retained samples have assigned arthropod order and family occurrences. Diet composition = per-sample equal weight of detected unique taxa, then per-cell equal sample weight. No claim of prey biomass or choice relative to availability.
 
Within same genus, same region and season/year, minimum 3 units/species:
- Geneva: 9 pair-season contrasts, 3 species, 3 seasons. Mean Hellinger dissimilarity order .381, family .504; all survive min 5. Colonies do not contain both species, so this is **same broad region**, not same roost or location.
- Montana: 8 pair-region-season-year contrasts, 3 Myotis species; mean order .372, family .604; at min 5: 4 contrasts, order .349, family .637. Seven pair-time contrasts at same named capture site (order .353, family .585). These repeated species-pairs are not 8 independent phylogenetic contrasts.
- Same-species cross-region with identical season/year and >=3 samples: only E. fuscus, order .520 / family .700. Pooled-season 3 Myotis cross-region cases: order .268–.391; family .487–.533; cannot separate season. Do not claim within-species regional turnover exceeds interspecific divergence generally.

Sample-level Hellinger-transformed incidence composition, equal species-cell and block weights, same-genus valid blocks (>=3 samples/species and >=2 congeners/block). Partial variance (relative to other component; not additive):
| Study | n / taxa / blocks | Species given region-season-year (order/family) | Region-season-year given species (order/family) |
|---|---:|---:|---:|
| Geneva Plecotus | 96 / 3 / 3 | .101 / .083 | .117 / .167 |
| Montana Myotis | 65 / 3 / 6 | .038 / .035 | .186 / .264 |

Descriptive, no p-values: colony and species partly confounded in Geneva, region/time joint (not geography alone), no complete independent trait contrast in Montana: only M. lucifugus has both full digits in parent among relevant three Myotis. No acoustic-vs-digit partial model fit to these 3-species cohorts; rank inadequate. Region-specific sampling can remove real differences as well as confounding.

## 2. Local measured wings and repeated ecological direction

Germany Havelland sympatric Plecotus: 77 adult caliper measures (published means). P. auritus III 65.48, V 53.60 mm; P. austriacus III 68.48, V 52.68 mm. DIII difference (austriacus minus auritus) +3.00 mm; DV -0.92 mm. Existing global means +4.21 and +2.87 mm, respectively. **DV ranking reverses between local measurement and global compilation**; not proof of adaptive variation (method, sex, sampling and source may differ). The local III/forearm and V/forearm ratios are descriptive only; raw lengths cannot establish independent performance effects. Keep alternative local records rather than overwrite global values.

Same study: 43 vs 24 fecal pool samples and 5 vs 5 radio-tracked females. P. auritus has broader trophic breadth in spring (Levins 2.86 vs 1.70) and autumn (2.82 vs 2.10); in independent Geneva-region sample incidence profiles the same pair has effective prey-order counts 5.08 vs 3.88 spring and 3.88 vs 2.25 autumn. Same directional difference under different diet measurement protocols; not comparable absolute scales. German P. austriacus utilizes larger horizontal activity areas (2828 vs 545 ha), not a vertical metric. Candidate distinction between movement and resource breadth, not independent finger mechanism.

Additional measured records: 96 N. noctula individuals with both digit sums checked against proximal/medial/distal and metacarpal components; 116 C. perspicillata records of DV and III phalanges only (no III metacarpal). Neither supplies a new complete congeneric contrast. 
Panama Molossus: 6 M. coibensis / 3 M. molossus tagged bats, 59/30 explicitly labeled search-sII pulses. Equal-individual mean end frequency 32.41/34.37 kHz; bandwidth 5.35/5.05 kHz; start 37.49/39.68 kHz. End is not peak and excluded from peak models. No local food/height/digit complete bridge.

## 3. Actual vertical observation under different effort gates

Nouragues processed Bats.csv has 156 hour-by-tower bins with both above/below rows against existing 124 strictly gated bins for six exact species. New sensitivity: 32 additional paired bins = 192 species-hour rows, not 32 new independent forests. All 124 existing bins align; 44 species-hour rows have different lower detection counts, upper counts match; raw published processing is not assumed strict equal sampling effort. Use strictly gated frame as primary. In tower-calendar-date paired contrasts with each species >=10 total acoustic passes:
- Peropteryx macrotis minus P. kappleri upper share mean +.128 (8 dates) strict, +.144 (8) published paired-bin sensitivity.
- Saccopteryx leptura minus S. bilineata +.046 (10) strict, -.027 (15) published sensitivity. Direction changes with detection frame; no robust universal rank.
These are acoustic activity, not flight occupancy, no localization. Two congeneric pairs in one forest; repeated dates do not add rank. No new independent full local vertical dataset, and no height-specific prey availability.

## 4. Conclusions and explicit remaining blockers

The additional data show local dietary divergence within congeners and stronger context/time-associated variation, while the regional DIII/DV measurements can disagree with compiled rankings. The new evidence does not yet establish separate digit/acoustic effects on food and vertical niches. Evidence table: 30 source-region-species rows, not 30 independent species; complete local digits+local acoustics+local fine diet+local vertical = 0. Germany joins measured wing+diet but not vertical; Geneva and Montana provide fine-diet replication; Panama local measured search acoustics; Nouragues paired height. No predicted substitutes for missing measured traits. Priority: measured full digit lengths of M. evotis, M. volans, M. thysanodes, and M. coibensis, exact source-region acoustic and vertical joins, independent forests. For global analysis use a hierarchical measurement model with source-region covariates, not species-level substitution with a pooled mean. No claim of causal independent functional axes.

## Reproduction
python fetch.py (byte hashes verified), python analyze.py, python validate.py, sha256sum -c OUTPUT_SHA256SUMS. Local analysis executed twice; all CSV hashes identical. Source raw files fetched and checksummed, source files not republished in this PR. Output archive is deterministic gzip/tar (contents include the full derived CSV set).
