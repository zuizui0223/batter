# Functional prey niche: study-level ecological structure (2026-12-29)

Stacked on PR172 (ee012298106d678226e1210b8aac39eb0f66db60). PLAN.md was frozen in ad6b797fedd70f81f2dd70c8f9dd8c89fa34e5b4 before association/randomization results. The question is ecological structure, not held-out prediction. Use incidences of recorded taxa, not prey abundance, biomass, availability-conditioned selection or encounter/attack probabilities. Distinct studies are not necessarily independent populations, matched forests or times.

## Inputs and coverage

4,611 deduplicated unit-bat-prey-order exact links; 78 bats, 66 studies, 2,439 prey name strings. Exact source-order gate for trait joins. Not all names have globally accepted synonym mapping. European primary analysis: original Andriollo/Bourlat and BatPest study-country fecal DNA. Original Montana and China and non-European BatPest are broad sensitivities using the NW-European species intersection, not a representative global trait panel. Europe BatPest match: size 606/1374 links, dispersal 276/1374, nocturnal descriptor 517/1374; original European data size 615/1228, dispersal 186/1228, nocturnal descriptor 537/1228. The initial loose BatPest match (151 prey, 51 bat species) is not the strict cohort. No NH hashed OTUs in exact profiles or order table (departure from the order-only NH plan; no taxon-level trait imputation). AnimalTraits actual mass: 932 arthropod observations, 364 species in downloaded subset; zero eligible diet profiles (3+ matched prey, >=25%). Do not infer mass from mixed size measures.

## Main ecology result: repeated realized diets

Primary size: 42 profiles, 10 study-country units, 23 bat species; 9 repeated bat species, 34 cross-study pairs. Mean Jaccard dissimilarity of classified prey sets 0.886 (within-unit profile reallocation null 0.922; descriptive one-sided P=.007; not adjusted for taxonomy tests). Order dissimilarity 0.133. Mean absolute relative-size percentile difference .092 vs .107 null (14.2% reduction; P=.211, Holm=.633). Dispersal 19 profiles, 5 units, 13 species; 7 pairs/5 repeated bats, 3.2% reduction P=.466; diel 30 profiles, 8 units, 16 species; 23 pairs/7 repeated bats, 4.6% reduction P=.416. Primary functional conservation not established.

Completely disjoint prey lists (secondary; reselect subgroup in every permutation): size 6 pairs/4 bats, .038 vs .148, 74.3% smaller, P=.002; genus-restricted .038 vs .076, P=.034. This is intriguing but small, exploratory and not robust to strict coverage (only 1 pair; difference .091 vs .084). Lepidoptera-only size secondary P=.147 for disjoint pairs (5 pairs/3 bats). No claim general size conservation.

## Predator traits vs realized prey

Low-duty subset (family/species proxy, not measured duty cycle), complete finger, peak and mass, within-study centered simultaneous regression, equal unit weights, joint family-blocked species trait shuffle, no phylogeny. For size 33 profiles/8 units/19 bats/3 families:
- log DIII/DV per SD: -0.033927, P=.036, Holm=.288; study delete [-.050,-.024]; genus delete [-.096,-.013].
- log peak per SD: +.022103, P=.195, Holm=1.
- log mass per SD: +.061853, P=.006, Holm=.054; study delete [.050,.073]; genus delete [.028,.086].
All-duty slope sizes retain directions of mass and finger. Strict cohort 9 bats retains signs but larger uncertainty. Lepidoptera-only mean ln(mm) does not reproduce finger or mass result (different endpoint/subset); no primary 9-test result survives Holm .05. No independent sensory/detection vs mechanical/capture attribution. Absence of evidence is not evidence of no effect. Dispersal and diel primary slopes not supported.

## Three-dimensional niche bridge

24 species with size and climate, 14 dispersal and climate, 19 diel and climate; descriptive rank correlations only. **Zero eligible species have PR172 capture-height axis.** Cannot directly test how prey traits mediate vertical use or compare simultaneous prey availability. Do not call this a validated 3D niche model. Need more same-place/time layer-resource observations and cross-tropical prey-trait coverage; fruit/flower trait pathway can be tested separately. Birds also partition forest strata, so novelty is not stratification itself: laryngeal echolocation and wing digit morphology in bats offer distinct measurable sensory and locomotor hypotheses. Realized diets alone do not identify their separate effects.

## Parent PR172 audit (separate, not a replacement)

audit_pr172.py reproduces parent 153-species climate/food and 58 complete three-axis subset results and checks effort and duplicated pooling. The 58 species span 5 families, 43 Phyllostomidae; climate-axis SD ratios vs 153 are .091, .247, .138. Hence do not rank axes by comparing those cohorts. Dietary scores are coarse (sum .4–1.2, not compositional measurements). Within-family weighted standardized height coefficients finger +.377, peak -.306, mass -.069, R2=.240 (descriptive, not phylogenetic). In Phyllostomidae finger +.596, peak -.142; other families only 15 species, finger -.261, peak -1.065. The relationship may depend on lineage. Capture table: 500 rows, 35 forests, 136 unknown effort; overlapping Madre Selva pooled/stratum rows. Exclusion of unknown effort and keeping only pooled Madre Selva yields 25 forests, 55 complete bats, same-species height rank rho=.9285. Minimum 10 captures: 24 forests, 42 bats, rho=.9584. Original held-genus score .240; cleaned .398, n>=10 .268 (not comparable across different cohorts, not the study's goal). No changes to parent result files. See audit_pr172.log for full values.

## Reproduce

Python 3 with pandas, numpy, scipy, requests. From this folder, download official source using python acquire.py (hash check); run python analyze.py and OPENBLAS_NUM_THREADS=1 python audit_pr172.py. Stored outputs profiles.csv.gz and order_incidence.csv.gz are deterministic gzip copies of respective generated CSVs; all other outputs are text CSV/log. Validate with python validate.py. Raw NW-European archive is intentionally not redistributed. See SOURCES.md. Named study overlap filtering is conservative but not proof of no source duplication. No inference of prey detectability/capture feasibility without independent availability/encounter/success observations.
