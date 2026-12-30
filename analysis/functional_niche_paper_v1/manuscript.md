# Body dimensions and handwing proportions distinguish dietary and vertical niches in forest bats

*Research article | Working draft 1 | Exploratory comparative study*

## Abstract

A bat can have a long third digit because its metacarpal is long, because its phalanges are long, or both. Do these proportions carry different ecological information once body dimensions and echolocation are considered? We linked species traits to forest surveys and range summaries for 48 bat species from 21 forests. We compared three equally sized predictor sets across precipitation, tree cover, plant contribution to diet and relative upper-stratum use. Their additive model accounted for a mean 31.3% of residual variation across axes. Body dimensions and handwing proportions each contributed across the four responses, whereas peak frequency and call duration added little in this sample. We found no clear improvement from adding sensory–wing interactions. At a given total digit ratio, greater phalangeal allocation to digit III relative to V was associated with greater plant consumption. Total digit ratio was positively associated with upper use, with weaker support after multiple testing. An apparent association between calls and beetle consumption weakened markedly when two species with some plant consumption were excluded. These results identify a dietary association concealed by total digit length and delimit what acoustic traits can explain in a geographically restricted sample.

## Introduction

Species that occupy the same forest encounter a shared vegetation structure, yet they may differ in the strata they visit and the foods they obtain. Range-average precipitation describes a different aspect of a species' ecology from its position relative to neighbours within a forest. A trait that distinguishes species along one gradient may carry little information about another.

Bats provide a way to examine this question because both their search signals and their flight apparatus can be measured across species. Earlier comparative work examined correlated evolution of calls and wing shape [1]. Skeletal studies have also quantified integration among limb elements [2] and variation in individual handwing bones [3]. Here we ask how the ecological associations of these traits change when we distinguish total digit lengths from the proportions of their component bones.

We compared body dimensions, call design and handwing structure in one species set. We asked whether acoustic and morphological associations were additive or whether the effect of call design varied with handwing structure. We then examined two more specific questions. Does the distribution of length between metacarpals and phalanges distinguish diets among species with similar digit ratios? Do associations with echolocation emerge for insect groups and activity above the canopy that a broad dietary classification might miss?

## Methods

### Species and ecological measurements

The project database contained 149 species across 31 forests. We excluded rank-only survey records and required at least two eligible species per forest and observation method. The matched analysis comprised 48 species in five families, with 199 species-by-forest-by-method records. Capture data contributed 173 records from 40 species in 19 forests. Acoustic surveys contributed 26 records from 16 species in four forests. Eight species occurred in both samples. Thirty of the 48 species were phyllostomids.

For each record we subtracted the eligible forest-by-method mean from the upper-stratum share. We averaged these deviations within species and method, then averaged the available method means equally per species. This score describes relative vertical use in the sampled assemblage. Capture and acoustic detection both depend on species and field protocols. We repeated analyses with captures alone.

We used the negative range mean of square-root annual precipitation as a dryness index and negative range mean tree-class fraction as an openness index. These range summaries cannot identify gaps within a canopy. Plant diet was the compiled percentage of plant-derived food passing the project's primary diet filter. All four responses used identical species. Plant percentages took eight values, with zero in all 18 species outside Phyllostomidae.

### Traits and provenance

Body dimensions were log mass and log forearm length. Acoustic variables were negative log peak frequency and log call duration. For two species represented by a single recorded individual each [4], we repeated the analysis using the alternative harmonic of maximum energy. Segment measurements came from CT-derived landmarks [2], Mexican summaries [3] and historical specimen measurements [5]. The main sample contained 18 CT, six Mexican and 24 historical species summaries. The historical records are species proxies, with uncertain correspondence to local populations. Supplementary exclusions addressed taxonomic ambiguity. CT forearm length came from the species database.

Let M and P denote metacarpal and summed phalangeal lengths in each digit. We used log[(M3 + P3)/(M5 + P5)] for relative digit length and log[(P3/M3)/(P5/M5)] for relative phalangeal allocation. The latter is positive when digit III has more phalangeal length per unit metacarpal than digit V. Both variables were entered together. We also re-expressed the two body dimensions as the mean and difference of log(mass)/3 and log(forearm). The difference describes relative mass under geometric scaling. It does not measure energy expenditure.

### Comparative models

We standardized variables and used generalized least squares. For a common covariance across responses we averaged 20 normalized PHYLACINE tree covariances [6] and mixed this average equally with the identity. Controls were skeletal source, range realm combination and the acoustic fraction of contributing methods. We varied the phylogenetic weight from zero to 0.95 and added family indicators in separate analyses. We distinguished the joint additive model from an extension with all four products of standardized call and wing variables.

For each predictor block we tested its contribution after all other additive blocks. The omnibus statistic was mean partial R² across the four responses. We whitened the data, projected onto the orthogonal complement of the reduced design and permuted those coordinates jointly across responses 4,999 times. This assumes exchangeable transformed coordinates, as under a matrix-normal model with the specified covariance. We applied Benjamini–Hochberg adjustment separately to four omnibus tests, 16 axis-specific block tests and 24 slope tests. Axis tests used nested F statistics and individual slopes used conditional t tests. Direct standardized diet-minus-upper slope contrasts formed a further exploratory six-test family. These analyses followed prior exploration of overlapping samples.

For additional outcomes we used the 68-species total-digit panel to identify 22 species with insect diet indices and 21 with within-region ranks of above-canopy activity. We compared models with and without both call variables, controlling mass, forearm and digit ratio. We profiled lambda under each full model on each of 20 trees and retained that covariance for its reduced model. We summarize median conditional F-test probabilities with adjustment across four outcomes. These tests use different species and covariance estimation from the primary analysis.

## Results

### Body dimensions and handwing structure contributed across niche axes

The additive model explained 31.3% of residual variation averaged across the four responses (permutation P = 0.0020). Conditional mean partial R² was 20.5% for body dimensions (q = 0.0048), 13.3% for wing structure (q = 0.0368) and 4.4% for calls (q = 0.563). The four interaction terms yielded mean partial R² of 15.6% (q = 0.219). Differences between these estimates are descriptive. The interaction block contained twice as many terms as each additive block.

![Unique contributions by response](Fig1.svg)

*Figure 1. Each bar gives the reduction in residual sum of squares on adding a block last, divided by residual sum of squares under geographic and observation controls alone. Stars mark q below 0.05 across 16 block tests including interactions. The denominator differs from that of partial R².*

Body dimensions contributed to plant diet (q = 0.0030) and lower tree cover (q = 0.0446). Handwing structure contributed to plant diet (q = 0.0072). Its association with upper use was less certain (P = 0.045, q = 0.180). None of the blocks individually resolved dryness after adjustment.

### The two measures of digit structure differed in their dietary associations

Relative phalangeal allocation had a positive association with plant diet (standardized slope 0.433, q = 0.0056), whereas total digit ratio had a slope of 0.064 (P = 0.590). Upper use showed a positive slope for total digit ratio (0.552, q = 0.082) and little association with allocation (−0.084, P = 0.683). The direct diet-minus-upper contrasts were 0.517 for allocation (q = 0.054) and −0.489 for total ratio (q = 0.062). Thus a clean division of functions remains uncertain.

![Conditional trait slopes](Fig2.svg)

*Figure 2. Standardized partial slopes with nominal 95% t intervals in the 48-species sample. Body mass and forearm are mutually adjusted. Their coefficients are sensitive to covariance between the predictors.*

The allocation–diet slope remained positive in captures alone (0.480), within Phyllostomidae (0.349) and under stricter taxonomic exclusions (0.409). In the 35-species strict subset the multivariate wing test weakened (P = 0.138). Relative mass was positively associated with plant diet (0.550, nominal P = 0.00032), including within Phyllostomidae (0.517, P = 0.020).

### The acoustic result depended on the ecological comparison

Calls accounted for 47.8% of remaining variation in the beetle diet index (q = 0.022). After family adjustment the estimate was 17.6% (P = 0.259). Among 20 species with zero recorded plant consumption it fell to 3.0% (P = 0.808). Omitting Lophostoma silvicola alone reduced the estimate to 17.7% (P = 0.233). Above-canopy activity yielded 33.6% (q = 0.093), with no adjusted support for flies or moths.

![Acoustic sensitivity checks](Fig3.svg)

*Figure 3. Conditional explanatory contribution of peak frequency and duration. Grey points show single-species deletions. Family and diet restrictions alter the comparison. All species in the canopy subset had zero plant share.*

## Discussion

A total length can conceal opposing changes in its components. Among bats with similar digit III/V ratios, species with proportionally greater phalangeal length in digit III relative to V tended to consume more plant material. A study using only total lengths would miss this association. Whether joint placement influences manoeuvres during food acquisition requires direct observations of flight and resource use. Our data cannot distinguish an elongated third digit segment from a shortened fifth digit segment as an evolutionary cause.

Body dimensions also matter. The positive dietary association with mass relative to forearm cautions against interpreting adjustment for size as removal of an ecologically uninteresting nuisance. Flight costs, load carrying and ancestry could all contribute. Measurements of body condition and energetic demand would be needed to discriminate these explanations.

We found limited evidence that acoustic and wing traits interact. Plant percentage is constant across many insect-eating species, and a detector above the canopy can sample a different volume for different calls. The beetle result illustrates how a broad comparison can weaken within a more homogeneous feeding group. Neither insect preference nor capture performance can be inferred without measurements of available prey.

The matched species are concentrated in the Americas. They do not span the global precipitation gradient in the earlier project analyses. Species ranges, dietary summaries and survey strata describe different spatial and temporal scales. Integrating these measurements into a three-dimensional distribution model would require independent tests of conditional vertical use across forests. The present analysis identifies candidate traits for such a model and provides no estimate of occupancy or fitness.

## Data and code

See [analysis instructions](README.md), [species panels](input.csv) and [source-level inclusion audit](../forest_sensory_motor_v3/audit.csv). Study-specific citations and redistribution permissions require a final audit before submission.

## Working references

1. [Correlated evolution of wing morphology and echolocation calls in bats](https://doi.org/10.3389/fevo.2022.1031548).
2. Orkney, Boerma & Hedrick (2024). [Bat skeletal landmark archive](https://doi.org/10.5281/zenodo.13742208).
3. Zalapa et al. (2026). [Unsupervised Wing-Bone Morphogroups in Bats Reveal Phylogenetic and Functional Patterns](https://doi.org/10.1093/iob/obag007).
4. [Echolocation of Central Amazonian ‘whispering’ phyllostomid bats](https://doi.org/10.1007/s13364-020-00503-0).
5. Husson (1962). [The bats of Suriname](https://repository.naturalis.nl/pub/317869/ZV1962058001.pdf).
6. Faurby et al. (2018). [PHYLACINE 1.2](https://doi.org/10.1002/ecy.2443).
