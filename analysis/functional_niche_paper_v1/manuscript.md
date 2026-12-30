# Bat echolocation tracks ecoregional climate while handwing proportions covary with forest stratum use

*Research article | Working draft 3 | Exploratory comparative study*

## Abstract

Does the ecological information carried by a functional trait depend on the spatial scale at which niches are measured? We linked echolocation calls from 369 bat species to range climates across 754 ecoregions and compared acoustic and flight traits within overlapping species sets. Lower peak frequencies characterized species occupying relatively dry ecoregions within biomes. Among 260 species with wing measurements, frequency and duration jointly explained 5.8% of residual variation in this precipitation component after accounting for wing shape and other controls. The association persisted outside the matched forest sample. Among 46 species with skeletal measurements and forest surveys, digit proportions explained 32.6% of residual variation in relative upper-stratum use. Species with longer third digits relative to fifth digits tended to use higher strata. Relative allocation to phalanges also tracked plant consumption. However, the contrast between acoustic and skeletal contributions shifted by 32.5 percentage points from ecoregional precipitation to stratum use with a 95% bootstrap interval spanning zero (−11.3 to 66.9). In a separate comparison of 62 fruit bats, species with relatively longer third digits consumed fruit from taller plant species within each family. Across Neotropical forests, stratum use estimated elsewhere helped predict which layer contained greater trait diversity given the local species list. We identify complementary associations across niche dimensions. Whether spatial scale itself governs their relative strength remains unresolved.

## Introduction

Species that occupy the same forest encounter a shared vegetation structure, yet they may differ in the strata they visit and the foods they obtain. Range-average precipitation describes a different aspect of a species' ecology from its position relative to neighbours within a forest. A trait that distinguishes species along one gradient may carry little information about another.

Bats provide a way to examine this question because both their search signals and their flight apparatus can be measured across species. Earlier comparative work examined correlated evolution of calls and wing shape [1]. Skeletal studies have also quantified integration among limb elements [2] and variation in individual handwing bones [3]. Here we ask how the ecological associations of these traits change when we distinguish total digit lengths from the proportions of their component bones.

Global work has linked humidity to bat call frequency through potential indirect pathways [7]. The same range mean can arise from occupation of dry biomes, relatively dry ecoregions within biomes, or dry portions of individual ecoregions. These possibilities imply different geographic patterns. We separate them before comparing sensory and flight traits. We also distinguish a difference between two estimated contributions from evidence that their difference changes across responses.

We ask three questions. Where along the geographic hierarchy is peak frequency associated with climate? Does acoustic information persist conditional on whole-wing morphology? Within species with forest observations, does the balance of acoustic and morphological contributions change between regional climate and stratum use? We use diet to examine how individual skeletal components relate to resource use. We then ask whether digit proportions track the stature of food plants and whether species’ vertical affinities help predict how functional diversity is distributed between forest layers.

## Methods

### Global ranges and climate

We intersected 369 species ranges with 754 terrestrial ecoregions [8]. Of 14,470 approximately 96-km equal-area cells, 14,049 had assigned terrestrial points. Each cell had 25 sampling points sharing one cell weight among assigned regions. Across the sampled landscape we decomposed negative square-root annual precipitation into the biome mean, ecoregion deviation from its biome and cell deviation from its ecoregion. We averaged each component over a species range before standardizing. Positive values indicate drier conditions. The underlying three-degree precipitation grid limits inference within ecoregions. We repeated the decomposition for negative relative humidity using ERA5 samples near solar midnight on the 15th of each month in 2015, 2020 and 2024, weighted by eligible observations at or above 10 °C in darkness. These are regional climate exposures. The within-region component is still a range summary.

We regressed negative log peak frequency on each climate decomposition jointly, controlling for log mass, family and biogeographic realm combination. We profiled Pagel’s lambda on a 0.05 grid by maximum likelihood per tree. We report medians of standardized coefficients and nominal conditional two-sided t probabilities over 20 trees. We compared the two deviation slopes in the same units by rescaling both to one SD of total dryness. We also summarized an existing propagation scenario comparing 25 and 50 kHz at a 50 dB acoustic budget under identical weather for each frequency [9].

### Comparing traits on the same species

For a common comparison we treated niche axes as responses. We fitted two acoustic predictors and two morphological predictors simultaneously using the fixed phylogenetic covariance below. The global comparison used log aspect ratio and log wing loading in 260 species. We retained family, realm and mass controls. The forest comparisons also controlled for forearm, source and survey method composition. We used whole-wing measures in 58 species and digit measures in 46. In the intersection of 41 we fitted all three blocks. Species with missing values were excluded within each comparison. We verified agreement of call and mass values at the join.

Unique contribution is the reduction in squared error from adding a block last divided by the controls-only squared error. We used nested F tests with Benjamini–Hochberg correction within each panel across all tested blocks and responses. We calculated the acoustic contribution minus the morphological contribution for each response and subtracted these gaps across responses. Positive contrasts indicate a larger relative acoustic contribution for the first response. We simulated 4,000 sets of jointly Gaussian responses from the full whitened model at fixed design, preserving estimated residual covariance across responses. We report unadjusted percentile intervals conditional on the fitted covariance. All contrasts are exploratory. They include different ecological variables as well as different scales.

### Species and ecological measurements

The project database contained 149 species across 31 forests. We excluded rank-only survey records and required at least two eligible species per forest and observation method. The matched analysis comprised 48 species in five families, with 199 species-by-forest-by-method records. Capture data contributed 173 records from 40 species in 19 forests. Acoustic surveys contributed 26 records from 16 species in four forests. Eight species occurred in both samples. Thirty of the 48 species were phyllostomids.

For each record we subtracted the eligible forest-by-method mean from the upper-stratum share. We averaged these deviations within species and method, then averaged the available method means equally per species. This score describes relative vertical use in the sampled assemblage. Capture and acoustic detection both depend on species and field protocols. We repeated analyses with captures alone.

We used the negative range mean of square-root annual precipitation as a dryness index and negative range mean tree-class fraction as an openness index. These range summaries cannot identify gaps within a canopy. Plant diet was the compiled percentage of plant-derived food passing the project's primary diet filter. All four responses used identical species. Plant percentages took eight values, with zero in all 18 species outside Phyllostomidae.

### Traits and provenance

Body dimensions were log mass and log forearm length. Acoustic variables were negative log peak frequency and log call duration. For two species represented by a single recorded individual each [4], we repeated the analysis using the alternative harmonic of maximum energy. Segment measurements came from CT-derived landmarks [2], Mexican summaries [3] and historical specimen measurements [5]. The main sample contained 18 CT, six Mexican and 24 historical species summaries. The historical records are species proxies, with uncertain correspondence to local populations. Supplementary exclusions addressed taxonomic ambiguity. CT forearm length came from the species database.

Let M and P denote metacarpal and summed phalangeal lengths in each digit. We used log[(M3 + P3)/(M5 + P5)] for relative digit length and log[(P3/M3)/(P5/M5)] for relative phalangeal allocation. The latter is positive when digit III has more phalangeal length per unit metacarpal than digit V. Both variables were entered together. We also re-expressed the two body dimensions as the mean and difference of log(mass)/3 and log(forearm). The difference describes relative mass under geometric scaling. It does not measure energy expenditure.

### Comparative models

For the complementary 48-species analysis we standardized variables and used generalized least squares. For a common covariance across responses we averaged 20 normalized PHYLACINE tree covariances [6] and mixed this average equally with the identity. Here family was a sensitivity analysis. Controls were skeletal source, range realm combination and the acoustic fraction of contributing methods. We varied the phylogenetic weight from zero to 0.95 and added family indicators in separate analyses. We distinguished the joint additive model from an extension with all four products of standardized call and wing variables.

For each predictor block we tested its contribution after all other additive blocks. The omnibus statistic was mean partial R² across the four responses. We whitened the data, projected onto the orthogonal complement of the reduced design and permuted those coordinates jointly across responses 4,999 times. This assumes exchangeable transformed coordinates, as under a matrix-normal model with the specified covariance. We applied Benjamini–Hochberg adjustment separately to four omnibus tests, 16 axis-specific block tests and 24 slope tests. Axis tests used nested F statistics and individual slopes used conditional t tests. Direct standardized diet-minus-upper slope contrasts formed a further exploratory six-test family. These analyses followed prior exploration of overlapping samples.

For additional outcomes we used the 68-species total-digit panel to identify 22 species with insect diet indices and 21 with within-region ranks of above-canopy activity. We compared models with and without both call variables, controlling mass, forearm and digit ratio. We profiled lambda under each full model on each of 20 trees and retained that covariance for its reduced model. We summarize median conditional F-test probabilities with adjustment across four outcomes. These tests use different species and covariance estimation from the primary analysis.

### Food-plant stature and vertical diversity

We extended the comparison to two ecological levels using separate exploratory datasets. For bats with at least 50% fruit in their diet, we summarized the log maximum heights of recorded food plants by bat species. We correlated this index with the digit III/V length ratio within families using Spearman ranks and combined Fisher-transformed correlations with weights of n − 3. We retained the larger two-sided P from 9,999 species permutations and phylogenetic null replicates. We distinguish the original 59-species test from an expanded sensitivity analysis adding three pteropodids and revisiting two disputed measurements ([data and measurement decisions](../macro_vertical_food_v1/RESULT.md)).

For Neotropical phyllostomids, we estimated the proportion of captures in upper nets at equal effort using a mixed model with forest, species and species-by-forest effects. We weighted species by that proportion for upper layers and its complement for lower layers. Within each layer we calculated Rao’s quadratic entropy using standardized distances in call frequency and duration jointly or the digit ratio alone. We intersected species ranges with approximately 96-km forest cells, requiring data for at least eight species and half the local family pool.

We tested the lower-minus-upper diversity contrast in two ways. First, we compared the map-wide mean contrast with null expectations. Second, for each surveyed forest we retained its recorded species list, estimated species affinities from other forests using shared variance components and correlated predicted and observed contrasts across forests. We used the larger P from species and phylogenetic nulls (1,999 replicates), with Holm correction across two traits and two tests. The forest comparison evaluates layer weights conditional on community composition.

## Results

### The climate association was clearest among ecoregions within biomes

Mean peak frequency rose from 38.3 to 67.5 kHz across the driest and wettest range quartiles. The adjusted association between range dryness and lower frequency was modest (β = 0.105, nominal P = 0.028). The ecoregion deviation yielded β = 0.083 (tree range 0.075–0.094, P = 0.017), compared with 0.045 for biome means and −0.010 for within-region deviations. The common-unit contrast between the two deviations was uncertain (P = 0.418). Regional relative humidity gave a similar result when coded toward dryness (β = 0.082, P = 0.013). The precipitation association weakened among 238 primarily insectivorous species (regional β = 0.045, P = 0.279). Adding tree cover, height and leaf area weakened support for total dryness (P = 0.116).

### Acoustic and skeletal associations across matched samples

Among 260 species, calls contributed 5.84% to ecoregional precipitation deviations (q = 0.011) and whole-wing morphology 0.95% (q = 0.638). Lower frequency carried the acoustic association (β = 0.348), with little contribution from duration (β = 0.018). Excluding the 58 matched forest species left 202 species and an acoustic contribution of 6.28% (q = 0.039). The contrast in the acoustic–wing gap between regional and within-region deviations was 4.8 percentage points in all 260 species (95% interval −1.6 to 11.6).

In the 46-species comparison digit proportions contributed 32.56% to upper use (q = 0.028), compared with 3.54% for calls. The conditional slope for digit III/V was positive (β = 1.097, nominal P = 0.00050). This standardized partial slope depends on covariance among traits and controls. Omitting one species at a time yielded digit contributions of 22.9–39.5%. Removing family indicators reduced the estimate to 13.1% (P = 0.069). Capture-only data gave 29.1% (38 species, q = 0.065). In the 41-species joint model, digits contributed 28.2% after calls and whole-wing morphology (P = 0.0068, q = 0.143 across 21 tests).

For the same 46 species the acoustic minus skeletal gap was +3.5 points for regional precipitation and −29.0 for upper use. The difference of 32.5 points remained uncertain (−11.3 to 66.9). Using regional humidity instead gave 44.1 points (−4.3 to 81.4). Whole-wing morphology in 58 species gave a regional precipitation versus upper-use contrast of 16.5 points (−14.9 to 44.3).

![Comparison of niche axes](Scale.svg)

*Figure 1. Contributions conditional on the other trait block. A and B use different horizontal scales. Regional denotes deviations among ecoregions within biomes. RH deficit denotes reversed relative humidity. Stars indicate within-panel q below 0.05. C shows paired differences in contribution gaps with 95% parametric bootstrap intervals.*

### Complementary analysis of the full skeletal sample

These analyses retain two further species without regional climate data and use the original control set.



The additive model explained 31.3% of residual variation averaged across the four responses (permutation P = 0.0020). Conditional mean partial R² was 20.5% for body dimensions (q = 0.0048), 13.3% for wing structure (q = 0.0368) and 4.4% for calls (q = 0.563). The four interaction terms yielded mean partial R² of 15.6% (q = 0.219). Differences between these estimates are descriptive. The interaction block contained twice as many terms as each additive block.

![Unique contributions by response](Fig1.svg)

*Figure 2. Each bar gives the reduction in residual sum of squares on adding a block last, divided by residual sum of squares under geographic and observation controls alone. Stars mark q below 0.05 across 16 block tests including interactions. The denominator differs from that of partial R².*

Body dimensions contributed to plant diet (q = 0.0030) and lower tree cover (q = 0.0446). Handwing structure contributed to plant diet (q = 0.0072). Its association with upper use was less certain (P = 0.045, q = 0.180). None of the blocks individually resolved dryness after adjustment.

### The two measures of digit structure differed in their dietary associations

Relative phalangeal allocation had a positive association with plant diet (standardized slope 0.433, q = 0.0056), whereas total digit ratio had a slope of 0.064 (P = 0.590). Upper use showed a positive slope for total digit ratio (0.552, q = 0.082) and little association with allocation (−0.084, P = 0.683). The direct diet-minus-upper contrasts were 0.517 for allocation (q = 0.054) and −0.489 for total ratio (q = 0.062). Thus a clean division of functions remains uncertain.

![Conditional trait slopes](Fig2.svg)

*Figure 3. Standardized partial slopes with nominal 95% t intervals in the 48-species sample. Body mass and forearm are mutually adjusted. Their coefficients are sensitive to covariance between the predictors.*

The allocation–diet slope remained positive in captures alone (0.480), within Phyllostomidae (0.349) and under stricter taxonomic exclusions (0.409). In the 35-species strict subset the multivariate wing test weakened (P = 0.138). Relative mass was positively associated with plant diet (0.550, nominal P = 0.00032), including within Phyllostomidae (0.517, P = 0.020).

### The acoustic result depended on the ecological comparison

Calls accounted for 47.8% of remaining variation in the beetle diet index (q = 0.022). After family adjustment the estimate was 17.6% (P = 0.259). Among 20 species with zero recorded plant consumption it fell to 3.0% (P = 0.808). Omitting Lophostoma silvicola alone reduced the estimate to 17.7% (P = 0.233). Above-canopy activity yielded 33.6% (q = 0.093), with no adjusted support for flies or moths.

![Acoustic sensitivity checks](Fig3.svg)

*Figure 4. Conditional explanatory contribution of peak frequency and duration. Grey points show single-species deletions. Family and diet restrictions alter the comparison. All species in the canopy subset had zero plant share.*

### Fruit bats with relatively longer third digits consumed fruit from taller plants

Within-family correlations combined to ρ = 0.62 in the original 59 species (Holm-adjusted P = 0.0003 across three primary traits). In the expanded sample, the correlation was 0.55 in Phyllostomidae (41 species) and 0.63 in Pteropodidae (21 species), giving a combined ρ of 0.57 (nominal P = 0.0003). Excluding six pteropodids measured from subadult scans weakened the estimate for that family (ρ = 0.43, P = 0.109), while the combined association persisted (ρ = 0.52, P = 0.0028).

![Digit ratio and food-plant stature by family](../macro_vertical_food_v1/results/figure_bones.png)

*Figure 5. Digit III/V and the stature of food plants in the expanded sample. The two panels show within-family comparisons. Plant stature describes potential vertical resource distribution. Actual fruit collection heights were unavailable.*

### Vertical affinities predict differences among forests in the distribution of diversity

The [two-layer maps](../fd_3d_v1/results/map.csv.gz) placed higher mean acoustic diversity in the upper layer (0.735 versus 0.674 across 1,042 cells, 48 species) and higher mean digit-ratio diversity in the lower layer (0.735 versus 0.609 across 1,077 cells, 56 species). Neither regional contrast cleared the null tests (adjusted P = 0.212 and 0.329, respectively).

Forests nevertheless differed predictably in their layer contrasts. Predicted and observed contrasts correlated at ρ = 0.87 for calls (15 forests, adjusted P = 0.012) and ρ = 0.91 for digit ratios (17 forests, adjusted P = 0.002). Predictions identified the more diverse layer in 13 of 15 and 15 of 17 forests, respectively.

![Two-layer functional diversity in Neotropical leaf-nosed bats](../fd_3d_v1/results/figure.png)

*Figure 6. Functional diversity of calls and digit proportions in upper and lower forest layers. Layers represent relative capture positions. Map cells use range-derived species lists, whereas the [forest evaluation](../fd_3d_v1/RESULT.md) uses surveyed species lists. See [acoustic](../fd_3d_v1/results/forests_voice.csv) and [digit](../fd_3d_v1/results/forests_finger.csv) contrasts.*

## Discussion

The geographic result locates a climate association within biomes. The anatomical result identifies relative digit length as a correlate of how bats divide vertical space in forests. A single species may thus differ from its neighbours in stratum use even where range climate distinguishes it poorly. The direct contrasts leave room for substantially smaller differences, including no change. Scale, ecological axis and observation process vary together. Testing scale alone would require measurements of the same exposure across regional and forest strata.

The modeled detection-distance advantage of 25 over 50 kHz averaged 3.15 m in the driest quartile and 4.25 m in the wettest. Under this scenario a larger propagation advantage in dry air cannot explain the observed frequency pattern. Vegetation, prey spacing and clade composition remain possible explanations. Ecoregion membership is shared among species and spatial dependence can persist after phylogenetic and realm adjustment. The regional association alone gives no evidence of selection for longer detection range.

A total length can conceal opposing changes in its components. Among bats with similar digit III/V ratios, species with proportionally greater phalangeal length in digit III relative to V tended to consume more plant material. A study using only total lengths would miss this association. Whether joint placement influences manoeuvres during food acquisition requires direct observations of flight and resource use. Our data cannot distinguish an elongated third digit segment from a shortened fifth digit segment as an evolutionary cause.

Body dimensions also matter. The positive dietary association with mass relative to forearm cautions against interpreting adjustment for size as removal of an ecologically uninteresting nuisance. Flight costs, load carrying and ancestry could all contribute. Measurements of body condition and energetic demand would be needed to discriminate these explanations.

We found limited evidence that acoustic and wing traits interact. Plant percentage is constant across many insect-eating species, and a detector above the canopy can sample a different volume for different calls. The beetle result illustrates how a broad comparison can weaken within a more homogeneous feeding group. Neither insect preference nor capture performance can be inferred without measurements of available prey.

The fruit-bat comparison links handwing proportions to a property of resources that broad dietary categories conceal. Two fruit specialists may use plants of very different stature. A tall plant can also bear low fruit, and bats may carry fruit elsewhere. The available joint observations did not establish that food-plant stature mediates the association between digit proportions and flight height.

At the assemblage level, the same vertical affinities can yield different diversity contrasts as the local species pool changes. A forest containing species with distinctive calls concentrated in its upper layer may show greater acoustic diversity there even when another forest shows the opposite pattern. This helps explain how forest-specific contrasts can be predictable without a consistent regional ordering. The maps assume constant species affinities across space and have yet to be evaluated with independently predicted local species lists.

The matched forest species are concentrated in the Americas. They do not span the global precipitation gradient in the earlier project analyses. Species ranges, dietary summaries and survey strata describe different spatial and temporal scales. Integrating these measurements into a three-dimensional distribution model would require independent tests of conditional vertical use across forests. The present analysis identifies candidate traits for such a model and provides no estimate of occupancy or fitness.

## Data and code

See [analysis instructions](README.md), [species panels](input.csv) and [source-level inclusion audit](../forest_sensory_motor_v3/audit.csv). Study-specific citations and redistribution permissions require a final audit before submission.

## Working references

1. [Correlated evolution of wing morphology and echolocation calls in bats](https://doi.org/10.3389/fevo.2022.1031548).
2. Orkney, Boerma & Hedrick (2024). [Bat skeletal landmark archive](https://doi.org/10.5281/zenodo.13742208).
3. Zalapa et al. (2026). [Unsupervised Wing-Bone Morphogroups in Bats Reveal Phylogenetic and Functional Patterns](https://doi.org/10.1093/iob/obag007).
4. [Echolocation of Central Amazonian ‘whispering’ phyllostomid bats](https://doi.org/10.1007/s13364-020-00503-0).
5. Husson (1962). [The bats of Suriname](https://repository.naturalis.nl/pub/317869/ZV1962058001.pdf).
6. Faurby et al. (2018). [PHYLACINE 1.2](https://doi.org/10.1002/ecy.2443).

7. [Atmospheric humidity affects global variation of bat echolocation via indirect effects](https://doi.org/10.3389/fevo.2022.934876).
8. Dinerstein et al. (2017). [RESOLVE terrestrial ecoregions](https://developers.google.com/earth-engine/datasets/catalog/RESOLVE_ECOREGIONS_2017).
9. Project methods and input provenance for [night climate and modeled target detection](../sonar_climate_v1/README.md).
