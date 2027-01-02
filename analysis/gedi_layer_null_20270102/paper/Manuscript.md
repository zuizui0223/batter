# Wing and sonar traits reveal how bats divide forest layers

## Abstract

Two bat species can differ in how often they use the upper forest without their traits telling us which species flies higher. This distinction matters when scaling from species to communities. We separated vertical order, pairwise separation and differences in functional diversity between layers in a synthesis of 93 bat species across 28 forest groups. Within 19 groups with regional species pools, the species with the higher digit III to V ratio used the upper layer more often in 68.1% of within-guild comparisons, averaging across forests. Differences in call duration tracked separation, especially in acoustic surveys, but longer calls did not consistently identify the upper-layer species. Accounting for the relative direction of wing and sonar differences did little to improve prediction in held-out forests. In a matched projection across 17 surveys, a two-layer model supplied with local species lists identified the more diverse layer in 17 surveys for wing traits and 15 for sonar traits. With climate-weighted regional candidates, these counts fell to eight and nine. Traits can help place species within a forest, while uncertainty about community membership can obscure the resulting diversity pattern.

@figure 1

Figure 1. Four questions within the same forest. A, which species occur locally? B, which species uses the upper layer more? C, how far apart are their upper-layer shares? D, which layer contains a wider spread of traits? Symbols represent hypothetical species. Relative use is a survey proportion, not a measured flight altitude.
---
# From individual traits to community structure

## Introduction

A species list collapses the vertical structure of a forest. Two assemblages with identical species lists and identical pooled trait diversity can distribute that diversity differently between the understorey and canopy. The direction of the contrast can even reverse if the same species change their relative use of the two layers. To recover this information we need to know both which species occur and how they divide the available space.

Bats offer a way to separate sensory and locomotor contributions. The timing of sonar calls affects the overlap between outgoing sound and returning echoes, while wing proportions describe how the flight surface is supported. These traits relate to the environments in which bats forage (Denzinger & Schnitzler, 2013). Wing morphology and sonar already predict vertical use in tower surveys (Roemer et al., 2019), and digit proportions differ among Neotropical guilds (Castillo-Figueroa, 2020). The open question is how far these relationships extend from relative position to the organisation of whole assemblages.

A trait can identify the higher member of a pair without specifying the size of the difference. Conversely, a trait difference can track separation even if its direction varies among forests. We tested these possibilities separately, then asked whether the relative directions of trait differences improved reconstruction and whether community predictions survived replacing local lists with regional candidates.

@figure 2

Figure 2. Separate samples answer separate questions. Counts refer to forest groups. Analyses overlap and are not independent replications. The 31-group source database is the sampling frame. Counts do not form a sequence of exclusions.

## A common measure of vertical use

For each species we used the fraction of its recorded activity or captures assigned to the upper layer. Order compares two shares, while separation is their absolute difference. Thus shares of 0.55 and 0.45 give the same order as 0.90 and 0.10, but a separation of only 0.10 instead of 0.80. We compare species within surveys to avoid treating different canopy heights as a common altitude.
---
# Wing proportions indicate vertical order

## Results  |  Relative position and separation

Across 37 surveys, we compared 1,436 distinct pairs in 3,372 within-survey records. After accounting for guild combination, body mass and shared evolutionary history, a one-unit increase in standardised root-mean-square trait distance corresponded to an 8.66 percentage point increase in absolute upper-layer use difference (forest jackknife 95% interval 2.84 to 14.49). The within-guild estimate was similar but less precise (8.45 points, −2.39 to 19.28). The mean within-survey rank correlation between unadjusted trait and use distances was only 0.136.

In the regional-pool subset, wing digit ratio identified the higher species more often than expected under constrained randomisation (68.1%, adjusted P = 0.003). Agreement was 69.5% in capture surveys and 66.2% in acoustic surveys. The corresponding pooled figure for call duration was 47.8%. Yet species differing more in call duration were more separated in upper-layer use (adjusted P = 0.022). This signal was concentrated in recordings (adjusted P = 0.010) and weak in captures (0.902).

@figure 3

Figure 3. Vertical order and separation use the same 589 within-guild pair records in 19 forest groups. Points show observed forest means. Lines show central 95% ranges of the incidence-constrained null. The rank prediction assigns higher use to species with larger wing digit ratios, longer calls or lower frequencies. Separation is the within-guild covariance of absolute differences.

## Sensitivity to shared species

When each species retained a single reassigned trait across all forests, adjusted separation tests weakened for wing ratio (P = 0.102) and duration (P = 0.104). The acoustic duration result persisted under reassignment within guilds (P = 0.019), but not within genera. Thus the evidence concerns the sampled assemblages, with limited resolution of independent evolutionary transitions.
---
# Does the direction of trait change matter?

## Results  |  Tests in held-out forests

If differences in sensory and locomotor traits compensate for one another, pairs that differ in opposite directions might use similar layers. We compared ordinary distance against a distance allowing the wing difference to interact with both sonar differences. A third model estimated how much weight each axis should receive without interactions. All three used the same local list and ordering model.

Mean absolute error in pairwise separation was 20.85 percentage points for ordinary distance and 20.90 for learned direction. Direction improved prediction in 14 of 28 forest groups. The paired improvement was −0.046 points (forest resampling range −0.169 to 0.073). Allowing unequal weights gave 20.81 points. The median weights for digit ratio, duration and frequency were 1.6, 1.3 and 0.1, respectively. Frequency reached the lower search bound in every fold. Using just digit ratio and duration in the distance gave 20.78 points. These differences are small.

@figure 4

Figure 4. Changes in mean absolute error for pairwise upper-layer use and upper minus lower Rao diversity. Positive values favour the alternative. Lines show 95% ranges from resampling held-out forest errors. All models were evaluated against identical observed trait distances for diversity.

## From pairs to layers

With ordinary distance, the more diverse layer was correctly identified in 78.6% of comparisons for wing diversity and 71.4% for sonar diversity, weighting forests equally. Learned direction gave 78.6% and 67.9%. Even the spacing model without a distance term gave 78.6% and 67.9%, because it retained the common ordering model. Layer identity alone is therefore a weak test of the spacing mechanism.
---
# Local membership changes the projection

## Results  |  A matched test of two-layer mapping

We held out 15 forest groups with structure and resource covariates. For each of 17 surveys we compared predictions supplied with the observed species list against projections using regional candidates. The fitted model and evaluation targets were the same across these comparisons. The local-list experiment isolates vertical allocation, whereas the regional experiment also requires the model to approximate membership and species weights.

With the observed lists, the model identified the sign of the diversity contrast in 17 of 17 surveys for wing traits and 15 of 17 for sonar. Supplying only the intersection of recorded and candidate species reduced these counts to 15 and 14. Using all candidates produced eight and nine correct signs, both with and without climate weighting. Forest-weighted absolute error rose from 0.074 to 0.273 for wing diversity and from 0.047 to 0.258 for sonar diversity under climate weighting. Both exceeded the error from assuming equal diversity in the two layers (0.199 and 0.157).

@figure 5

Figure 5. Each point is a held-out survey. The horizontal axis is the observed upper minus lower Rao contrast. The vertical axis is its prediction. Points in opposite-sign quadrants have the wrong layer ordering. The same 17 surveys appear in each column. Positive values indicate higher diversity in the upper layer.

## Reversals provide a harder test

We recalculated diversity using only species shared between forests. For pairs of surveys sharing at least five species, the model recovered both signs in zero of 12 observed sonar reversals and zero of nine wing reversals. Comparisons reuse forests. The imposed trait order limits how strongly species can rearrange across sites.
---
# What traits can tell us about a forest

## Discussion

The ecological distinction is between identifying a species’ relative position and estimating how tightly species are packed around it. Wing proportions were informative about order across survey methods. Call duration showed a different pattern. Its association with separation was clearest in acoustic records, even though longer calls did not consistently mark higher use across the pooled data. This makes call duration a candidate for studying local differences in access to foraging space. It also makes acoustic detectability an important competing explanation.

A short call reduces the distance inside which returning echoes overlap temporally with emission. It does not specify where obstacles occur. In a separate analysis of 15,588 GEDI footprints across 20 forest groups, we found no consistent evidence that a short overlap distance and a low digit ratio jointly increased use of the more cluttered layer. A negative interaction for one low-density threshold weakened across thresholds and under nonlinear alternatives. The lidar bins were 5 m deep, much coarser than typical echo-overlap distances in our sample. Resource detection and capture success were not observed.

The community result explains why a plausible vertical ordering can yield a poor diversity map. Rao diversity depends on pairs. Adding a candidate species changes its distances to every resident and redistributes relative weight across both layers. A model can preserve the order of shared species while assigning diversity to the wrong layer. In our matched comparison, the large change occurred when moving to the regional candidate list. Climate weighting did little to restore the correct signs. This result applies to the range-based projection tested here. It is not a general limit on climate-based distribution models.

## Scope of inference

Co-recording does not establish stable coexistence. Competition, evolutionary character displacement and compensation between sensory and motor performance cannot be identified from these cross-sectional data. Repeated species, correlated traits, heterogeneous protocols and uneven regional coverage limit inference. The small gains from reweighting also give little reason to replace ordinary distances across applications. A useful reporting standard is to show performance twice, first conditional on observed membership and then under projected membership, with a common diversity target and a zero-contrast benchmark.

## Conclusion

The information needed to place species vertically differs from the information needed to map community diversity. Measuring both exposes where uncertainty enters a projection and identifies a clear priority for new observations: paired estimates of local membership and layer use at the same sites.
---
# Methods and source notes

## Observations and tests

We used relative upper-layer shares from paired capture and acoustic surveys. Each site and method formed a separate panel. We retained panels with at least five species for the broad comparison. Forest groups were held out together. Wing digit ratio, call duration and peak frequency were log-transformed. Lower frequency was coded positive. Within-panel regressions controlled for guild combination, mean and absolute differences in log mass, and pairwise shared phylogenetic history. We used forest deletion for approximate uncertainty.

Within the regional pool, we compared species of the same guild. We randomised assemblages within mapped ranges, retaining survey guild richness and species incidence by method, and permuted observed layer shares within guilds (1,999 draws). Ties counted as half a rank match. We used one-sided tests and Holm adjustment within metric and sample across traits. Reassigning species traits consistently across forests (9,999 draws) tested sensitivity to species recurrence.

## Projection

For the 28-group comparison we standardised predictors using training species. We selected distance weights or cross-terms by training partial correlation. Ridge models estimated order and absolute differences separately. We projected signed differences onto one axis, enforced the fitted order and used the training method mean to locate each profile. Diversity used Rao’s quadratic entropy, Q = pᵀDp, with within-layer weights proportional to upper shares or their complements. Trait scales for evaluation were fixed across models. We resampled held-out forest errors 9,999 times without refitting.

The 15-group experiment used a separate model with wing and mass for order, and spacing terms for sonar, vegetation structure and potential fruit resources. Regional weights came from PHYLACINE range masks and WorldClim scores restricted to species recorded elsewhere by the same method. They are relative scores. We held out two forests together for reversal tests. The analyses are exploratory and share observations.

## Selected references

Denzinger A & Schnitzler HU (2013). Bat guilds, a concept to classify the highly diverse foraging and echolocation behaviors of microchiropteran bats. Frontiers in Physiology 4, 164. doi:10.3389/fphys.2013.00164

Roemer C et al. (2019). Bat sonar and wing morphology predict species vertical niche. JASA 145, 3242. doi:10.1121/1.5102166

Castillo-Figueroa D (2020). Ecological morphology of Neotropical bat wing structures. Zoological Studies 59, 60. doi:10.6620/ZS.2020.59-60
