# Vertical spacing across forests sharing the same species pairs

25 December 2026 · [Trait tests](summary.csv) · [Forest contrasts](links.csv) · [Count simulations](null.csv)

Exploratory extension of [voice_bone_v1](../README.md) at 708d7b12. All inputs come from the common database. Of 30 landscapes, 26 had a qualifying cross-forest contrast in at least one analysis. The two datasets overlap in Amana and BDFFP. No additional site dataset was introduced.

| Survey and trait | Forests | Species | Dyads | Dyad × forest pairs | Order agreement | Mean gap | Mean absolute change |
|---|---:|---:|---:|---:|---:|---:|---:|
| Phyllostomid captures, log D3/D5 |19|31|270|1094|75.9%|38.0|25.0|
| Insectivore recordings, negative log bandwidth |9|18|74|174|67.8%|29.6|22.7|

Gaps are absolute differences in effort-adjusted upper shares, in percentage points. Within a landscape take the mean signed contrast over shared panels, then exclude exact ties. For each dyad average over all pairs of qualifying forests. Weight dyads equally. Thus widely recorded species pairs do not dominate. The stable sensitivity retains forest comparisons where order persisted. Data include overlapping Madre Selva panels, with pooled-only sensitivity. These comparisons do not establish true flight heights or prediction of the direction of change.

## Trait distance

Across the median split of digit distance, order agreement rose from 71.4% to 80.3% and average separation from 32.1 to 43.8 points. Change was similar at 24.8 and 25.1 points. With observed order retained it was 24.4 and 25.6 points. Continuous Spearman correlations were 0.198, 0.309 and 0.037 respectively. Deleting one forest at a time kept the gap correlation positive (0.191–0.397). For bandwidth the corresponding three full correlations were 0.058, 0.197 and 0.095. These are different assemblages and methods. They provide no test of a difference between traits.

Each primary statistic was compared to 9,999 species-label permutations and 9,999 Gaussian draws under the parent phylogenetic covariance, including its taxonomic approximations. Tests are two-sided. Holm adjustment of the larger tail probability across the six tests gave a minimum adjusted P of 0.136. Treat associations as exploratory. Sensitivity tests are unadjusted. No claim of equivalence follows from weak correlations.

## Conditional null

Use counts where present, excluding proportion-only Limousin. Fit effort-offset binomial logits with shared species scores and panel intercepts (ridge 0.08 on sum of squares). This permits common shifts and changes in probability-scale gaps under a fixed latent logit contrast. Keep effort, totals and sample membership, draw counts 1,999 times with assumed beta-binomial intraclass correlations 0, 0.02, 0.05 and 0.10. Recompute non-tied comparisons each time. Simulation tails are one-sided diagnostics conditional on fitted scores, with no multiple-testing correction. These do not estimate detection or separate detector-specific biases from behavior.

Among 42 acoustic dyads with counts, change was 25.1 points versus 17.5 at 0.05 (upper tail 0.005), or 20.1 at 0.10 (0.0495). All eight single-forest omissions at 0.05 retained positive excess, weakest without BDFFP (21.2 versus 17.5, tail about 0.09). Captures yielded 25.0 versus 22.8 at 0.05 (0.0825) and 25.1 at 0.10. Overdispersion matters. Declaring a general biological expansion or compression mechanism would be premature.

Run python macro.py and python null.py here with the parent dependencies. The summary lists both forest and species exclusions. Results are descriptive at the landscape scale, with no requirement for GEDI coverage.
