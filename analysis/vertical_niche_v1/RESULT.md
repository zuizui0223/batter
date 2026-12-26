# Joint wing-digit and echolocation predictors of vertical niche center, breadth, overlap

Base main 8e12d649d9627c568cc07367a8c7905cef3c23e3 (2026-12-26). Exploratory extension of digit_decomposition_v1 and guild_matched_v1, using DB v1.2 only. No new source retrieval or database mutation.

## Key result

The best-supported independent association is wing-digit ratio with vertical niche **center**, especially in the broader two-bin capture data. Peak frequency and bandwidth are not independently established in the three-trait complete-case models. No robust independent predictors of multi-layer breadth or overlap; holdout performance for those outcomes is not better than a no-trait within-panel mean. Do not confuse sampled activity distributions with fundamental niches or claim causal mechanisms.

## Sampling and estimands

- All primary layer_records are screened for complete quantitative 3+ ordered strata (capture/acoustic/detection, species identified, no missing strata or counts, no duplicate layer rows, >=10 records; zero total excluded). Presence-only surveys cannot estimate probability profiles. Effort correction uses count/effort for all strata if positive and same units; all-missing effort profiles are retained only for exploratory mixed-effort analysis. Partial/incommensurate effort excluded. Counts for acoustic recordings are activity records, not individuals. Detection/tree-night Bavarian is separate method, included only in all-method aggregate. Belarus panels clustered as one forest, not independent regions. Active/buzz observations not combined with separate ordinary acoustic records. 
- 144 species-panel profiles from 9 forest labels (140 capture/acoustic and 4 detection), before covariate matching. BDFFP capture native labels `lm`, `um` are assigned strata 2 and 1 in the DB. Their true order is not adjudicated here: exclude 38 BDFFP profiles from primary multi-layer analysis; include DB order and swapped middle ranks as two sensitivity cases. Simultaneous permutation does not change pair overlap. Partial layer coverage is not filled with assumed zeros.
- Normalize count/effort (or count with missing effort) to p over sampled ordered strata z=0,...,1. Center = sum(p*z), width = weighted SD of z, normalized Shannon entropy and variance/[center*(1-center)] are sensitivity definitions (latter undefined at ends). These are relative *sampled-stratum* quantities, not height in metres; width partly constrained by center. Pair overlap = sum(min(p_i,p_j)), i.e. 1 minus total variation distance, same source/panel and layer grid. No cross-forest or cross-method pairing.
- Broad complementary forest_species data upper_share gives two-bin p=(1-upper_share,upper_share), with prior duplicate/exclusion conventions, kept separately. Only center and overlap: for two bins width is exactly sqrt(center*(1-center)) and overlap is exactly 1-|center difference|; hence cannot test independent width or overlap beyond center in two-bin data. Two-bin source-derived effort correction is not always known. Data sets overlap in sources and are not independent replications.
- Species predictors log D3/D5, log peak frequency, log bandwidth, log mass standardized by DB complete-species mean and SD, no imputation. Finger basis: used in synthesis, measured digits, or one adult CT; level 4/indirect excluded. Peak and bandwidth are DB species representative values; no assumption they were measured on same call or at all field sites. Joint complete-case panels require >=4 species per sample panel. Family and insectivore sensitivity; insect acoustic excludes CF-specialist families and three Pteronotus species as in prior analysis.
- Within-panel centered linear joint association, equal forest weight. Pair predictors are absolute trait differences; pair regression also centered by panel. Approximate 95% intervals use max of leave-one-forest and leave-one-species jackknife SEs (not fully joint dyadic covariance). Exact-tip phylogenetic REML for center and width additionally projects panel means, includes species and phylogenetic covariance; exact tips and >=3 per projected block. Family sensitivity projects forest-panel-family means. No correction for multiple exploratory endpoints. No phylogenetic REML for pair overlap. No direct adjustment for detection distance, net selection or unequal survey protocols beyond available effort.
- Validation: leave one forest out, or additionally remove test genera from training; predict *within-panel centered* outcome for known candidates, not absolute height or occurrence probabilities. Compare common scorable folds across joint, size-only and drop-one predictor models; zero baseline predicts no within-panel difference. Relative prediction evaluates test-panel centered response, not a fitted test-panel intercept. Rarefaction uses 300 fixed-seed draws of 10 original integer counts without replacement, correcting effort after draw. Rarefaction quantiles are observation count sensitivity conditional on this sample, not ecological confidence intervals.

## Coverage

| Data | Forests | species | species-panel records | pair-panel rows |
|---|---:|---:|---:|---:|
| 3+ layers, primary complete-case | 7 | 29 | 51 | 145 |
| 3+ layers, effort-complete only | 4 | 20 | 28 | 67 |
| 3+ layers, >=20 records | 6 | 20 | 29 | see coverage.csv |
| 3+ layers, include BDFFP | 8 | 37 | 79 | see coverage.csv |
| Two-bin complementary complete-case | 22 | 55 | 219 | 1292 |
| Two-bin Phyllostomidae capture | 17 | 30 | 159 | 876 |
| Two-bin insect acoustic | 7 | 22 | 43 | 126 |

Seven forest labels include Amana, Belarus_E1, Bavarian, Pakitza, PedrasGrandes, SaltoMorato and San_Rafael. Paranapiacaba has only 3 complete species. Only Amana, Belarus_E1, SaltoMorato and Bavarian have effort-complete multi-layer profiles in the matched set (two acoustic, one capture, one detection). Thus neither effort-strict taxon-specific analysis nor a 7-layer measured distribution validation is identified. Relative height uses ordered sampled strata, not a common physical vertical grid.

## Joint effects (per DB SD of log trait; other two traits and mass held constant)

| Outcome | Wing ratio | Peak frequency | Bandwidth |
|---|---|---|---|
| Multi center | +.086 [-.037,.210] | -.102 [-.281,.077] | -.065 [-.212,.081] |
| Multi width | -.017 [-.066,.032] | +.020 [-.075,.115] | +.025 [-.043,.092] |
| Multi overlap (absolute differences) | -.010 [-.110,.090] | -.094 [-.241,.053] | -.055 [-.243,.134] |
| Two-bin center | +.203 [.050,.356] | -.006 [-.158,.147] | -.036 [-.161,.090] |
| Two-bin overlap | -.046 [-.152,.061] | -.033 [-.158,.093] | -.079 [-.214,.056] |

Multi exact-tip phylogenetic center: ratio +.104 [.006,.201], peak -.128 [-.270,.014], bandwidth -.059 [-.156,.038] (50 rows, 28 tips, 7 forests). Forest/species jackknife, within-family and effort-only intervals for ratio include zero. Two-bin ratio remains positive after exact-tip phylogeny +.134 [.020,.247] and within-family +.217 [.039,.395]; Phyllostomidae +.226 [.070,.381] (156 rows, 28 tips, 17 forests). Insect acoustic exact-tip peak -.219 [-.599,.162]. Available-case peak+mass estimates -.272 [-.558,.014] (45 species, 9 forests), bandwidth+mass -.154 [-.297,-.010] (34 species, 8 forests); neither is established independently on the joint 22-species sample. Trait VIFs moderate in matched insect acoustic sample (<=3.48). Earlier peak associations on other outcomes and cohorts are not negated, but cannot be promoted to a precisely identified joint effect.

Multi width and entropy/center-normalized shape do not clearly separate any trait. Rarefaction preserves all three multi center directions (300/300 draws, conditional on fixed sample); width bandwidth positive 96.7% of draws, median .028, quantiles [-.001,.066], but forest/species effect interval includes zero and CV worse than baseline. Treat only as candidate. Including BDFFP in either ordering and raising count threshold does not produce robust all-method joint width or overlap effects.

Multi overlap center-gap-adjusted estimates for absolute trait differences: ratio -.002 [-.042,.038], peak -.011 [-.115,.094], bandwidth +.018 [-.046,.082]. Center-gap coefficient -1.038 [-1.372,-.703]; substantially geometric relationship, not a competition test. The binary overlap outcome is entirely determined by center gap and not analyzed conditionally on it.

## Out-of-forest conditional prediction

| Outcome | Folds | size-only MSE | full MSE | zero MSE |
|---|---:|---:|---:|---:|
| Multi center | 7 | .03222 | .02349 | .03059 |
| Multi width | 7 | .00613 | .00612 | .00558 |
| Multi overlap | 7 | .03210 | .03222 | .03193 |
| Effort-only center | 4 | .04173 | .03586 | .04295 |
| Effort-only width | 4 | .00578 | .00746 | .00636 |
| Effort-only overlap | 4 | .03944 | .04744 | .03908 |
| Two-bin center | 22 | .06853 | .05789 | .07020 |
| Two-bin overlap | 22 | .05439 | .05376 | .05416 |

Multi center 27.1% improvement over size, 23.2% over zero; excluding test genera too, full MSE .03162 vs zero .03059, so no robust full-model transfer. Two-bin center improves 15.5% over size, 17.5% over zero; double-block full .06352 vs zero .07020. Removing finger worsens two-bin center prediction to .06863 (forest) and .07743 (forest+genus); removing peak or band does not worsen it. Insect acoustic full model .09107 vs zero .07192, while drop-finger (peak+band+mass) .05808; more complex joint model not justified for that small sample.

## Decision

Use niche center as the strongest current trait-linked dimension. Do not represent width or overlap as independently predicted by these traits in manuscript or seven-layer SDM. Needed next: obtain quantitatively calibrated multi-height effort profiles beyond 4 forests, test trait × vertical vegetation interaction on the full distribution and separate habitat use from detectability. This analysis neither infers a fundamental niche nor estimates absolute 3D utilization. All analyses exploratory using existing database, not prospective external validation.

## Reproduce

From repo root: `OPENBLAS_NUM_THREADS=1 python analysis/vertical_niche_v1/run.py` followed by `python analysis/vertical_niche_v1/sensitivity.py`. Outputs include eligibility audit, profiles, scaling, paired overlap, coverage, all coefficients, phylogenetic fits, holdout predictions summarized as MSE, collinearity, marginal sensitivities and rarefaction. Inputs are existing database/tables, prior exact-tip phylogeny and key crosswalk. No raw external source files added.
