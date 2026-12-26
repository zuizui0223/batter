# GEDI vertical structure × acoustic morphology: niche-center context response

Base main 2a476f31ee330a6aa29651c5f332cfcd3976f456 (2026-12-26), DB v1.2. Follow-up to vertical_niche_v1. Existing DB only, no new footprint download or DB modifications.

## Result and scope

A candidate interaction is negative peak-frequency × upper-canopy PAVD for relative upper-layer use in capture data. It is more consistent than the bandwidth interaction, and survives an exploratory forest-label max-statistic test on all species, but not the species-fixed sensitivity. Predictive improvement is small over the trait-only model and does not survive the no-trait baseline under a genus purge. Cannot identify upper density versus gap independently. Full multi-layer niche breadth/overlap response is **not estimable as a robust cross-forest comparison** with current matched data.

## Inputs and data gate

- Exact DB forest IDs: 11 landscape GEDI PAVD profiles (16 layers, 12-km cells, 2019–2023), 10 forest summaries derived from footprint analyses (681–4450 shots/site). Use `two_trait_sdm environment.csv` primary support and `two_trait_sdm shots.csv.gz` 30–35 m density (upper30) for primary context. Other metrics are the stored 25–30 m layer density upper25 (gedi d25), gap, pgap, heterogeneity; use original named indices without assuming a directly measured geometric void. No reconstructed local points or dates. Near/highQ/early/tall support sensitivity uses their own upper25 data, no borrowed upper30 values. Standardize environments with 10 primary-forest SDs, trait scales inherited from vertical_niche_v1.
- Multi-layer complete traits and >=10 counts per profile: 13 profiles, 12 species, 2 forests (Amana acoustic and SaltoMorato capture) after excluding BDFFP ambiguous middle layer order and requiring >=4 species/panel. Both have effort. Minimum 3 species adds Paranapiacaba (no effort): 16 profiles, 3 forests. Including BDFFP in either order yields 41 profiles, 3 forests at min4; 44 profiles, 4 forests at min3; effort-complete remains two forests. No credible joint interaction inference for full-profile width or overlap. Record gate rather than fit underdetermined models.
- Complementary binary center from prior forest_species upper_share, >=10 records; same complete-case traits (wing digit ratio, peak frequency, bandwidth, mass), minimum 4 species per panel. Average eligible panels equally per forest/method/species to prevent pseudoreplication. Main capture 76 species-forest observations, 32 species, 7 forests (Amana, BDFFP, Madre_Selva, Paracou, Pinkaiti, RioDoce, SaltoMorato), 22 species repeated across forests. Phyllostomidae 66 rows, 26 species, 7 forests; min3 82 rows, 32 species, 9 forests. Acoustic-only 12 rows, 7 species, 2 forests, insufficient for interaction. Capture avoids frequency-dependent microphone detection but net selectivity and sampling effort variation persist.
- Two-bin gap = absolute difference of upper shares, also exactly 1 minus overlap, not an independently measured distributional width. 529 pair-forest rows. Repeated dyad sensitivity 270 rows, 120 pairs, 22 species, 7 forests.

## Models and uncertainty

Within-panel centered regression of upper-share (not metres), equal forest weights, all four log traits in baseline, add peak×environment, band×environment, two acoustic interactions, or compare wing interaction and all three. Pair gap uses absolute trait differences, same-family adjustment when estimable. Jackknife larger of forest-delete and species-delete SEs and t interval, not joint two-way/phylogenetic covariance. Same-species sensitivity projects forest and species effects, so static traits absorbed; add all three interactions. Repeated dyad sensitivity analogous forest and pair effects. No direct forest structure causal identification, no adjustment for additional climatic/geographic confounders. Exploratory models on existing data.

Permutation: exactly 7! forest labels, joint peak+band interaction partial R², maximum statistic over 5 correlated structure variables (shared permutation), conditional on trait baseline. Same-species fixed-effect sensitivity uses wing×environment in null and tests added acoustic interactions. Exchangeability of forest labels is a diagnostic assumption—not guaranteed across ecological regions; no prospective confirmation. Separate forest-label permutation does not exclude species sampling confounding, so species-fixed sensitivity matters. Validation withholds forest and additionally all test genera, common model folds; score centered within-forest outcomes, no absolute height/abundance prediction. Zero model = no centered variation.

## Findings

| Context | Peak interaction | Band interaction |
|---|---|---|
| 30–35 m density | -.166 [-.399,.066] | +.032 [-.201,.266] |
| 25–30 m density | -.175 [-.428,.078] | +.039 [-.268,.347] |
| Stored gap | -.140 [-.367,.086] | +.019 [-.181,.218] |
| 30–35 m, add wing interaction | -.183 [-.452,.087] | +.044 [-.297,.385] |
| 30–35 m, same-species and forest FE (66 rows, 22 species) | -.135 [-.423,.154] | -.035 [-.401,.331] |
| 30–35 m, Phyllostomidae | -.208 [-.509,.093] | +.177 [-.247,.601] |
| 30–35 m, min3 9 forests | -.127 [-.315,.062] | +.019 [-.195,.234] |

Each coefficient is upper-share relative response per one SD trait × one SD environment. All displayed jackknife intervals cross zero. Upper25 peak interaction remains negative under near (-.129), highQ (-.174), early (-.171), tall (-.207) filters; intervals cross zero. Wing interaction in all-trait main -.101 [-.406,.203], same-species +.034 [-.288,.355].

Joint acoustic interaction partial R² and forest-label permutation:

| Metric | Partial R² | nominal permutation P | max-adjusted P | same-species max P |
|---|---:|---:|---:|---:|
| 30–35 m density | .088 | .0117 | .0389 | .2438 |
| 25–30 m density | .089 | .0107 | .0345 | .3931 |
| gap | .075 | .0448 | .1252 | .2925 |
| pgap | .063 | .1030 | .2597 | .8266 |
| heterogeneity | .078 | .0377 | .0966 | .9022 |

This is a candidate community-level association, not strong independent evidence that peak frequency causes within-species use changes. In matched 7 forests, Pearson r(upper30,upper25)=.986 and r(upper30,gap)=.879. Simultaneous upper30 and gap: peak×upper30 -.201 [-.845,.443], peak×gap +.040 [-.577,.656]; cannot discriminate them.

### Withheld forest prediction (center)

| Model | LOFO 7 | LOFO+genus purge 6 |
|---|---:|---:|
| No traits | .09196 | .08626 |
| Four-trait baseline | .06858 | .10443 |
| Add peak×upper30 | .06165 | .09176 |
| Add peak & band×upper30 | .06480 | .08860 |
| Add all three×upper30 | .08369 | .09130 |

Peak interaction alone reduces LOFO MSE by 10.1% vs trait baseline, improves 4/7 forests. Two acoustic interactions improve by 5.5% (4/7), and genus purge 15.2% vs trait-only but still worse than zero .08626. Pair spacing: adding peak×upper30 produces MSE .06875 vs trait-only .06992 and zero .06701, not an improvement over zero. With same 120 repeated pairs, peak-gap modulation +.044 [-.124,.213], band +.026 [-.404,.457], wing -.044 [-.707,.619]. No evidence of reproducible same-pair spacing plasticity.

## Interpretation and next test

The defensible finding is an exploratory negative peak-frequency gradient in denser upper canopies, consistent in direction across several support definitions, but with few independent forests, correlated vegetation descriptors, and weak within-species evidence. Do not promote to independently established acoustic regulation of niche breadth/overlap. Distinguish morphology-associated center from candidate context-dependent acoustic response; use the simple peak×density specification only as a candidate in SDM, never as validated seven-layer prediction. Next need more site-linked 3+ strata with calibrated efforts and comparable GEDI footprints, particularly outside this 7-forest set; use explicit vertical sampling footprints/height offsets and repeat species. No new source collection undertaken here.

## Reproduce

From repo root:
- OPENBLAS_NUM_THREADS=1 python analysis/gedi_niche_response_v1/run.py
- OPENBLAS_NUM_THREADS=1 python analysis/gedi_niche_response_v1/permutation.py
- OPENBLAS_NUM_THREADS=1 python analysis/gedi_niche_response_v1/repeated_pair.py

All results, cross-validation, data-gate and matched source summaries are stored in this directory. Exact source file/database provenance retained in code; source descriptions are those in DB. 
