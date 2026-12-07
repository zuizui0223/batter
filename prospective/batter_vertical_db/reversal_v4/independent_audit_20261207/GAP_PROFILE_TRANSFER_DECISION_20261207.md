# Gap-induced relative profile shift: held-stand decision (2026-12-07)

## Scope and original source
Erasmy et al. 2021, Ecology and Evolution, DOI 10.1002/ece3.8363, https://pmc.ncbi.nlm.nih.gov/articles/PMC8668798/; source data DOI 10.5061/dryad.cjsxksn6m. The paper already reported species, habitat and seasonal stratification and a higher position of activity in gaps. Our new analysis is a retrospective held-stand test of the transferability of paired profile changes, not discovery of the original gap effect or independent geographic replication. Source states four broadleaved and four mixed coniferous plots, >7 km apart, mean detector positions 3,11,19 m, activity index in 1-minute intervals; nominal matched deployment, actual operating minutes and species-specific detection volumes unverified. Use v4 pinned raw gzip blob fc1ab4139bc9a91da9512b01eb2c366438ef1af9. Of 388 detector-night rows, 49 stand-nights have all six structure×height cells. 13 exact codes produce 637 species×night rows, 1192 activity intervals (345 closed, 847 gap), not 1192 individuals.

## Primary conditional analysis
Contract GAP_PROFILE_TRANSFER_DESIGN_20261207.md, commit c4cf64ecffad87bbc5b8bd8311a679a6e04699b8. Require both structures detected and >=2 combined occupied bands. 64 informative species×stand-night tables, 9 species, 8 stands, 798 activity intervals. Condition on structure totals and combined band totals. A describes gap-minus-closed change in log high/low, C change in log middle/geometric mean extremes. Exact conditional noncentral hypergeometric likelihood; score negative log probability divided by total table count, nights averaged within species, species within stand, stands equally. No target fitted coefficient or intercept; observed target margins define conditional score, not full abundance or unconditional profile forecasting. Ridge common .25, deviations 2, sensitivity .5 and 8. Leave out entire stand. Same exact source, acoustic only.

| model | held-stand loss, cut 1 | held-stand loss, cut 3 |
|---|---:|---:|
| no shift | .21345749 | .16242864 |
| common A | .15281105 | .10693421 |
| common C | .22545580 | .19772362 |
| common A+C | .16907262 | .16531079 |
| common A+C + species A | .19005442 | .16782527 |
| common A+C + species C | .17865598 | .16464707 |
| common A+C + species A+C | .18582684 | .16415238 |

Common A improvement 28.41%, 5/8 stands. Cut >=3 in each structure: 18 tables, 2 species, 4 stands, 481 activity intervals; 34.17% improvement, 3/4 stands. Full fit A=+2.16345 (log ratio of high/low odds in gap relative to closed), coefficient is descriptive, no causal confidence interval. Primary gains all 4 oak stands and only 1/4 pine-spruce stands; some stands have just 1 table. Common location more portable than curvature in this test; no evidence that true shape is fixed or that location is always sufficient. Species-specific deviations worsen mean held-out loss with ridge .5,2,8. 
Scripts gap_profile_transfer.mjs and JSON (commit ec6adb44a92b43db2d49ed79880f4befd3582fce), Vandermonde normalization and finite-difference gradients passed; all fitted gradient norms max <1e-7. JS executed in connector runtime; standalone Node wrapper not independently run in a checkout.

## Retrospective habitat sensitivity
Contract GAP_HABITAT_SENSITIVITY_DESIGN_20261207.md. Oak vs pine-spruce interaction, ridge 2, retain >=2 training stands per type per fold. All 9 species: A-only .152811 -> A+type .162392 (worse overall despite 6/8 improved). Both types share only Pipistrellus pygmaeus and Barbastella barbastellus informative tables. Restricting to these 2, 7 stands, 46 tables, 712 intervals: A-only .157233 -> A+type .151894 (3.40% improvement, 5/7 stands). Descriptive full-fit A oak +2.26863, pine-spruce +.78139. Shape plus type worsens .190118. Cut >=3: only 1 pine-spruce stand, structural stop. No robust forest-type modification or causal attribution to leaf structure; species turnover, spatial, seasonal and detection confounding. Script and receipt gap_habitat_sensitivity.mjs/json (commit 99473d922064806ed1998fc18669b050447ee384).
 
## External-source search and remaining gap
Search revisited Silva 2020 (existing BDFFP, 4 strata), Pedras Grandes (existing, different sampling years across heights), Salto Morato Supi 2026 (existing capture campaign), Yoh 2022 (existing BDFFP, two layers), Gomes 2020 (existing Nouragues, two layers), new Cansiglio forest metadata https://zenodo.org/records/21808015 (site/treatment/time/species/call parameters listed, no verified layer column or paired detector design; actual archive not inspected), Apennines prey study 2026 (existing two-layer), Black Forest Hendel 2024 Dryad xksn02vr1 (guild-level response, no verified species×three-layer counts). The retrieved search results do not establish that no qualifying external sources exist. No new independent three-layer source acquired or added to database. Stand-specific physical vegetation data were not acquired; gap is a categorical proxy. No new capture net-night source or overdispersion estimate. No full three-dimensional SDM fitted.
 
## Decision
Prioritize a portable **relative vertical direction** component plus an explicitly environment-dependent (but not yet validated) profile-shape component. Capture result from prior turn and this separate-method regional acoustic diagnostic are consistent, not the same estimand or independent global replication. Do not promote shape plasticity or competition/speciation. Next: acquire replicated source-matched physical vegetation and multi-layer activity/capture observations, and fit held-source shape×vegetation only when adequate independent support exists. Preserve prior results and main/PR104 branch untouched.
