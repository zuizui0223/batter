# MR8 independent verification

2026-12-06 JST. Independent numerical reviewer read b61b.zip and mr4.zip and recomputed quantities without calling the analysis implementation. Independent design/code reviewer checked the frozen estimands, weighting targets, coverage denominators and fixed-list assumptions. Root and map reviewer inspected the finished charts.

## Numerical results: PASS

- Raw measured AR and WL_N_m2 independently standardized over 264 bats; maximum coordinate difference 8.9e-16.
- All 54 matched area wing/resource means independently recomputed on identical pair rosters and co_parent_count weights. Maximum output differences: wing3.8e-15; resource6.7e-16; n_eff4.3e-14. Pair counts matched exactly.
- All 74 candidate rows with missing food on either side retained undefined resource distance; none replaced with distance1.
- Within-lineage average ranks matched after rounding area means to12decimals. Costa Rica, Honduras and Nicaragua share wing rank0.1346153846153846.
- Thin-display flags: New World1/27; Old World23/27. Single-pair areas:1/27 and14/27.
- Original equal-group / equal-area / co-incidence opportunity retention independently verified:48.6648113429% New World;49.5698232400% Old World. Both-food retention97.1738761218% and99.4578460039%.
- MR4 independent endpoint-key intersection reproduced2,333 retained New World comparisons /28pairs and62 Old World /4pairs.
- Equal-pair mean absolute J change independently reproduced0.04142926365653777 and0.05224553339044071.
- Original candidate contrast weight retention18.5533828722% and29.0123456790%; original both-food weight retention25.6880733945% and80%.
- Shared species-pair wing distance was unchanged across every retained contrast endpoint.

## Review corrections completed

Numerical ties are preserved at1e-12 precision. Directional example lists filter for the corresponding rank-gap sign. Areas with no eligible candidate pair are labeled NO_CANDIDATE_PAIR without claiming that food data alone caused the absence. Polygon maps distinguish missing support, thin support, single-pair cases and genuine0% retained opportunity.

## Limits retained

No independent observations are created by repeated pair-area rows. n_eff measures weight concentration. All original inference gates remain stopped. No p-value, new model fit, vertical calibration or actual-diet inference was performed. Independent verification establishes arithmetic and source consistency, not biological representativeness.
