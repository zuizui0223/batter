# DSEL1 / DSEL1B — conditional fruit identity transfer (2026-12-14 JST)

Bat-only food-resource research. New estimand on the previously acquired Ghana campaign, not independent replication of NDT5 or new field observations. Amponsah-Mensah et al. (2019), article DOI 10.1002/ece3.5150; data DOI 10.5061/dryad.8sk41pc.

## Source and protocol
DSEL1 protocol/intake commit 9e8a6d95f989b85f87c498a42eae0b160f22ff22; run 49178017662, job 151283973396, artifact 16703171142. Both documented Dryad processed-file requests for Novella-Fernandez and Vesterinen returned HTTP 401. File manifests were obtained, but no new Myotis diet matrix admitted; no access workaround or absence inference.

DSEL1B protocol frozen at 056e7e30443c958c57c46d84b2b24ee2db05aa92 before scoring. Previously verified Ghana archive recovered from run 48020872644 artifact 16149182660; archive SHA256 8d9b5316985bf9da77db9523d52d61bb71886104f244f2c1163169e0a587b3b6, workbook d30b4d5e48fd7fbb3ef8c01cd8f44102de1e7d960245ef4a677bb9ba78501b68; CRC verified. NDT5 compared fruit/flower categories and portfolio variability, not this fruit identity prediction.

21 measured months, 17 monitored fruit labels, 13 categories after collapsing five Ficus labels. Captured-bat 370 rows, 400 reported items, 262 matched fruit incidences. Roost 1069 reported items, 1008 matched fruit occurrences. 18 eligible months in each stream at >=5 matched incidences. Unmatched and ambiguous labels excluded from conditional composition, not assumed unavailable. Source row is not a verified unique animal ID. Mean fruiting abundance per monitored tree is a resource proxy, not total landscape crop or accessible intake; Ficus sum not calibrated abundance.

## Models and primary scores
U uniform, A contemporaneous monitored proxy, D other-year mean diet, M equal mixture A/D, S current proxy times geometric mean of smoothed training diet/proxy ratios (closed). Primary smoothing .02, sensitivities .01/.05, minimum counts 5/10/1, proxy raw/training-mean-scaled/presence. Equal month within held block, then equal blocks. Whole-year and purged-quarter holdouts; H2 squared Hellinger loss, lower better.

|stream|split|U|A|D|M|S|
|---|---|---:|---:|---:|---:|---:|
|trap|year|.571763|.400819|.219004|.267164|.287089|
|roost|year|.541593|.309949|.345155|.293277|.283855|
|trap|purged quarter|.573632|.383064|.229453|.263110|.300055|
|roost|purged quarter|.544252|.319528|.385715|.313421|.308149|

S beats A in 27/27 year-holdout sensitivity arms for each stream, but beats D in 6/27 trap and 17/27 roost arms. Strict forward train 2014, test 2015: trap D .204482 versus S .394517; roost D .307027 versus S .311426 (M .278704). Forward S beats D in 3/27 and 12/27 arms respectively. Purged-quarter primary S beats both A and D in 4/8 blocks for each stream, not a majority. Only two calendar years and one colony/species, broad independent-context gate fails. No causal selection, individual preference, true consumption, species differences or vertical mechanism inferred. Observation streams and sensitivity arms are not independent replicates.

## Executed evidence
Local Python execution 9270 model-month scores, 531 scored fold/settings combinations, three skipped fold-scale cases. Identity checks 31029, max 6.66e-16; alternative formula and aggregation readbacks 19620, max 3.33e-16. Initial summary export stopped on pandas/numexpr query evaluation; summary query engine corrected, entire pipeline rerun without changing model, inputs, splits or thresholds. No independent ecological refit.

Exact local reproducibility package batter_dsel1b_food_selection_20261214.zip, 835671 bytes, SHA256 c2dfa9ca42cc35bcf2607ed811283ca6ba87e5b6456895277206e96b73071a41, ZIP CRC passed. Script fd641757d5a854e1679defe3707e0aba7b0b85c8e4b5e8c17d828c7a5d395090; result JSON 4125883965e0edf2e2c343faf8b303cd609988a2b41d4736cb3f37f0b998c4f0; sensitivity receipt e4585e2524b438ca94575175e3f8a7c9cb42b0c07b110487cc5f60980fd03a17. The package contains derived profiles, actual code, predictions and support ledgers, not original workbook. Package supplied locally, not deposited in repo.

Decision: PROXY_ONLY_BASELINE_IMPROVES_WITH_HISTORY / NO_GENERAL_TRANSFERABLE_SELECTION_ADVANTAGE_OVER_DIET_HISTORY / SAME_CAMPAIGN_AND_TWO_YEAR_SUPPORT_LIMIT. Next distinct empirical target is co-located, contemporaneous measured prey availability and observed diet of multiple bat species, with common support and held-site validation. Do not retune Ghana thresholds. Original manuscript and operational 3D SDM unchanged.
