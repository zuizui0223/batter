# Multilayer source expansion: boundary case, not a new forest replication

Parent PR126 snapshot: 0ba5f2744567ee7ebcc423a15a247f4ca0cc366a. Frozen PLAN commit ae14500d49eaad350fa492255d666b4caed662dd before fitting. Exact parent profiles blob ec223ae6bf8282e4b25e7da242dd7ae2e6f10d9f. The gate audit uses the local canonical pre-BDFFP-correction table snapshot; it is inventory only, not the training input. Parent profiles already incorporate the correction. No country/site is inferred for GEDI matching.

## Acquisition
Loja Alemán 2014: Annex 1, Table 4 + Table 5, 270 captures, 19 listed species, 3 strata and 2 agricultural systems (SAF agroforestry: 156, ST conventional: 114); 90,720 m2 net hours per stratum/system, 544,320 total. Raw source labels retained. Historical S. lilium kept without accepted key. Annex 1 selected over conflicting secondary table. Official repository record exists; full text checked via public indexed mirror, not verified against original PDF. Native layer records have 114 rows including zero counts. Pooled across plots, so no treatment replicates, no new eligible forest, no GEDI attribution. New rows are a sidecar; no canonical DB promotion. CICRA and OMÉ remain pending exact species x height table. Supi is not independent of Salto Morato.

## Transfer
Primary threshold n>=10: same-cohort joint model trained on 16 profiles, 11 taxa, 3 documented-effort forests; SAF only 4 complete test taxa, ST only 2: not scored. SAF centered ordinal center RMSE mass .1598, joint .1551, null .1077; rho joint -0.8. Width RMSE mass .03179, joint .04318, null .02150. All trait models underperform flat baseline in primary SAF center and width. Sensitivity n>=5: joint center SAF rho=-0.8 (n=5), ST rho=0.4 (n=4); neither improves on respective mass model and null simultaneously. Peak+mass improves on mass and null in ST in sensitivity but not SAF. These are tiny descriptive external predictions; no effect p-values and no inference about independent effects or environmental mechanisms. Traits available only in frozen parent profile lookup; no new values imputed.

## Common species gaps
n>=10 each system: three common species, 3/3 pairs retain sign; 2 expand and 1 compress in ST relative to SAF. Mean absolute gap change +0.1602 ordinal units. n>=5: six common species, 10/15 preserve sign, mean absolute gap change +0.0523. Pairs dependent and potentially noisy, not independent evidence of generality. No causal attribution.

## Reproduction
Run python analysis/multilayer_source_expansion_v1/run.py from repo with parent profiles and canonical layer table. Requires numpy, pandas, scipy. Output native records, profiles, coverage, all transfer scores, coefficients, pairs, source gate. Source inventory not proof of completeness; original raw data still needed for CICRA and OMÉ. No revision to 7-layer SDM until genuinely independent layered forest data acquired.
