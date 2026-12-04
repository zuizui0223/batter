# Local structure source gate and two-species diagnostic — 2026-12-05

**Decision: BDFFP_PLOT_JOIN_UNAVAILABLE; LOCAL_OPENNESS_PAIR_TRANSFER_FAIL.** No additional trait-by-structure term promoted to operational SDM. This is a source/support stop plus a separate limited empirical context test, not a new macro replication.

## Source audit
Silva et al. 2020 (10.3390/d12020067) collected 17 sites Aug 2011–Nov 2014, 191 sampling nights; the archived Table 1 has habitat-pooled counts, not species×site×height counts. Almeida et al. 2019 (10.1002/eap.1952; data DOI 10.5281/zenodo.3241782) collected ALS in 2008 and PCL in July 2015, 18 plots (nine in Dimona 100-ha fragment, nine in Forestal continuous forest), each with two 100-m transects. PCL profiles are in 1-m bands; published LAD summaries use different bands from bat captures. Location names overlap but no verified exact plot crosswalk, concurrent structure, or site-stratum efforts. Zenodo metadata/raw archive could not be recovered (web access error and local DNS unavailable). Yoh et al. 2022 (10.1371/journal.pone.0274637; Dryad 10.5061/dryad.0vt4b8h2d) records four transects and 164 paired detector points in 2013–14. Dryad catalog verified but point-level CSV unavailable; measured local LAD linkage not verified. No fabricated site joins, no fitting pooled table to vegetation observations from different sites. Prior local fragmentation archive CRC and all five recorded member hashes rechecked, not a new biological validation.

## Alternative actual plot-level check
Pinned preexisting Cistrone 2026 supplement-derived Italy files at 2b4848a1883c64d6aa52f9159fbd93e38947546c. 20 plots, two layers, 10 exact species labels, six with AR/WL/mass measured. Only two species have ≥5 passes in both species in ≥8 co-observed plots; select that one repeated pair, B. barbastellus and P. pipistrellus. 8 plots, 7 distinct stand metadata signatures (not proven independent stands). No unknown-species trait comparison possible. Frozen exploratory protocol 5c2e913edc3bf5f2dcbc6ccc509e3639dee4ce55; result 3e96687359e20aa89e14706919b59d81d22c45bc. Response species difference in recorded upper/lower log odds; equal group-weight ridge penalty 1; predictor difference in sky openness at insect trap positions. Two nights nominal per layer, no detector sensitivity or exact recorder height corrections. Context predictor not local vegetation-free flight volume.

| Condition | Held groups | Constant MAE | Context MAE |
|---|---:|---:|---:|
| >=5 each, openness, stand-signature |7|1.636233|1.742645|
| >=1 each, openness, stand-signature |9|1.574589|1.791233|
| >=10 each |4|support stop|support stop|
| >=5 each, openness, plot |8|1.594718|1.756302|
| >=5 each, mean tree height |7|1.636233|2.169075|
| >=5 each, basal area |7|1.636233|2.045528|

Primary gain -0.106412, 4/7 groups individually better, all delete-one aggregate gains negative (-0.148100 to -0.051928). Direction fails at cutoff1. No inferential or causal test; two fixed species cannot identify a morphology-by-structure slope across taxa. Reaggregation of all 38 scored folds from saved plot predictions exactly reproduced MAE (maximum absolute discrepancy 0). No independent model refit this turn. No new generalized positive result. Keep source-limited prior digit findings and four-band secondary signal unchanged. Close further same-panel tuning.

Next admissible local structural test requires original species×sampling-station×layer records with effort, local measured structure at corresponding stations and documented taxonomy/height/date keys. For macro work, preserve current observation-scale conditional allocation and publish scenarios/uncertainty rather than treating unvalidated local structure as fitted height response. Main and operational SDM unchanged.
