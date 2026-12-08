# Context supplement — v0.6
8 December 2026. Outcome-aware synthesis of PCC1–11. Imported from the parallel paper branch at commit 2a3ecf89147ea45212b28e3cad1824068f0e114b; original parent archive 5d42fa9e8d8fec081a49df89419e4215e443f793. PCC1 is already represented by VS01 in the main evidence ledger and is not new independent evidence. See [ledger](PCC_EVIDENCE_LEDGER_v0.6.csv) for immutable source blobs. Its prospective source paths resolve against the pinned parallel-branch commit, not necessarily this branch. All PCC1–7/9 analyses share previously assembled bat observations; the other source checks do not constitute an independent field test of the same estimand. Keep the v0.4 supplement, v0.5 source ledger and earlier incomplete integration audit. No claim that all 118 earlier positive inventory entries have been integrated.

## S6.1 Model hierarchy and limits of inference
PCC1 separates average phylogenetic covariance K, independent species S, common forest F, independent species-forest SF, and phylogenetic context KF (elementwise K times forest identity). Response and working variance are the capped-count log odds from Methods 2.4; 20 normalized dated-tree kernels averaged. Baseline and context terms are independent in the working model, not a fitted intercept/slope correlation. Context is shared deviations among relatives in represented forests, not necessarily responses to a measured environmental gradient. Plug-in nuisance-projected score uses 9,999 fitted-null Gaussian draws; two-start convergence and archived M0 replay passed; independent M1 optimizer and all separate-tree full fits were not performed. No calibrated between-method test.

|Method/condition|REML objective gain|Context share total latent %|Score z|Conditional reference p|
|---|---:|---:|---:|---:|
|Capture primary|7.167882|31.34|5.9825|.0002|
|Capture min10|4.741130|22.81|4.6280|.0019|
|Capture cap100|7.034392|27.83|6.2648|.0001|
|Capture uncapped|6.869614|26.41|6.1492|.0001|
|Acoustic primary|.937534|40.41|.9134|.1623|
|Acoustic min10|1.089414|41.13|.9617|.1536|
|Acoustic cap100|.343350|20.15|.6123|.2412|
|Acoustic uncapped|.016727|1.86|.1928|.3944|

The expanded capture fit has 62.55% baseline K, 4.64% S, 0% F, 1.47% SF, 31.34% KF. Do not sum the original 71.81% from M0 with the KF share. Boundary zero common forest variance may be absorbed by KF. Context share within forest-dependent variance is not causal. Matched-pair change statistic: for species s in shared roster of forests f,g use d_s=y_sf−y_sg, correlate (d_s−d_t)^2 against 1−K_st within each pair, average with incident-forest weighting. Global consistent tip permutation across dependent pairs; same outcomes, not conditioned on geographic roster history. 

|Method/minimum|Forest pairs|Forests|Shared taxa|r|20-tree range|Permutation reference p|
|---|---:|---:|---:|---:|---|---:|
|Capture 5|35|11|40|.178201|.156593–.195066|.0202|
|Capture 10|10|6|25|.193292|.164130–.207011|.0362|
|Acoustic 5|5|6|15|.176232|.137997–.205080|.0967|
|Acoustic 10|3|3|7|.319554|.272332–.343341|.0759|

Capture leave-one-forest ranges .091724–.234896 and .080683–.283926; acoustic min10 minimum −.023008. Capture evidence supports lineage-structured recorded context, not a physiological reaction norm. Source: [PCC1](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/phylogenetic_context_conservation/DECISION.md).

## S6.2 Environment-gradient candidates
PCC2–4 compare A (K,S,F,SF,KF) with B (+S zz'), C (+K zz') and D (both). z standardized by unique training forests; common fixed covariate effects; baseline/slope independent in the working covariance. Integrate held-out latent Gaussian and effort; forest-equal CE/MAE. The block holds Pinkaiti, Rio_Itaya, Madre_Selva, Mocoa, Caparu jointly. All fixed count/axis sensitivities retained; no outcome exclusion. Each primary comparison requires improvement in both holdout designs, majority forest gains and compatible MAE. Boundary estimates do not establish true zero variance. No calibrated slope CIs or likelihood tests. The coarse GEDI contrast uses mean PAVD 15–25 vs 0–10 m normalized by sum. Canopy-top normalized semivariance is mean squared adjacent 10-m height difference divided by twice the marginal variance within 1 km, measured from modeled CHMv2 canopy-top height (~1.2 m native), not free volume. Coverage 97.31–100%. Sources and observation years differ. 

|Axis/roster/design|CE A|CE B|CE C|CE D|
|---|---:|---:|---:|---:|
|PAVD 72 taxa/11 forests, one|.673078|.680218|.687107|.680218|
|PAVD, five|.710911|.710911|.710911|.710911|
|Height 72/11, one|.673078|.671708|.642325|.648883|
|Height 72/11, five|.710911|.729341|.710911|.729341|
|Height 73/13, one|.659009|.658182|.675876|.675876|
|Height 73/13, five|.704394|.719501|.704394|.719501|
|Roughness 73/13, one|.668485|.668485|.668485|.668485|
|Roughness 73/13, five|.728699|.728699|.728699|.728699|

PCC2: all five full-fit sensitivities have zero phylogenetic slope. Primary A→C changes materially only in RioDoce (worse); remaining ten numerical ties. PCC3: positive full-fit slope in both rosters and three count sensitivities; 8/11 common-roster gains, expanded 4/13 (4 ties). Expanded roster differs in coverage and fixed adjustment (woody fraction instead of density profile); not a pure sampling-size comparison. Block ties, no sensitivity CV. PCC4: zero both added variances in primary and four sensitivities; no material forecast changes. No direct matched local clearance data admitted. [PCC2](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/phylogenetic_gradient_pcc2/DECISION.md), [PCC3](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/phylogenetic_geometry_pcc3/DECISION.md), [PCC4](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/phylogenetic_geometry_pcc3/PCC4_DECISION.md).

## S6.3 Functional and diet context, distinct from measured resource access
R is the Hellinger affinity of ten diet fractions. T=exp(−sum squared distances in log AR, log peak frequency and log mass / 6), with standardized training-species features. J=R*T; fixed global trait covariances for baseline adjustment. N includes original phylogenetic forest context; R/T models add corresponding forest-specific kernels; RT both; RTX adds product. Whole-genus holdout has other observed genera in target forest, not a novel-forest test. Full diet capture 175 rows/55 taxa/16 forests; joint 144/36/14 (142 scored). Acoustic diet not identifiable (residual information 1.39e−30); joint 22 rows/11 taxa/3 forests not admitted.

|Joint model|Residual KF|Held CE|Held MAE|
|---|---:|---:|---:|
|N|.744961|.677827488|.252690191|
|R|.744961|.677223529|.252645111|
|T|.279774|.666808611|.244498898|
|RT|.250999|.668354911|.244931840|
|RTX|0|.680158445|.251903426|

N→T secondary gain 8/14 forests, all forest-deletion means positive; R→RT primary gain .008869, 7/14 fails majority; T→RT worse, RTX worse than RT. Diet-only larger panel ties (.622043175). Full-fit reallocation is not causal. PCC5B repeats fixed count/global prior sensitivities: N→T CE gains .015777 (min10,7/12), .014108 (cap100,8/14), .008755 (prior .25,7/14); R→RT gains .007617/.012914/.007338, majority only min10. Prior4 incomplete due to Carollia two-start objective disagreement .003330; do not aggregate. [PCC5](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/resource_access_context_pcc5/DECISION.md), [PCC5B](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/resource_access_context_pcc5/PCC5B_DECISION.md).

PCC6 holds global trait adjustment and kernel denominator fixed while removing axes from context similarity. All 8 subsets, 2 backgrounds, 3 count conditions; 1,056 fits; full/empty forecast replay within 1e−6. Shapley values sum to net loss change, not percentages of variance. 

|Condition/background|AR|Peak frequency|Mass|Mass positive forests|
|---|---:|---:|---:|---:|
|primary N|−.000281|−.000529|.011828|7/14|
|primary R|−.000054|−.000753|.009676|7/14|
|min10 N|−.000122|.005055|.010844|8/12|
|min10 R|−.000783|.002608|.005792|7/12|
|cap100 N|−.000152|.001389|.012871|7/14|
|cap100 R|.000078|.002064|.010773|7/14|

All mass forest-deletion means positive, MAE attribution positive, but CE majority requirement fails primary and cap100. No promotion; not evidence that wings or sensory traits are unimportant. [PCC6](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/trait_context_attribution_pcc6/DECISION.md).

## S6.4 Directional mass response and observation-design rivals: corrected authority
PCC7 uses fixed species and forest intercepts, iid/phylogenetic forest-deviation covariance, and interactions of plant fraction with all three axes. B adds mass interactions; joint sensitivity also includes AR and PF interactions in A/B. Known taxa in held forests, predictions and observations centered on same roster. No comparison of REML objectives across fixed effects. PCC9 instead uses forest-condition intercepts and panel-centred prediction. Common effort correction is algebraically absorbed; invariance is not proof of unbiased capture. Reported maximum net heights from eight forests are heterogeneous definitions; endpoint/ETH canopy mean is a cross-scale ratio (0.529–1.198), not actual relative placement. No true height-specific effort distribution or mass-dependent detection calibration.

PCC10C discovered raw mass rather than previously audited analysis_mass_g used in PCC7/9. Archived mass audit flags Diclidurus ingens, Peropteryx leucoptera, P. macrotis (230.99→5.4g), Vampyriscus brocki (unresolved 48 vs 10g, approved missing). Adopt existing audited column exactly, not substitute unresolved 10g. PCC5/6 joint rosters unaffected; joint PCC7 and min10 unaffected; diet-only results do not depend on mass. Corrected primary/cap100 remove V. brocki rows in three forests (133→130;30→29 taxa); height subset two rows (82→80;21→20 taxa). 136 targeted refits and 46 aggregate checks; original records retained. The following table supersedes earlier PCC7/9 estimates.

|Condition|Original mass×canopy|Corrected estimate|Conditional 95% interval|
|---|---:|---:|---|
|PCC7 primary|−.346809|−.284656|−.558597,−.010715|
|PCC7 cap100|−.398487|−.328377|−.617744,−.039011|
|PCC7 joint (unchanged)|−.379483|−.379483|−.653923,−.105042|
|PCC7 min10 (unchanged)|−.371168|−.371168|−.702409,−.039927|
|PCC9 E0|−.346607|−.284360|−.558443,−.010277|
|PCC9 E1|−.324936|−.281253|−.617770,.055264|
|PCC9 H0|−.305167|−.237794|−.606121,.130533|
|PCC9 H1|−.303785|−.230266|−.599270,.138738|
|PCC9 H2|−.348513|−.328444|−.745950,.089062|

Conditional intervals exclude variance-parameter/source uncertainty. Corrected PCC7 11/11 negative training coefficients, range −.405142 to −.190237; block −.307402. Per mass doubling and 4.165m canopy contrast, relative odds ratio .78356 (not old .744385). Single-forest MSE A→B 1.165537→1.260731 (6/11 wins), block 1.339482→1.374966 (3/5), both fail. Cap100 also worse. PCC9 E0→E1 one MSE 1.235735→1.477847 (3/11), block 1.342506→1.757125 (1/5). Effort ratio interactions do not remove negative point estimate. Corrected height H0/H1/H2 MSE 2.034269/2.289902/1.890067; H2 gain 7.09%, 6/8, deletion minimum .004489, MAE 1.005620→.981946. H2 passes only the single-forest screen; no five-block or sensitivity CV. Previous assertion both height proxies worsen prediction is superseded. This data-quality-sensitive observation-design signal leaves size-specific catchability unresolved. [Original PCC7](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/mass_directional_response_pcc7/DECISION.md), [PCC9](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/net_observation_rival_pcc9/DECISION.md), [corrected authority PCC10C](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/cross_method_size_pcc10/DECISION.md).

## S6.5 Resources and cross-method source boundaries
PCC8 Diniz data DOI 10.5061/dryad.sxksn03gp v4: 25 admitted paired plots, 6,939 captures matched to measured species-average moth body lengths. Pooled mean log size change canopy−understory −.021596 (−2.1364%; plot-bootstrap conditional interval −.049251,.006549; sign-flip reference p=.1581), q90 +.1673%, species-equal +1.1897%, >=20 mm share +.7183 percentage points. 114 typo level rows excluded literally; remap sensitivity similar. Arctiinae −2.97% p=.0522; Sphingidae and two-group decomposition insufficient. Not measured bat prey or independent forest replication. Böttger DOI 10.5061/dryad.w3r22816r raw 12,472 individuals, no body length; only 16 exact same-date paired plot keys plus 16 singleton keys, cross-study proxy stop. Sivault DOI 10.5061/dryad.xpnvx0kq2 lacks body size and species-resolved bat-layer histories. Prior fruit-envelope result did not support expanded upper-bound repertoire; not a physiological limit. [PCC8](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/resource_size_strata_pcc8/DECISION.md).

PCC10: only three matched forest-species capture/acoustic combinations (one min10) in two shared broad landscapes, no concurrent matched campaign or calibrated detection. Erasmy DOI 10.5061/dryad.cjsxksn6m had 57 complete date quartets in eight plots; min5 each context only eight pre-pruning species-plot rows, zero after gate; min1 20/5/5 fails six-species gate. No regression; gap vs closed canopy is not measured canopy height.

PCC11 Yoh DOI 10.5061/dryad.0vt4b8h2d: verified version2 and expanded version5 exact SHA256, 287,699 classified passes exactly reconcile all 2,664 clean groups. No zero counts in clean, 791/1,873 represented species-station-season keys with both layers, 42 four-positive exact signed-distance rows before trait/threshold screen; primary only 11 rows/four taxa/two transects/one site. No absent cell treated as zero. D=log(Cprimary/Uprimary)−log(Csecondary/Usecondary), equal distances then seasons and transects. Saccopteryx leptura 4.72g −.038410 (4 comparisons), Peropteryx macrotis 5.4g +1.290423 (3), Myotis riparius 6.335g −2.033946 (3), Saccopteryx bilineata 7.9g −1.890699 (1). Min1 adds two larger species with opposite directions. No mass slope or p-value. Raw filename and Code are not validated observation-effort identifiers. No deployment/uptime or non-detection denominator or contemporaneous canopy height. No independent confirmation of PCC7. [PCC10](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/cross_method_size_pcc10/DECISION.md), [PCC11](https://github.com/zuizui0223/batter/blob/2a3ecf89147ea45212b28e3cad1824068f0e114b/prospective/acoustic_forest_transition_pcc11/DECISION.md).

## S6.6 Interpretation and promotion rule
Baseline position, broad functional-space label, environmental response, resource geography and recorded allocation are different outcomes. The strongest newly integrated evidence is capture context covariance plus the same-outcome matched change statistic. Do not promote null proxies, secondary trait-context signals or conditional estimates to established mechanisms. No fitted continuous-height SDM, no estimate of population or individual plasticity, no independent confirmation of acoustic/capture equivalence. Separate true activity intensity from height-specific sampling and detection in future data. The parent PCC integration did not perform an inventory-wide audit; the separate source-reconciliation supplement in this branch now covers additional inventory claims. No submission.
