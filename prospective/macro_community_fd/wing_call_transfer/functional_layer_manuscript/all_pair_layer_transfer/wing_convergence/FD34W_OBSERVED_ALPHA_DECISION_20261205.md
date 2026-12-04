# FD34-W — observed upper-minus-lower functional diversity, 2026-12-05

**Decision: UPPER_LAYER_WING_FD_DIRECTION_NOT_GENERALIZED.** Retrospective direct recorded-layer diagnostic of FD33-W's upper>lower prediction. The raw direction is often positive, but no non-donor primary stratum passes the predeclared robustness gate. No new q model or source-independent field campaign; do not recalibrate the atlas or modify operational SDM/main.

Protocol f9a205b535040e7fe29ac8c1d779e840794931d1, exact compact input 1aef9caadd9b05b2d2b8d6a8c872c237746abdc8 (6565 bytes, FNV1a32 0eab1e39, local JSON SHA256 a62ec47baa470c75705ce1844090ee145623dce257539e2f1c26d8b52ce8d5c7 including newline). Field source blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d. Original physical archive CRC passed, exact primary_LSA_physical.csv SHA256 99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b. Actual local CSV exact intersection matches all 53 names out of 123 eligible field-tree taxa; 144 matched species-condition rows, 26 candidate panels, all common effort within panel. FD33-W 18 taxa and 10 training forests pinned, 18 source AR/WL values rechecked. No new imputation or alias guesses.

## Endpoint and null

Equal species horizontal pool. Effort-adjusted upper allocation q_i = H_i/(H_i+e L_i); e is nominal upper/lower effort ratio, not a species-specific detection correction. Define pU=q/sum(q), pL=(1-q)/sum(1-q), D squared Euclidean distance on log AR/WL scaled by the 18 atlas taxa, divided by 2, gamma=mean(D). Delta=100*(pU'DpU-pL'DpL)/gamma. It is normalized alpha-FD contrast in percentage points relative to gamma, NOT beta/gamma; can exceed 100. Permute q over the fixed roster. Since D_ii=0 and all off-diagonal D values exchangeable under reassignment, E[Q_h]=gamma*n/(n-1)*(1-sum(p_h^2)). Thus E[Delta]=100*n/(n-1)*(sum(pL^2)-sum(pU^2)). The null expectation can be nonzero purely because the relative layer-weight concentration differs. Excess=Delta-E[Delta] is descriptive assignment contrast, not detection-adjusted causal selection. Average conditions within forest then forests equally. Exact permutation enumeration n<=7, otherwise 4999 seeded permutations, use analytic expectation in all cases; no pooled permutation p or sampling CI.

## Primary results

| Roster/method/subset | Forests | Mean Delta | Positive Delta forests | Mean expected | Mean excess | Positive excess forests |
|---|---:|---:|---:|---:|---:|---:|
|18 capture all|11|17.8233|7| -6.5776|24.4009|7|
|18 capture donor|9|19.8651|6|-9.9029|29.7679|6|
|18 capture non-donor|2|8.6351|1|8.3859|0.2492|1|
|53 capture all|14|22.0553|9|0.3628|21.6925|8|
|53 capture donor|10|25.9107|6|-5.4837|31.3944|7|
|53 capture non-donor|4|12.4169|3|14.9790|-2.5622|1|
|53 acoustic all|6|32.1736|4|15.7998|16.3738|3|
|53 acoustic non-donor|5|18.7046|3|-1.0076|19.7122|3|

18 acoustic only donor Amana (one lower positive taxon), Delta 99.5186, expected 99.8368; non-donor support stop. 18 capture non-donor Dzibilchaltun -10.4901 / excess +21.5127, Guacharacal +27.7604 / excess -21.0143. No 5-forest support. Broader capture non-donor (Delta / expectation / excess): Catuaba +50.4985/+13.2779/+37.2207; Dzibilchaltun -27.9225/-16.9444/-10.9781; Guacharacal +6.7603/+20.4266/-13.6663; Makiling +20.3311/+43.1560/-22.8249. 3/4 positive raw contrasts, only 1/4 greater than conditional assignment expectation. Mean Delta positive is compatible with weight concentration differences without favorable trait assignment. Broader acoustic outside donors: Aargau -19.8541/-4.0139/-15.8402; Apennines +5.5428/+0.7765/+4.7663; Bavarian -21.3350/+2.0547/-23.3897; Greensboro +26.4554/+2.8802/+23.5753; Thayatal +102.7138/-6.7356/+109.4494. Removing Thayatal from aggregate yields Delta -2.2977, excess -2.7221. Not a refit. Different roster/method/geography/detection; acoustic is not replication of atlas capture endpoint.

## Sensitivities (non-donor means, Delta / excess)

|Setting|18 capture|53 capture|53 acoustic|
|---|---:|---:|---:|
|primary|+8.635/+0.249 (2)|+12.417/-2.562 (4)|+18.705/+19.712 (5)|
|>=10 records|+13.015/+36.328 (1)|+59.967/+21.988 (2)|-8.257/-3.528 (5)|
|raw share|+4.463/-1.523 (2)|+5.189/-3.143 (4)|+18.705/+19.712 (5)|
|Jeffreys smoothing| -0.102/-8.145 (2)|+1.288/-5.005 (4)|+16.686/+17.403 (5)|
|Jeffreys balanced w=.5| -17.331/-17.331 (2)|-4.749/-4.749 (4)|+13.602/+13.602 (5)|
|>=2 taxa detected each layer|same primary|same primary|same primary|
|all280 physical scale|+7.930/-0.456 (2)|+16.382/+1.403 (4)|+23.715/+24.722 (5)|

The all280 acoustic scale alone passes its single-setting descriptive direction/LOO gate but not the frozen primary robustness requirement. Do not select it after scoring. Balanced w=.5 is a counterfactual transformation, not raw observation. No independent confirmation. Lower/upper detector layers differ between studies; even nominal effort offset does not calibrate true flight height or abundance.

## Reproducibility

Executed local Python from compact exact source table + original physical archive + FD33W input; all 364 panel-support cases retained, 220 scored (175 exact permutation cases, 45 MC), 213 forest-setting rows and 74 summaries. Maximum exact null mean discrepancy 7.11e-14 pp; pair-vs-moment Rao error 9.44e-16; weighted alpha/beta identity 2.17e-15. MC null mean error max 2.294 pp, use analytic expectation. Separate readback 882 checks max 5.69e-14. Full script, compact inputs, per-panel and forest results, all sensitivity/support tables, receipts and SHA256SUMS packaged as FD34W_observed_wing_FD_20261205.zip in conversation. Original physical archive not redistributed. Source extraction via connector with exact compact byte check; no independent raw field collection or taxonomic reassessment.

## Consequence

Do not promote scenario-stable upper FD dominance as empirical ecology. The useful distinction is within-layer FD contrast vs null arising from concentration of species weights, vs functional composition assignment. FD33-W geographic scenario agreement is a conditional model property. The next distinct macro-scale target should assess what component of vertical FD is actually identified from observations (joint composition, allocation dispersion, and weight concentration) or test new source-independent species-layer records. Avoid further tuning of the same forest context data. Main and operational SDM unchanged.
