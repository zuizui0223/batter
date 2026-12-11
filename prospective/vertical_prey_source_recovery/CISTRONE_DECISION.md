# Decision — matched local trophic composition signal in one focal species pair; no universal resource mechanism
2026-12-11 JST. Source admission run 48704163625/job149710965622; both original public Cistrone S1/S2 XLSX recovered from Elsevier CDN, ZIP CRC and sheet structure verified. Exact SHA256s in CISTRONE_TEST_PROTOCOL.md. Frozen outcome-aware protocol b502cf10e4cff3ba3fc8f0edd2bd588ce8e12932; code 342bb87af5cb4483604dc1aafe67e83df8eb9d6a; completed actual Python run 48704576994/job149712384494/artifact16483420774. Both downloaded bytes re-hashed to exact pins. Full scores and ledgers archived as CISTRONE_SUMMARY.json (9d0f11b043b47c53c968da6dd9501f808f41f7d8) and CISTRONE_RESULT.json.gz.b64 (2388ba28b1bdf138eaf2558be2b2622af339fce3). 61,903 internal checks; 510 fitted models; max optimizer gradient 2.59e-8. Maximum arithmetic discrepancy 0.01 percentage points reflects rounding of complementary canopy-cover/open-sky values, checked against .021 tolerance. No new field survey, and this campaign was previously cited from aggregate published values, not an independent replication of its original findings.
## Source support
20 plots, 40 insect rows (one trap per stratum per plot), 80 acoustic rows (two nights per layer per plot), 23 insect taxa, 17 literal bat labels (including acoustic groups/unidentified). Every species row sum and key verified, 1,123 insects, 1,301 recorded passes. No actual Recorder_height_m column in S2 despite legend; actual height cannot be recovered from tree height or S1 trap height. Stand measures are stand-level, temperature station-level, no device-specific calibrated detection or established exact trap/recorder temporal match. Raw moth ground/canopy144/237; Diptera657/35; all insects826/297. Barbastella barbastellus 88/178; Pipistrellus pipistrellus284/101; Myotis cf mystacinus170/56. Raw totals differ from some reported adjusted fold changes; do not equate them.
## Conditional local trophic association
Primary compares relative upper allocation of B. barbastellus vs P. pipistrellus on 12 informative plots, conditioned on both species' total recorded passes and pooled upper total. Exact conditional table likelihood with fixed ridge and whole plot holdout. C=log(moth upper/lower)−log(Diptera upper/lower), measured trap counts with .5 pseudocount. Structure S contains openness contrast/mean, A adds total prey and all-insect layer contrast; T adds C. Scores per plot, not independent passes.
| Model | Held plot conditional NLL | Absolute upper-count MAE |
|---|---:|---:|
| N intercept |3.002405|1.531116|
| S structure |2.936003|1.502411|
| A structure + total prey amount and distribution |2.577570|1.448128|
| T A + prey order contrast |1.930943|1.241326|
| P N + C |1.983578|1.242104|
| Q S + C |2.114249|1.274391|
T vs A: 25.09% mean NLL reduction, 7/12 wins, minimum scoring-plot deletion gain .249083, positive C coefficient 12/12. Frozen primary passes. P vs N: 33.93% reduction, 9/12 wins, min deletion .510179. This does not select T as uniquely best; simpler P also works. Equal-plot pseudocount observed log-odds contrast vs C Pearson .835600, Spearman .874126 (descriptive, same data). C vs all-prey layer contrast rho .307692, not interchangeable.
| Fixed arm | n | A -> T NLL | wins | min deletion gain |
|---|---:|---:|---:|---:|
| h=.25 |12|2.606191->1.998766|7|.248911|
| h=1 |12|2.526689->1.866685|6|.241295|
| lambda=.25 |12|2.293945->1.506014|6|.220844|
| lambda=4 |12|2.835300->2.500050|7|.178471|
| omit largest insect-count plot10 |11|1.836149->1.416035|5|.156169|
| both taxa >=3 |7|SUPPORT STOP|NA|NA|
All scored arms positive aggregate gains, all coefficient folds positive, all scoring-plot deletion gains positive, but three sensitivity arms fail strict majority gate; do not call fully robust across all frozen criteria. Higher count cutoff stops. Secondary B. barbastellus vs Myotis cf mystacinus (literal acoustic group) n14: A->T 4.147540->4.887696 (17.85% worse), 3/14 wins, all deletion gains negative; C positive only1/14. No universal trophic tracking and no posthoc selection of better response. P. pipistrellus is generalist with dipteran prey, not a pure Diptera specialist; site-specific diet not measured.
## Interpretation and paper placement
The original paper already documented aggregate trophic stratification. New result is measured resource composition explaining plot-to-plot differences in two species' relative layer allocation beyond total prey and canopy openness, on a held-plot test within one campaign. Conditioning on margins cancels common multiplicative layer effort/detection, not species-specific detection or selection of informative rosters. Not a whole-forest/new-species forecast, flight-height/feeding success, resource causation, mechanistic mediation, independent replication, or calibration of atlas. Include one bounded positive + contrasting negative result in resource subsection or supplement, not a new universal pillar. No operational atlas or existing v1.0.3 changes. 
Symes 2018 exact Dryad manifest version2254, small file IDs15901/15900, both API file downloads HTTP401; metadata only, no actual sound table. No huge archive download. Remaining next test should be independent comparable multi-plot forest campaign with measured prey and detector effort, not further same-source tuning. 
