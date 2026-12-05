# ACP1 ERA5 candidate-month physical predictor result (2026-12-05 JST)

Status: validated physical input for the separate ERA5 sensitivity; ERA5-Land primary still blocked. No ecological model fitted. Recovery workflow 47477896574, weather artifact 15914407395, reference artifact 15914427225. Local execution on downloaded artifacts; all 12 weather payload hashes checked against manifest. Weather ZIP SHA256 5e6509f00c914b7295e949c9714eb404f5b791f8183d99ba7d005c5e8de0560e. Pressure probes: ERA5-Land 0/48 pressure entries with or without elevation=nan; ERA5 48/48 in both. All 12 full ERA5 requests covering 10 forests had 100% raw valid coverage for all five variables. No silent substitution or mixed products.

Reference matrix Goerlitz Fig 2: MD5 c3bfe9dea6ea83c3cbaa502f0297dd38; SHA256 19b90dcc5348cba01b41bc1a2b180bd7df901f537c80062212faa36dba2c1609. Published numeric frequency axis is 20000,50000,80000,110000 Hz, notwithstanding the explanatory text's kHz label. Recomputed all 1,178,064 entries; maximum absolute difference 7.105427357601002e-15 dB/m, MAE 3.0049872812460215e-16. Point-target root verified by residual <1e-8 dB. This validates numerical formula, not biological distance.

Frozen registry: UTC timestamps in the local clock window (half-open) or sunset+3/6 h, historical IANA zones; timestamps on the hour only, equal-hour weights. All 2,499 candidate nights and 14,808 candidate hours within the registered dates and physical ranges. These are not actual sampling nights. Four forests use sunset+3h proxy. Paracou excluded as registered. Build 480 species x site rows (48 species crossed with 10 forests, NOT a local occurrence roster), A70, A50, A90 and geometric mean reference distance. Baseline weather 20 C, 70% RH, 1013.25 hPa. Within-species max/min distance ratio across sites: minimum 1.031073, median 1.047616, maximum 1.134255. At 25.68 kHz (Nyctinomops laticaudatus) Caparu vs RioDoce R70 20.34845 vs 17.93993 m (+13.43%); at 98.10 kHz (Micronycteris megalotis) 5.53584 vs 5.82072 m (-4.89%). Ratio of the two frequency-specific distance ratios 1.19262. This is a contrast between physically computed proxies, not observed species presence or habitat use at either forest.

|Forest|Candidate hours|Mean T C|Mean RH %|Mean p hPa|R at 25.68 kHz m|R at 98.1 kHz m|
|---|---:|---:|---:|---:|---:|---:|
|Amana|915|25.20|93.03|1003.73|20.245|5.546|
|BDFFP|4752|24.52|91.62|999.75|19.914|5.563|
|Caparu|366|25.36|93.95|995.93|20.348|5.536|
|Madre_Selva|369|24.91|91.69|1000.73|20.051|5.554|
|Mocoa|1092|18.52|90.15|870.63|18.033|5.778|
|Paranapiacaba|1095|20.02|91.57|948.26|18.606|5.796|
|Pinkaiti|732|25.46|81.55|966.93|19.240|5.499|
|RioDoce|3288|21.28|79.01|953.41|17.940|5.821|
|Rio_Itaya|1104|25.09|92.88|993.89|20.184|5.540|
|SaltoMorato|1095|21.67|85.84|999.43|18.699|5.809|

Reproducer build_candidate_windows.py, commit f747348c3187120422083f3f2c5ded5341db7e8c. It reads committed registry and traits, validates author matrix, raw hashes, hour windows, computes the above predictors. Equivalent local script executed with the frozen registry fields and frequency roster copied from committed sources; committed generalized script not yet separately replayed. Run: python build_candidate_windows.py github-actions-artifact-15914407395.zip github-actions-artifact-15914427225.zip --out ACP1_ERA5_candidate_window.json . Next: replay committed builder, join actual capture rows and mass/diet/phylogeny/vegetation, check matched roster and independent regional support, compare prespecified models only if support passes. No main or SDM/FD changes.
