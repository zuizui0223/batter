# ACP2 actual observation-time support decision — 2026-12-05 JST

**Physical support audit completed; ecological mechanism admission remains STOP.** No response fit, no promotion of prior ACP1-S1 failure, no main/SDM/FD update.

Design 5619c64737d6311fc9e9c30b0450b09880782558; code 8021a485cb4671b3ba64629fd5ecf9dd8f84765d; execution acb1d0ddbfff3fa01755e69d6f3089d6851803df; completed run 47479778298 / job 145547714226. Artifact 15915253077, retrieved ZIP SHA256 b4f782919b4ac6906fb9857d755fefff85d2e0ab3365ef60117e1d1074231642. All five raw weather payload hashes verified after download, raw hour counts 2736/8232/8832/8256/312, all complete. Window/support counts independently checked; physics outputs from completed workflow, no separate numerical replay. Observation source blob 3e46cc068927af121028775334eda98d9fb58029.

## Source correction and intake boundary

Dryad 10.5061/dryad.0vt4b8h2d is Yoh et al. 2013–14 acoustic data, NOT Bernard 1996–97 paired mist-net data. Bernard 10.1017/S0266467401001079 aggregate capture table lacks dated paired effort in recovered materials. Silva 2020 (10.3390/d12020067) has 17 sites, 191 sampling nights in 2011–14; publisher supplements inspected do not supply dated species-by-layer capture and effort table. No such table recovered for Salto Morato (hdl:1884/41807) either. No usable nightly capture panel admitted; absence in inspected materials is not proof no raw data exist. Prior audio observations do not eliminate acoustic detection confounding.

## Physical calculation with actual observation dates

Greensboro: 462/512 nights pass physical support, four taxa (20.8–43.9 kHz, common regional SonoBat peak-frequency source); start-date convention assumed, previous-date sensitivity retained. Approximate park-center weather grid, not detector microclimate. Nouragues: 92 unique atmospheric hours from 124 audited tower-hours, nine independent nights, six taxa 29.38–57.68 kHz (Conenna values). ERA5 explicit product, no silent ERA5-Land substitution. All window weights equal, physical-only balanced taxa-by-time grid; no count-weighting.

| Diagnostic | Greensboro start-date | Greensboro previous-date | Nouragues hourly |
|---|---:|---:|---:|
| Admitted windows |462|461|92|
| Double-centered log-range interaction SD |0.042807636|0.042571352|0.001704917|
| Residual variance fraction after logPF x linear weather |0.061997725|0.062966836|0.086347050|
| After logPF x quadratic weather |0.015034451|0.014548749|0.070098739|
| After species-specific linear/quadratic weather |0.005662597|0.005142385|0.000180059|

Greensboro p95/p5 distance ratios by species: Eptesicus fuscus 1.161425, Lasiurus cinereus 1.256899, Nycticeius humeralis 1.165849, Perimyotis subflavus 1.203757. Nouragues range 1.040430–1.055185; night-centered interaction SD .001506808. These are deterministic covariate projection diagnostics, not biological responses, out-of-sample scores, or proof of no physical effect. Generic climate functions explain most variation; parameter identification remains weak. Only nine independent Nouragues nights. Greensboro detectors differ in horizontal placement, no matched forest structure or detection calibration. Date labels not verified against original night-start convention. Both landscapes previously used in other analyses. A common multiplicative one-way atmospheric detection effect under identical geometries cancels in layer odds; unequal real geometry and species-specific detection remain unmeasured.

## Independent-observation route

Existing GPS registry blob a11b2709c7ca500c9574be68ff0c169f5d0dfca9: nine tracking panels, seven taxa; only three terrestrial/mixed laryngeal echolocating taxa (Tadarida teniotis, Phyllostomus hastatus, Nyctalus noctula); Myotis vivesi marine control; Eidolon helvum, Hypsignathus monstrosus, Pteropus poliocephalus lack laryngeal echolocation. No matched sympatric multiple-species forest/meteorology and calibrated altitude support established; existing tracks not admitted to ACP2 as a rescue. Potential independent candidate Nyctalus aviator Dryad 10.5061/dryad.mgqnk993n GPS/acoustic feeding-buzz data, not yet admitted or analyzed; single species does not establish comparative mechanism. Prioritize verified timestamps, independent localization/height uncertainty, forest structure at appropriate resolution, repeated within-individual nights, or original dated paired capture effort with detection calibration. Preserve failed ACP1-S1 decision. Do not refit the same layer allocation model with further weather transforms in search of a positive result.
