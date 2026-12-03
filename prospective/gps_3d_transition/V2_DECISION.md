# V2 GPS 3D ground-referenced latent-height model — execution decision, 2026-12-03 JST
Design 7e660c3a017ce7c7b83237b80b99f356b2adc792; executed 7e0d03e3bb702ec83b0af817aed4b74355394d60; run 47035179895, three completed jobs. **All three conditional endpoint maps generated; no panel passes the frozen all-sensitivity transfer gate.** 5,181 moving pairs /77 individual-panel units across three taxa. Ground-only P2023 is a different estimand, not a rescue of v1 canopy gate. All raw sources validated through prior pinned adapter. No independent replication or species occurrence SDM.
## Support and primary score
Gains = empirical height marginal E minus latent ground model LG vertical NLL, nats (horizontal term common). Positive favors LG; individual and joint spatial+individual splits. 
| panel | pairs | individuals | terrain coverage | individual gain | joint gain | joint coverage | primary joint pass | robust |
|---|---:|---:|---:|---:|---:|---:|---|---|
| hypsignathus | 1074 | 22 | 100.00% | -0.07988 | -0.07193 | 76.44% | false | false |
| phyllostomus_2023 | 2005 | 20 | 100.00% | -0.01557 | -0.00186 | 100.00% | false | false |
| eidolon | 2102 | 35 | 99.95% | 0.12735 | 0.13096 | 100.00% | true | false |
## Geometry diagnostic
Same V2 pairs across all grains, response fixed to exact GPS-point modeled ground. RMSE of assigned center minus actual point terrain; negative recorded fractions unweighted. V1 and V2 rosters/splits differ slightly; do not call this exact v1 replay.
| panel | 4m/s RMSE m | 2m/s | 1m/s | center 4m/s below ground | exact-point below ground |
|---|---:|---:|---:|---:|---:|
| hypsignathus | 29.618 | 18.038 | 11.516 | 13.873% | 5.121% |
| phyllostomus_2023 | 3.901 | 2.151 | 1.575 | 23.940% | 23.890% |
| eidolon | 6.353 | 3.775 | 2.226 | 6.232% | 4.995% |
H grid mismatch strongly matters; P2023 below-reference recordings remain 23.9% despite fine grain. Geoid/DEM/GPS error, behavior, coarse coastline and unobserved tag bias not separated. No point-level measured ground clearance.
## Observation-model check
Primary joint held scores and individual-equal negative-record frequencies:
| panel | E | T0 observed t | L0 | LS | LG | actual negative | LG expected negative |
|---|---:|---:|---:|---:|---:|---:|---:|
| hypsignathus | 1.088481 | 1.286113 | 1.127695 | 1.126741 | 1.160411 | 6.43% | 16.97% |
| phyllostomus_2023 | 1.232540 | 1.284051 | 1.237654 | 1.234172 | 1.234395 | 23.87% | 33.95% |
| eidolon | 1.498773 | 1.137923 | 1.513405 | 1.370234 | 1.367811 | 5.99% | 11.37% |
Eidolon primary gain vs E .130963 [.099829,.163490], 32/35 individuals, with full joint support; terrain increment .002423 [-.002018,.007099], not passed. T0 observed-height regression better than LG by .229888 nats; LG loses to E with sigma60. H and P primary fail; no robust terrain gain. All three primary kernels overpredict recorded negative frequencies. Negative latent mass zero BY CONSTRUCTION; not independently verified GPS error correction. The error mixture is assumed and latent distributions nonidentified without calibration. T0 is a different shape family and training likelihood, so its score advantage is not proof that a particular sigma caused failure.
| panel | setting | individual E-LG | joint E-LG | joint LS-LG | primary-criterion pass in setting |
|---|---|---:|---:|---:|---|
| hypsignathus | primary | -0.07988 | -0.07193 | -0.03367 | false |
| hypsignathus | coarse4 | -0.08065 | -0.07372 | -0.03446 | false |
| hypsignathus | fine1 | -0.07999 | -0.07927 | -0.04120 | false |
| hypsignathus | sigma15 | 0.03749 | -0.00784 | -0.04120 | false |
| hypsignathus | sigma60 | -0.39949 | -0.31183 | -0.00001 | false |
| phyllostomus_2023 | primary | -0.01557 | -0.00186 | -0.00022 | false |
| phyllostomus_2023 | coarse4 | -0.01382 | -0.00087 | -0.00121 | false |
| phyllostomus_2023 | fine1 | -0.01493 | -0.00092 | 0.00058 | false |
| phyllostomus_2023 | sigma15 | -0.01464 | -0.02066 | 0.00053 | false |
| phyllostomus_2023 | sigma60 | -0.25412 | -0.23882 | -0.00105 | false |
| eidolon | primary | 0.12735 | 0.13096 | 0.00242 | true |
| eidolon | coarse4 | 0.12733 | 0.13253 | 0.00410 | true |
| eidolon | fine1 | 0.12892 | 0.13304 | 0.00356 | true |
| eidolon | sigma15 | 0.20617 | 0.19382 | 0.00854 | true |
| eidolon | sigma60 | -0.09402 | -0.09274 | 0.00173 | false |
No selecting a favorable error scale after scores. Three coarse land mask labels on maps derived from Natural Earth 1:10m (not 10 m resolution) v5.1.1; P2023 map 70.82% horizontal mass outside mapped land (not verified ocean or water), H/E all mapped land. No water-surface substitution and no physical access constraint beyond modeled surface scenario.
## Outputs and verification
Each actual ZIP was downloaded and SHA256 matched registry, all member CRC checks passed. Each contains receipt, HTML, PNG, CSV; 56,012 rows = 2,948 horizontal cells times (9 latent +10 recorded bins). Local CSV audit of both probability totals within 8.6e-14, max cell marginal reconstruction discrepancy 4.98e-16; negative recorded mass matches receipt; nonnegative latent support. V2 anchor widths H630/P120/E300m, compared with median grain2 widths 600/120/300m. Local analytic Gaussian kernel checked independently by numerical integration at 15/30/60m (max error 2.74e-15 before 1e-12 floor). Workflow synthetic gradient error 3.90e-11 and positive tilt recovery. Plot labels show only primary spatial gate, not robust pass; no independent browser rendering test. The plots display ~95% of latent mass, full CSV includes both distributions. Receipt JSON parsed from completed logs. 
- hypsignathus: artifact 15684887803, SHA256 092860461fdaae77b7e2ea48ba74af40b9f1d9f803a2e1e66a917d7d941d7259
- phyllostomus_2023: artifact 15686081421, SHA256 31e54805a08cc965183449342c5e3f410960e7611227c83ff5d542aa24470471
- eidolon: artifact 15685617192, SHA256 a4799347cf430468329f716648a414c2127c2428a47b372654ae1e178aa9ecc4
## Next gate
Do not adopt latent model as calibrated flight height. First estimate source-specific vertical error from independent stationary fixes, known-elevation controls and/or tag barometer or validation metadata; calibrate error/bias and temporal autocorrelation only on training or independent controls. Partition marine/water surface explicitly for P2023 and other coastal/marine taxa with fine-resolution independent land/water data. Before generalizing, compare actual conditional recorded-height model (T0/E) and physically constrained latent model on independent animals/areas, and preserve score-failure outcomes. Continue additional taxa only under defensible datum, geometry and calibration. No main/PR104 modification.
