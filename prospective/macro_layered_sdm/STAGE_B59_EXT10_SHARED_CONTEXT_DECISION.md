# B59 EXT10 decision — shared forest observation context does not improve paired vertical contrast transfer

2026-12-06 JST. Protocol b37c17ad3cf6ffc2d34e3ae5628478dd463d9312, code a842ecb9ea9249a2b74052fc018910f8476af9e4, workflow 8bde15ec6f58b34b34b229785eeb65c0a5f6c18b. Run 47640758902 job 146054368996 SUCCESS. Artifact 15983798282 SHA256 f423446485fb628fd369842961ec6a50f1be6407f0463b90108e959282858ba3. Compact exact results committed 237ba0bcb46e6d816299dd1ea2b373f257fd1859. No raw GEDI requery. Live job log temporarily returned 404 while running, resolved when complete; no failed analysis run. Main unchanged.

## Matched pair transfer
Primary B59T original cohort 135 species-panel rows,23 nominal taxa,14 forests,15 panels,5 jurisdictions,6474 captures. 138 unordered recurrent pairs,546 shared-panel targets; all held-forest rows,342/546 held-jurisdiction rows (137 pairs). Compare shared donor context C and independent donor contexts I with identical marginal predictions and no fitted free parameter. Primary fixed-grid difference RPS and exact joint count log loss, conditional on recorded counts, same held targets. All 14 arms have negative RPS and joint log gain; no screen passes.

| Holdout | Exposure | I RPS | C RPS | percent improvement | I joint log | C joint log |
|---|---|---:|---:|---:|---:|---:|---:|
| forest | raw | .0785834052 | .0790580596 | -.6040135 | 8.99843314 | 9.89727534 |
| forest | nominal | .0786853218 | .0797397254 | -1.3400258 | 6.72807279 | 7.33435442 |
| jurisdiction | raw | .0786204417 | .0788765254 | -.3257216 | 12.32589894 | 13.60436814 |
| jurisdiction | nominal | .0778205345 | .0799351858 | -2.7173435 | 6.93915797 | 7.40326791 |

Raw common-context donor covariance positive 418/546, negative126/546, two near zero. Mean covariance .0156868461 raw/.0052816412 nominal. Mean predicted difference variance I .0886684397 vs C .0572947474 raw; nominal .0815756435 vs .0710123611. Exact identity C-I = -2cov. These are descriptive predictions on held count contrasts, not actual behavioral variance. Shared contexts narrow raw predicted differences by about 35.4%, yet held scores worsen. Historical exclusion retains negative scores in all four arms. min10 only36 pairs14 taxa, insufficient support, descriptive only. Italy six literal labels,15 pairs220 rows19 plots; held plot -0.38167% and signature group -0.08233%, both single-forest diagnostics, no independent forest replication. Numerical audit max PMF error5.107e-15, direct joint error3.331e-16, moment4.547e-13,3 direct cases.

## Macro source coverage
Exact same archived recurrent pair roster, not mapped coexistence. 138 pairs,98 nonhistorical,33 both with measured wings. Global15206 positive mapped cells; forest3774 quality cells. Cells with at least one supported pair global1928 and forest1181. Sum-of-incidence fractions (not equal-cell averages):

| Scope | Pair-cell incidences supported / all | Measured-wing distance mass supported / all |
|---|---:|---:|
| global | 153284/8566916 =1.7893% | 70385.9663/5992868.6970 =1.1745% |
| forest | 109939/5634124 =1.9513% | 47375.5247/3163808.6483 =1.4974% |
| EXT8 complete | 2167/131666 =1.6458% | 1055.0001/83623.2096 =1.2616% |
| EXT9 complete | 2261/137521 =1.6441% | 1105.6457/99414.8125 =1.1122% |

Forest equal-cell mean wing-distance fraction .79544%; global .39992%. Forest measured-wing pair fraction4.0230%, distance fraction1.4974%; original measured wing support is only 264 species globally, not all 1141. Four-band GeoTIFF SHA256 51a29676fa994fde89a2f2d4608a1ba8368639d79c30068c117bb118acd1e820 readback verified; CSV and pair catalogue saved. The sidecar describes source availability; no spatially validated vertical FD or ecological occupancy.

## Decision
SHARED_CONTEXT_TRANSFER_NOT_SUPPORTED_JOINT_BIOLOGICAL_SUPPORT_SPARSE. Retain B59U positive single-species distribution prediction under held forest and all limitations (same-mean donor-concentration model also improves, so ecological variance is not separately identified), B59T raw weighting finding, EXT8/9 environmental measurement replication and negative EXT9 FD. Do not force a transferable shared covariance or infer true independence. Do not rerun threshold variants to rescue this route. Next distinct empirical goal: recover standardized independent paired strata surveys with species-level counts, efforts, and context/height; prioritize cross-family measured trait coverage. If source access or compatible support fails, deliver calibrated-as-conditional observation support sidecars and consolidate existing horizontal macro evidence. Main unchanged.
