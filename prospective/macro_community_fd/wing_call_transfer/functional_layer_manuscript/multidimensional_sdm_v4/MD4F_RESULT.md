# MD4F — early flight geometry and subsequent acoustic track persistence
2026-12-06 JST. Parent b5ab343f92c05533b778a7b61d4b63c6e0f95241. Protocol 3c939fad9f30d07a904e23e2c6e8f132d756cf8a, code de1b7accde502e5aec3b85a9b54fbcfd0510fbb5, execution 03e77bb0b3a47ec78f614b341f4c9415996f3201. Successful run 47579471928, job 145860367589, artifact 15957950529, 594514 bytes, SHA256 6d9a2d00a74a5985a4abbb75cd8888fd072087914600beb21df2adb0e76bde81, result.json SHA256 303488ca14f7e4fe257ea8d3d5980d78403ba2efce58030bccedf9fc98cdba30. Downloaded hash and CRC verified. Exact Barré et al. original source and corrected MD4E output archives verified, same cohort in every overlapping scenario. No new campaign or morphology measurements. Actual reconstructed track persistence, not true flight residence or acoustic detection probability.

## Primary held-date prediction
543 tracks, six exact taxa, nine dates, 29 site-nights. Geometry of only first three segments, no overlapping later segments: T = net/path straightness and mean successive turn angle; D = last-segment outward radial cosine and signed vertical component. B already includes initial elapsed time, radius, microphone-relative z, net radial change, imprecision, treatment and species; S=B+speed, G=B+T+D, J=G+speed. All models fixed ridge .1, identical training and test support. Median straightness .615310 and turn 1.604848 rad; high turning angles may reflect localization errors and call sampling, not true flight maneuverability. 

| Model | Primary date-equal MSE |
|---|---:|
| C constant | .8102376 |
| B context | .7333722 |
| S context+speed | .7403238 |
| T context+shape | .7513797 |
| D context+heading | .7346312 |
| G context+all geometry | .7554372 |
| J context+all geometry+speed | .7610486 |

| Design | N | G-B gain % | Held-date wins | J-S gain % | Held-date wins |
|---|---:|---:|---:|---:|---:|
| Primary | 543 | -3.0087 | 3/9 | -2.7994 | 2/9 |
| First two intervals | 706 | -2.0026 | 1/9 | -1.6055 | 2/9 |
| Early speed <=11 | 427 | -3.6156 | 3/9 | -3.6256 | 2/9 |
| Equal species-date | 543 | -4.1819 | 4/9 | -3.4170 | 4/9 |
| Future position count | 543 | -1.5344 | 3/9 | -1.2816 | 4/9 |
| Coarse future time | 543 | -2.9744 | 2/9 | -2.6558 | 2/9 |

Strong geometry-transfer gate FALSE; neither incremental contrast positive in any of the six specified designs. Shape alone primary T-B -2.4554%, zero of nine held dates improve; D-B -.1717%, 4/9. Do not select headings or reduce penalty post-outcome.

## Descriptive within-site-night/species and conditional effects
468 tracks in 52 groups (>=3 tracks) in primary. Group-equal slopes on log future seconds: straightness +.214032, date-deletion [.042706,.353536]; turn -.000822, deletion [-.078952,.038946]; outward cosine -.089487, deletion [-.115061,-.037580]; signed vertical +.073466, deletion [.035016,.127641]. G adjusted held-date coefficient ranges (raw feature units): straightness [-.246898,+.207152], turn [-.070304,+.032827], outward [-.112618,-.020080], vertical [+.105816,+.230542]. However early-two-interval sensitivity reverses adjusted outward to positive [.001947,.059471] and vertical mostly negative [-.106200,.001439]. In speed<=11 sample, adjusted outward stays negative and vertical positive, but within-group vertical effect is near zero with deletion interval crossing zero. Equal species-date weighting also reverses some directional coefficients. Direction tendency is context-dependent, not transferable physical detection mechanism. No evidence that more turning predicts greater acoustic persistence. No equivalence or absence inference from failed prediction.

## Numerical checks
378 fits; 23135 held prediction rows. Independent augmented least squares max discrepancy 3.76e-15; geometry arccos vs atan2 max error 7.55e-15 rad, rotated-coordinate check 1.29e-14; duration tick reconstruction max discrepancy 3.22e-9s. Replayed 9915 old prediction rows on six overlapping scenarios, identical keys and outcomes, prediction max discrepancy 1.75e-14 and held loss 5.0e-15. Independent downloaded CSV readback weighted losses max error 1.20e-14, row squared-error 5.33e-15, sum of within-fold weights max error 1.18e-14. No failed run or post-outcome feature change in this stage.

Decision: close this source's incremental early speed/shape/heading persistence route. Contextual baseline already incorporates radial change and coarse position; failure does not imply geometry or wing traits do not influence actual movement. Acoustic track selection, localization uncertainty and inferred subsecond times limit interpretation. Next distinct test must directly connect measured bone geometry with independently observed flight maneuvering (species/individual identity and flight-measurement protocol verified); no further tuning of this same reconstructed-duration endpoint. Keep MD3D/4A unchanged, no calibrated K. Main unchanged.