# Absolute versus canopy-relative vertical coordinates: decision (2026-12-07)

Successful [run 47788385445](https://github.com/zuizui0223/batter/actions/runs/47788385445), commit f79fbc58df9573098ad7c4e32b132d2e6bb4c062. [Artifact 16044993280](https://github.com/zuizui0223/batter/actions/runs/47788385445/artifacts/16044993280). Protocol aa609b30515dc1c25b2d13686bfccfd08fb56788 fixed before these scores; same previously examined observations, not independent replication. Response is conditional recorded fraction by sampled layers, NOT actual flight-height distribution.

## Matched support

Capture bounded: 5 forests, 44 species, 80 species-forest-condition panels; expanded: 8 forests, 52 species, 121 panels, including top-edge/placement proxies; acoustic: 6 forests, 16 species, 38 species-forest panels (16 three-layer panels in 3 forests). Minimum 10 sensitivities: 30/47, 36/76 and 16/32 species/panels respectively. Canopy is the archived coarse landscape estimate, not local measured crown height. All four models share identical records, effort offsets, forest/species/condition weights, and within-fold geometry scaling. Acoustic quadratic sensitivity only. Linear slopes partially pooled by 0.5 BM + 0.5 IID covariance; held predictions use plug-in coefficients, not uncertainty-integrated occupancy. Interval sampling weights are assumed uniform and do not represent measured net-specific effort. All fits executed successfully.

Support audit (primary roster, deduplicate conditions within forest and species): 21/44 bounded and 26/52 expanded capture species repeated across forests; of those, only 3 and 11 experience a difference of at least 5 m in coarse canopy height. Acoustic 16/16 repeated, 3 with >=5 m and none >=10 m. There are 59, 140 and 28 within-species forest-pair contrasts, respectively; 9,47,3 have >=5 m canopy difference. Pair counts share species and forests, not independent replicates. Canopy ranges: bounded 22.70–32.80 m, expanded 19.03–32.80 m, acoustic 15.60–29.55 m; two South American acoustic landscapes nearly identical at 29.23 and 29.55 m. Large between-region contrast does not necessarily help within-species identifiability.

## Main held scores (forest-equal mean cross entropy)

| Cohort/holdout | Effort | Ordinal | Absolute | Relative | Relative wins vs absolute / effort |
|---|---:|---:|---:|---:|---:|
| Bounded, one forest | .696042 | .676653 | .633525 | .638770 | 2/5 / 4/5 |
| Expanded, one forest | .727392 | .747822 | .709241 | .713258 | 5/8 / 5/8 |
| Expanded, original block subset | .712151 | .757946 | .725819 | .701618 | 3/4 / 2/4 |
| Acoustic, one forest | .891886 | .836141 | .847503 | .851028 | 4/6 / 4/6 |
| Acoustic, three-layer subset | 1.090626 | 1.060296 | 1.093275 | 1.119482 | 2/3 / 1/3 |

Expanded block: four training and four held forests, 71 train/50 test panels. Bounded block stops at 3 training forests. Not a new geographical validation sample. Absolute vs ordinal improves 3/5 and 6/8 capture forests (means 6.37% and 5.16% lower), and 5/6 acoustic forests (mean worse). Relative expanded block improves 3/4 versus ordinal and absolute but only 2/4 versus effort. Gains against effort are small (1.48% in block), not evidence of a universally better coordinate.

Capture expanded known species: absolute .621341, relative .618163, effort .671768; novel species .889623, .914573, .884104, respectively, so neither physical coordinate improves over effort for novel taxa in one-forest tests. Block known absolute .673435/relative .664858/effort .693389, novel .811395/.762299/.793450. These subset averages use equal forests, not decomposable by their total sample sizes.

## Sensitivity

Expanded block absolute/relative:
- primary .725819/.701618
- alternative height envelopes .725876/.702220
- double penalty .712216/.692912
- half penalty .736723/.708479
- min10 .735255/.719833

Relative wins absolute in block in 3/4 forests in each of these except min10 (also 3/4). Relative wins effort in only 2/4 in each sensitivity. One-forest expanded absolute/relative .709241/.713258; alternative .711117/.708789; double .698123/.700862; half .720135/.725860; min10 .705341/.701998. Mean order changes. In bounded single-forest, absolute has lower mean than relative throughout but fails to beat effort in 2/5 under primary. Acoustic three-layer primary does not beat effort for physical coordinates; ordinal does (1.060296 vs 1.090626). Acoustic quadratic overall absolute 1.085485, relative .867166, ordinal .850458; no consistent physical-axis superiority. No promotion gate passed.

## Decision

HEIGHT_COORDINATE_INFORMATION / ABSOLUTE_RELATIVE_UNRESOLVED. Conditional capture allocation transfers better in mean than ordinal when geometry enters the model, but relative versus absolute superiority depends on evaluation design; evidence for canopy-relative transfer in four held forests is modest and site-heterogeneous. Physical models do not outperform effort for novel taxa in the expanded single-forest test or for the acoustic three-layer subset. No new geographic SDM is warranted. Do not describe the result as a proven conserved relative or absolute flight-height niche.

Next priority: direct independent height-by-effort data with measured local canopy (especially repeated species across different heights). Existing local GPS/trajectory study and true flight-height data are a distinct endpoint, not pooled with net/detector placement. Functional airspace and detection remain unmeasured by these coordinate comparisons. Hold results, do not tune coordinate exponent or add bins using these same scores.
