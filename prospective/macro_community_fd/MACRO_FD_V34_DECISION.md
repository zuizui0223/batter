# V34 global sensory geometry and measured-structure test

Decision: COMPLETE; geometry primary FAIL, structure primary FAIL. Frozen design f9387c4097b4dc2f426103fc927a617123553f34; original implementation 2eeb2cf3b41ca4adf2c70e389636e41981c65952. Initial run 46261959864 failed during JSON serialization of numpy.bool_ after geometry computations, and the saved artifact contained the roster and broad descriptive summary. Serialization-only correction cdb65b30c8ce503cc800695c74f4e540628732a0 and replay workflow b96b925c489effce272528d208af8b6ced181077; no changes to biological criteria or numerical methods. Authoritative completed run [46262065197](https://github.com/zuizui0223/batter/actions/runs/46262065197), job 141343759824; artifact 15311020232, 26475 bytes, ZIP SHA256 94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143, ZIP CRC passed; member macro_fd_v34_result.json SHA256 2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1. Verified status COMPLETE, both primary flags false. Initial partial artifact 15310666195 is not authoritative for ecological scores.

## Support and descriptive geography
All 329 source taxa had positive finite peak frequency, duration and bandwidth. Exact-name join: 301 range-acoustic taxa, 161 joint acoustic-wing-range taxa, 71 genera, 17 families. Broad acoustic 8275 cells (coverage >=20%), 5384 (>=50%), six regions. Joint 6406 cells/six regions and 2775 cells/five regions. Structure 5526 cells/six regions (1600 woody), 2068 cells/four regions (286 woody). No imputed values or synonym replacements. Map-defined potential assemblages only.

Broad acoustic MPD, 5x5, Africa 1.0782, East Asia .9206, Australasia .7322, South America .7135, Europe .6647, North America .3982; high-coverage Africa 1.0847 and North America .3880. At common joint support, raw cell-level wing–sound MPD correlation .3263; genus residual correlation .2206 (high coverage .4241 and .1930). These are descriptive dependent grid-cell correlations.

## Geometry
| roster and null | grain 5 K obs / exact expected / upper 97.5% | grain 10 | decision |
|---|---|---|---|
| Joint genus | .276579/.231725/.262673 | .258935/.217413/.247937 | both pass |
| Joint genus+geography | .276579/.263073/.276717 | .258935/.246062/.258565 | 5 fails, 10 passes |
| High genus | .322025/.277973/.316073 | .323580/.279254/.317570 | both pass |
| High genus+geography | .322025/.313136/.324479 | .323580/.312032/.324377 | both fail |

1999 whole-vector permutations; 112 movable taxa under genus, 49 under genus+geography. Geographic upper-tail fractions .02651/.02001 primary and .05303/.03302 high coverage. Do not promote genus-only result to robust phylogeographic coupling. No independent replication across grains/subsets.

Exploratory descriptive ratio of aggregate MPD residual to expected MPD (separate distance normalization for each domain): wing -18.84%/-17.65%; acoustic +.43%/+.70%. High coverage -22.70%/-21.11% wing and +.95%/+.48% acoustic. Ratios are not a comparative significance test; different within-genus trait variance and range representation can explain their difference. Africa joint residual acoustic MPD +.09228 (expected 1.03605, observed 1.12833); North America -.06793. No causal inference of environmental filtering.

## Structure
Relative MSE reduction when lower-half PAVD added to B (known lineage composition, wing metrics, climate and ordinary vegetation summaries), primary acoustic MPD residual:
| test | >=20% coverage | >=50% |
|---|---:|---:|
| spatial 5 | -0.1375% | -0.2712% |
| spatial 10 | -0.2082% | -1.1388% |
| regional 5 | -1.1095% | -0.5664% |
| regional 10 | -0.7571% | -0.5043% |

All fail. Raw K shows small improvements in primary four tests (+.71/+2.56/+0.21/+0.20%), but conditional K transfer is negative and raw K was secondary. Do not substitute it for primary. Regional folds purge shared native blocks; spatial folds use block disjointness. Same source maps and GEDI means (~96.5 km range cells); no direct flight height, sampled co-occurrence, auditory source levels or detectability controls. Next scientifically distinct question, if pursued, is whether differential wing/acoustic deviation survives geographically conditioned cross-domain trait-vector permutation with a matched-roster joint statistic. No tuning of V34 thresholds or endpoint switching. No merge. 
