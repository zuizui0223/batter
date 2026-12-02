# V69 — completed cell-marginal contextual reference, support stop

Source: frozen V69 protocol and workflow head 8b9967d33e55a39192904a384e9258c49e3a3545, run 46858172034, job 143380080536. Artifact 15591262974, 79680 bytes, independently downloaded and SHA256 checked d981fa189aabd066876f6d7a390c25b2fff9744d6814eb087ca2b56ae443d2c0, CRC pass; member v69_cell_marginal_context_exposure.json SHA256 701df627a2cde31f5b16ec230db222c4a1b63ad2d1128fe1723109af42c18043. Internal COMPLETE, primary_pass=false, buffer10_pass=false. V67 exact replay maximum aggregate relative error 0, 581 species/668 species-region rows/159 short rows; marginal identity and V67 fine error 3.0041e-15. Independently recomputed all available equal-region aggregate metrics from archived regional means; agreement within 1e-12.

| exclusion buffer | weighting | retained rows/159 | North America | East Asia | South America | Africa | global support |
|---|---|---:|---:|---:|---:|---:|---|
| 5x5 + border | cell | 41 | 9 | 21 | 7 | 4 | fail |
| 5x5 + border | block5 | 37 | 7 | 20 | 8 | 2 | fail |
| 5x5 + border | block10 | 40 | 10 | 21 | 7 | 2 | fail |
| 10x10 + border | cell | 28 | 0 | 20 | 6 | 2 | fail |
| 10x10 + border | block5 | 25 | 0 | 20 | 3 | 2 | fail |
| 10x10 + border | block10 | 27 | 3 | 21 | 2 | 1 | fail |

Only East Asia reaches the predeclared >=20 rows and >=5 families regional gate in any design. Primary 5x5-buffered restricted-support aggregate residuals (O-E) normalized by full regional F_bg: cell +.125400/.034551, block5 +.069262/.000564, block10 +.111788/-.000411 (height/PAVD). These are incomplete-cohort numerical summaries, not admitted global effects; do not use to claim robust adjusted excess. Larger buffer has no North American support for two designs. No inference of absence of ecological difference. Keep V67's positive displacement-conditioned descriptive result, explicitly not adjusted for ordinary environment. V68 and V69 contextual matching support stops are retained. V70 tests separately whether environmental variables predict F in held spatial blocks without species in fitting, then conditions any range residual interpretation on predictive and interpolation support. No retuning of V68/V69. Main unchanged.
