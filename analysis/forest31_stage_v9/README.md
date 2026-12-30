# Forest31 v9 | Within-pair shifts in vertical separation across six landscapes

Run in this directory with Python 3.12, numpy and pandas on the v7+ branch.

    export OPENBLAS_NUM_THREADS=1
    python pairs.py
    python interaction.py
    sha256sum -c SHA256SUMS

profiles.csv is frozen. To rebuild it in a separate copy install tiledb 0.36.1 and run fetch.py then profiles.py before the commands above. GFZ gediDB public TileDB GEDI L2B V003 can change over time. Raw extracts are excluded from Git. Their hashes are in profiles.csv and day.csv gives acquisition day summaries. Source https://gedidb.readthedocs.io/en/latest/user/tiledb_database.html . DB landscape coordinates from sites.csv.gz, not detector locations. Filters match gedi_multilayer_expansion_v1: unique shots, L2B quality flag 1, sensitivity 0.9–1, RH99 5–90 m, valid gap probability and nonnegative first seven PAVD levels with positive sum. Primary radius 5 km, near 2 km, tall RH99 >=20 m, highQ sensitivity >=.95, day_equal equal acquisition day weight. Mid is mean PAVD levels 3 and 4 (10–20 m convention, m²/m³). pgap_theta is directional canopy gap probability, not a horizontal path metric. No matched dates or stand-level calibration.

## Main test
The outcome is the absolute difference in effort-adjusted upper acoustic activity proportions. Filter v7 threshold 0 to same-genus dyads present at >=2 of six landscapes. 31 dyad-landscape observations, 13 dyads (10 Myotis, 1 Pipistrellus, 1 Peropteryx and 1 Saccopteryx). Each forest has unit total weight. Remove dyad and forest fixed effects from both outcome and interaction between absolute log aspect-ratio difference and the environmental variable. This tests differential shifts, not an additive forest effect. Pooled analysis allows different genera within forest. Tropical evidence contrasts two dyads belonging to different genera, so a genus-specific forest response can mimic the interaction. Myotis-only results isolate one genus.

Permute whole landscape environmental profiles within Europe and Neotropics (3! × 3! = 36), leaving species and dyad recurrence fixed. Two-sided absolute partial correlation test for each term and upper tail partial R² for the joint model. All permutations include identity. Assumes exchangeable forests within regions. No independent shot-level replication. Exploratory analysis overlaps v8 and the two forests selected there. Sensitivities in interaction.csv include one landscape or species removed, restricting to three-forest dyads, alternative traits, minimum detections, effort-adjusted half-count smoothing and simultaneous mass/peak interactions. Slopes are unscaled per unit of log trait gap times environmental measure. Skip underidentified residual spaces with fewer than two dimensions. pairs.py additionally compares broader fixed species panels including heterogeneric pairs by exact species permutation, separate from the main forest test.

## Result
28,316 accepted shots. Pooled mid r=-.166 P=.500, gap r=.020 P=.861, joint partial R²=.0418 P=.694. Three-forest dyads only (5 pairs) r=-.064 and -.004. In Myotis the gap interaction is positive (.525, P=.500) and tropical dyads negative (-.874, P=.333). Only six assignments per region. No general support for a common structural explanation or prey mediation. Acoustic detection and capture mechanisms remain unresolved.
