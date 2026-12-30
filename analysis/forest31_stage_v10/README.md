# Forest31 v10 | Footprint heterogeneity and contiguous low-density layers

Run from this folder with Python 3.12, pandas, numpy and OPENBLAS_NUM_THREADS=1. Frozen inputs allow direct inference.

    python fit.py
    python split.py
    sha256sum -c SHA256SUMS
    sha256sum -c SPLIT_SUMS

To rebuild the footprint metrics first run ../forest31_stage_v9/fetch.py and then python build.py. The script verifies archived raw hashes and v9 counts, so version changes in GFZ gediDB L2B V003 may require a separate update. See v9 for source notes, quality filters, landscape coordinates and fetch instructions.

Primary support is v9 within 5 km with RH99 >=20 m to reduce inclusion of open sky. Use first four 5 m PAVD levels from ground. 19,295 unique shots in per_shot.csv.gz. step is mean absolute adjacent PAVD difference, sd is within-profile population SD. Values below 0.10 m²/m³ mark low density, a working threshold, not a bat performance limit. 5/10/15 suffixes indicate 0.05/0.10/0.15. amount is total metres below threshold, run is longest uninterrupted interval in metres, ten is indicator for >=10 m, excess is run minus expected run for uniformly reordered bins preserving their number below threshold. day and forest summaries average shot metrics, not bin profiles before scoring. near uses 2 km, hq >=.95 sensitivity, days equal acquisition days, short and deep use 0–15 and 0–25 m within RH99, above5 omits first bin at 20 m support. These are vertical density proxies, no flight paths, horizontal connectivity, local prey or detector-level covariates.

Use 13 repeated congeneric dyads, 31 dyad-landscape rows of v9. Outcome absolute upper activity share gap. Remove forest and dyad fixed effects, give forests equal total weight. tests.csv reports partial correlations with structural metric times absolute log aspect ratio difference. Alternative traits use the same calculation. _given_ also partials out the second interaction. R2_base uses mid PAVD + pgap interaction terms, R2_run10 uses step + run10 and R2_excess10 uses step + excess10. These are fractions of residual variation explained in-sample. Not incremental relative to one another. Permute complete landscape profiles within each region (36 assignments including identity), two-sided absolute correlation or upper-tail R². Conditional permutation checks move both predictors together and are descriptive, not tests of a term under a fixed nuisance effect. No adjustment for exploratory multiplicity. Few sites, different genera by region and uneven dyad recurrence limit inference.

Of 4055 shots with 2 or 3 low-density bins, 322 have interruptions. split.py models the fraction contiguous within each exact bin-count group. The smallest forest contributes only 8 shots to the 3-bin analysis. Directions of pooled raw run effects survive all six forest deletions, but neither run nor heterogeneity has clear support beyond average density. Avoid interpreting this as absence of a spatial mechanism.
