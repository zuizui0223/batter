# FD41 — identifiable vertical plant-area allocation and aggregation limits

Frozen protocol f777ab1c2c28f4abd3cec5f519d239fa58604cfa. Successful [run 47480293757](https://github.com/zuizui0223/batter/actions/runs/47480293757), job 145549361206; artifact 15915936495, registry SHA256 sha256:39da87865ef90ea350a6e1091c8ced9eb415faf7d8961ea48dddcf4d13085710. The exact V95B and V83 native archives and member hashes were verified, including 167361 12-km forest-screened cells, 16 absolute 5-m bins, common grid, nonnegative profiles and shot-support checks. All 800 literal extremal-assignment audits (200 each for four settings) passed, together with synthetic boundary cases and source/overlap identities. Recorded checks 1706 (counted by the implementation, not a count of independent observations), maximum numerical discrepancy 3.552713678800501e-15. Main unchanged.

## Estimand

C = (plant area integrated over [H/2,H] minus that over [0,H/2]) / full plant-area integral over [0,80m]. H is the cell mean RH98 reference, not a true canopy ceiling. Sharp interval conditional on the supplied band masses, fixed H and arbitrary nonnegative distributions within each 5m band. Uniform interpolation is a separate assumption, not a measurement. Normalizing by the full integral preserves sign and avoids assuming away plant area above H. These are bounds on a hypothetical split of a gridded mean profile; no subcell structure, observational error, sampling mismatch or actual tree geometry is resolved. PAVD is plant surface area density, not obstacle volume or flight accessibility.

## Primary exact direction census
| Region | Native cells | Robust upper | Robust lower | Unresolved | Median interval width |
|---|---:|---:|---:|---:|---:|
| Africa | 35895 | 10 | 2935 | 91.80% | 0.658 |
| Australasia | 3990 | 0 | 782 | 80.40% | 0.640 |
| East_Asia | 36249 | 0 | 3777 | 89.58% | 0.643 |
| Europe | 7457 | 0 | 282 | 96.22% | 0.659 |
| North_America | 28257 | 1 | 1793 | 93.65% | 0.667 |
| South_America | 55513 | 0 | 7029 | 87.34% | 0.541 |
Pooled native census: upper 11, lower 16598, unresolved 150752/167361 (90.076%). Equal-region mean unresolved fraction 89.831%. Robust direction at original H for 16609 cells, only 3305 of these retain the same identified direction for both H×0.9 and H×1.1 (upper capped at 80), i.e. 1.975% of all cells. These changes in H are heuristic sensitivities, not confidence intervals. Absolute-bound uncertainty dominates interpretation of relative upper/lower direction; unresolved is not equality. Uniform estimates show negative median in all six regions and negative H association in all six; do not promote these as an identified ecological gradient. Median uniform mass above reference H ranges 0.111–0.283 by region; mean RH98 is not a literal maximum. The original regional archived lower-half scalar correlates negatively with uniform C but is a distinct source estimand, not an independent measurement validation.

## Similar height and total mass, and coarse aggregation
Fixed 2.5m H / 0.25 log2(A) bins, within region, >=20 native cells and >=5 separate 96km tiles: 338 groups, 166023 native cells. Zero groups meet the criterion of >=5% robust upper and >=5% robust lower; this absence of an identified opposite-direction mixture is driven in part by the very small count of identified upper cases. It does not show that similarly tall/dense forests have identical vertical structure. The per-region median uniform within-bin p95–p05 spread is 0.117–0.181, conditional on interpolation.

Primary aligned 96km equal-cell pooling, >=8 native cells: 4075 region-separated tiles, 162942 native cells. No tiles with >=5% robust upper and lower; zero robust opposite signs between native-mean and pooled estimands. Under uniform interpolation, 163/4075 (4.00%, equal-region mean 4.02%) have opposite point-estimate signs. Native-mean intervals identify 63 tiles; pooled-profile-at-mean-H identifies 243. Different estimands, not improved underlying measurement. All fixed grain/shift/weighting/support settings retain zero robust opposite signs and zero mixed5 tiles. Neither a universal scale-loss mechanism nor an identified widespread reversal is supported.

## Decision
Useful physical result: relative canopy-band allocation is very poorly identified from these 5m aggregated mean profiles without a within-band model and an accurate reference height. Do not infer upper-vs-lower flight preference, flyable volume, or biological selection from uniform interpolation. Keep FD40 and prior biological validation failures. Exact absolute-bin comparisons do not require interpolation, and are a distinct next physical estimand; retain all uncertainty and spatial scale labels. No animal use or FD estimates were fitted.
