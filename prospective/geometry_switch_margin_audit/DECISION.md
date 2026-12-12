# Decision: raw switch excess retained; broad magnitude excess not robust
12 December 2026 JST. Outcome-aware audit of the frozen G3 evidence. Protocol ff2269ff80dc749778f5104c6df3bf356ac32eb3; replay b4f9722b36a753ac65b2f05012d91742646c3c88; result 4a785201d5465e5c522411a91c75fdf814c6685d (blob 9c9f248d0f0cc827895d4ccab7e5373cdd0de4f2). No new observations, fits, strata, traits, or ecological source correction. Connected JS execution; standalone Node CLI not run.

## Replay
27986 conditional tables, 625687 margin checks, 182 original observed/normalizer checks, 56 switch-reference checks; maximum original discrepancy 0. Maximum DP normalization error 1.0502709812953981e-13. Original counts, trait values, seeds, effort transforms and forest-pair weighting retained. No pooled significance test.

## Primary magnitude statistic
M=min(abs(D_A),abs(D_B)) on an original G3 switch, zero otherwise; D=F_digit−F_PF. Forest-pair mean M in percentage points, including zero for nonswitches. The mean is the integrated exceedance curve, not a change in total FD or ecosystem function.

| Transform | Observed M (pp) | Reference M (pp) | Excess (pp) | Positive forest pairs /11 | Minimum pair-deletion excess (pp) | Failed incident-forest deletion (excess pp) |
|---|---:|---:|---:|---:|---:|---|
|rate|1.1904|0.4905|0.6999|3|0.1768|Paracou -0.1302|
|raw|0.4040|0.2743|0.1296|4|0.0107|RioDoce -0.0913|
|pseudo|0.8353|0.3717|0.4635|4|0.1512|Paracou -0.0868|
|cap30|0.7705|0.3415|0.4290|4|0.1137|Paracou -0.0480|

All four point estimates positive, but each transform fails at least one incident-forest deletion. Primary robust magnitude criterion fails. All pair deletions positive does not resolve shared-forest dependence.

## Fixed descriptive threshold sensitivity
Percent of forest-pair-weighted comparisons with a switch and both endpoint abs(D) greater than threshold. Observed/reference.
| Threshold (pp) | Rate | Raw | Pseudo | Cap30 |
|---:|---:|---:|---:|---:|
|0|68.18/31.75|59.09/26.10|59.09/32.44|59.09/31.20|
|0.5|22.73/18.44|27.27/14.52|22.73/18.78|31.82/17.42|
|1|22.73/13.28|27.27/9.63|22.73/12.15|22.73/11.30|
|2|22.73/6.95|0.00/4.41|22.73/5.41|22.73/5.00|
|5|13.64/2.21|0.00/0.32|0.00/1.20|0.00/0.80|
Rate: eight of 12 condition pairs switch; five have min(abs(D)) <=0.5 pp. Three exceed 2 pp and all three involve Paracou: Amana (3.698 pp), Pinkaiti unlogged (5.262 pp), RioDoce (6.476 pp). Pinkaiti shares one unordered forest pair across logged/unlogged conditions; hence the weighted fraction is 22.73%, not 25%. Paracou–RioDoce D=−22.315→+6.476 pp, but Paracou's elevated sampling is heterogeneous; no new calibration. Raw records have no switch exceeding 2 pp; only rate has switches exceeding 5 pp. Thresholds are descriptive, not biological meaningfulness cutoffs.

Strict >=10 count roster: two comparisons, three forests, one switch. M excesses (rate/raw/pseudo/cap30) 0.8405/0.3296/0.8703/0.7761 pp. Removal of Amana gives zero excess; removal of Paracou leaves no pairs. No broad confirmation.

## Manuscript consequence
Retain the original raw ordering-switch result 68.18% vs 31.75%, exact trait/roster geometry, and conditional atlas counterexample. Do not interpret the switch count as a general large functional reversal, or the three large examples as independent replication. The atlas's 400/480 opposite changes are a distinct scenario, not observed switch magnitude evidence. The central supported conclusion remains that species affinities do not fully determine *recorded* vertical functional partitioning. The magnitude and mechanism of large changes remain unresolved.

Proposed additional Results sentence for the manuscript (not applied to consolidated branch):
"Weighting each ordering reversal by its smaller absolute endpoint contrast, rather than counting near ties and large reversals equally, yielded a forest-pair mean of 1.19 versus 0.49 percentage points under the conditional reference. The excess was positive under all four count treatments but reversed after removal of an incident forest (Paracou for effort-adjusted treatments; Rio Doce for raw counts); all three primary reversals exceeding two points at both endpoints involved Paracou. Thus broad magnitude excess was not robust to shared-forest influence."

Decision: RAW_ORDER_SWITCH_EXCESS_RETAINED / MAGNITUDE_EXCESS_NOT_FOREST_ROBUST / NO_NEW_FIT. Freeze archive-based reversal diagnostics. No more threshold search or additional fits to these data. Future validation requires independently sourced matched stratified observations and comparable geometry/effort. No manuscript, main branch, data or existing results modified.
