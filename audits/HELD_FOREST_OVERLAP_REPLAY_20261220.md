# Held-forest community functional validation — overlap extension receipt

2026-12-20 JST. Parent decision: [primary fixed-H test](HELD_FOREST_HORIZONTAL_WING_FD_DECISION_20261220.md). The primary decision is unchanged. The extension scores 1 − |q_i − q_j| on equal-weight pairs of the same observed/H-matched roster in each panel. This is two-bin conditional allocation overlap, not geographic overlap, direct flight-space use, abundance, or observed coexistence.

[Actions run 50613806189](https://github.com/zuizui0223/batter/actions/runs/50613806189), head 27574e4ae3ba3347b02f70a23ee72663ce6d8b77, job 156175910977: completed success. CI log confirms fixed capture, decision and H hashes, oracle identity, holdout and source roster checks. Overlap step succeeded; local replay and CI agree to printed precision. CI artifact 17361426077, registry SHA256 05db71f1f5095e72f3532724c708080c2f8027aa99934e6a5d9b13ae05cc5ac9, 281093 bytes (registry metadata, not downloaded/verified independently).

| Main evaluation | Mean pair-overlap error | Pair MAE |
|---|---:|---:|
| common | .33686 | .33686 |
| digit | .26774 | .27747 |
| history | .12592 | .20797 |
| history+digit | .14624 | .21266 |
| oracle q | 0 | 0 |

History outperforms blend for pair MAE in main and >=10 counts (0.23141 vs 0.23149), but verified-zero scenario reverses slightly (0.19279 vs 0.19100). No reliable broad blend gain; centroid-gap support does not establish overlap or Rao-F recovery. These are already outcome-exposed data. Retain the no-retuning gate and distinct endpoint definitions. Results: [summary](../prospective/heldforest_horizontal_wing_fd/overlap_summary_20261220.csv), [forest metrics](../prospective/heldforest_horizontal_wing_fd/overlap_forest_20261220.csv).

[Post-snapshot evidence delta](BAT_VERTICAL_DB_POST13_EVIDENCE_DELTA_20261220.md): 24 candidate rows with dependence and limiting evidence, linked from companion v1.1.1 on the paper branch. No new independent field observations or main/atlas revision.
