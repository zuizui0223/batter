# Mechanistic decomposition of vertical capture allocation, 2026-12-07

Completed [run 47783581911](https://github.com/zuizui0223/batter/actions/runs/47783581911), frozen design 333db512142ed581bce0bc19e3ccffec3f435375; actual execution b1e21b489bef797c9b91de35c4f15ad96efbd142. Same field observations and known five-forest block, no independent biological replication. Exact-name matching, no imputation. Food fraction is dietary composition, not local food supply; profile is a 12 km GEDI proxy, not capture-net microstructure. Capture only.

## Main within-roster comparisons

| Roster | Model | 1 forest held | 5 forests held | Full fit phylogenetic variance |
|---|---|---:|---:|---:|
| diet16 (55 spp,175 rows,16 forests) | phylogeny | .591932 | .676169 | 2.069169 |
| | diet | .590553 | .675850 | 2.006067 |
| diet11 (43 spp,146 rows,11 forests) | phylogeny | .612255 | .681574 | 2.258976 |
| | diet context | .657959 | .670245 | 2.296998 |
| traits11 (48 spp,156 rows,11 forests) | phylogeny | .616791 | .687459 | 2.160119 |
| | environment | .631479 | .674711 | 2.182300 |
| | traits | .626434 | .680182 | 1.218081 |
| | call context | .636223 | .672813 | 1.240897 |
| | both context | .630822 | .675185 | 1.163047 |
| joint11 (35 spp,130 rows,11 forests) | phylogeny | .613688 | .686991 | 2.117162 |
| | environment | .629472 | .677689 | 2.126680 |
| | diet | .629290 | .677458 | 2.185991 |
| | traits | .624862 | .679411 | 1.158860 |
| | joint | .624195 | .677506 | .919229 |
| | joint diet context | .644764 | .671379 | .784594 |
| | joint call context | .636476 | .674436 | .898792 |
| | joint context | .657916 | .674722 | .734622 |
| | joint context iid | .661421 | .675141 | 0 (excluded by model) |

Only diet16 main passed the exploratory gate: gains .00137952 and .00031873 (10/16 and 4/5 forests), very small and not inferential evidence. All environment/trait mechanism candidates failed both-scheme promotion; do not alter the geographic SDM on this evidence. In joint11, context improved 7/11 forests versus phylogeny but mean loss worsened .044228; block gain .012269. Different held folds have different support; all within-roster model contrasts are matched. Full fit variance estimates are model-dependent conditional descriptive reductions, not causal mediation or variance explained by known traits; the ridge kernel is not included in the reported fitted variance shares.

Joint full fit: phylogenetic variance 2.117162 to .734622 (65.3% reduction), share .773719 to .464017; environment-only 2.126680, diet only 2.185991, AR/PF 1.158860, full main .919229. Working conditional coefficient estimates with +/-1.96 SD under fixed fitted variance and chosen ridge: plant .534149 [.008902,1.059395]; AR .777312 [.214010,1.340614]; PF -.264877 [-.738643,.208889]; plant x profile -.303855 [-.557820,-.049891]; AR x profile -.284742 [-.629849,.060365]; PF x profile -.290505 [-.586242,.005232]. These are not calibrated confidence intervals. All traits11 call-context PF x profile -.339946 [-.593252,-.086641]; joint adjustment weakens precision. Two optimizer starts succeeded for most full fits; both-context (traits11) and joint-context (joint11) accepted one successful start; sensitivity to tree and prior is needed. No detection separation. Existing conditional rank reversal and present absolute record allocation have different endpoints; neither establishes actual vertical coexistence or feeding niches.

Robustness run is separate; no new positive claim until checked. Next scientific priority: actual resource/structure matched field data, support auditing, and influence of large-error forests; not automatic promotion from coefficient signs.
