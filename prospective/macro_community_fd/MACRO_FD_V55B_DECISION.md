# V55B decision — COMPLETE, primary FAIL (2026-12-01 JST)

Frozen contract f375c47c75e784b37b5118da5935f965e60581b6; implementation d90b44ad3166c5bb608b757692fed34d93c50ba0; workflow fe9f59cdbe1a0fd8cce58bab20e9916d56f00863. Run [46547549643](https://github.com/zuizui0223/batter/actions/runs/46547549643), job 142302177006, succeeded. Artifact 15438654466, 307126 bytes; independently retrieved ZIP SHA256 f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b, registry match and CRC clean. Result JSON SHA256 0a27cb7e533ddea8baa300f07b58ead145ebdb6a715cdd1c1c9ea3386cfefa75; prediction CSV f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf; phylogeny NPZ d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69. All six designs SCORED, all pass=false. V55A support reproduced exactly; 145 rows, 122 species/58 genera/13 families, six regions; focal exclusion 119 rows, 97/53/11. Native GEDI/climate mask and source replay passed. This is mapped regional forest exposure, not actual habitat selection or height use.

Relative MSE reduction (%; positive favors first model); endpoints scaled within each training fold.

| Design | A-W height | A-W PAVD | A-W joint | A-B joint | W-B joint | AW-A joint | B-N joint |
|---|---:|---:|---:|---:|---:|---:|---:|
|24 km full|4.256|-5.293|-1.533|-3.257|-1.698|-1.934|58.117|
|24 km excluded|5.890|2.103|3.682|2.357|-1.375|-1.931|60.626|
|12 km full|4.511|-5.272|-1.324|-2.996|-1.650|-1.956|57.370|
|12 km excluded|6.581|2.238|4.095|2.837|-1.312|-1.921|59.627|
|block equal full|2.017|-3.819|-1.494|-3.847|-2.319|-1.781|55.610|
|block equal excluded|3.184|5.579|4.617|1.761|-2.994|-2.893|52.592|

Primary full joint A-W conditional bootstrap 95% [-11.677,+4.502]%, excluded [-1.026,+7.584]%. Full A-W height [+0.784,+7.949]%, excluded [+1.714,+9.428]%; full A-B height +1.739% [-1.463,+4.801]%, excluded +3.701% [-0.478,+7.172]%. Thus the favorable height comparison versus wing alone does not establish incremental benefit over the common baseline. Full primary A-W joint positive in only North America and South America; excluded positive in North America, East Asia and Africa (2/6 and 3/6, not >=4). All primary superiority gates fail except height nonnegative; full AW-A upper one-sided 95% -0.748%, meets fixed incremental-wing margin but does not imply biological irrelevance of wings. Excluded A2-W joint positive (4.172%), but cannot replace primary A or PAVD failures. Full and excluded results are overlapping cohorts, not independent replication. Do not select a favorable endpoint/region/cohort. W-B point gains negative in all six; B-N positive 52.6–60.6%, bundled baseline includes climate, geography, body mass, cover/PAI and phylogeny; does not identify which component or causal mechanism.

Independent local scoring audit: 792 prediction rows, all archived model raw and standardized MSEs, contrasts, per-region and leave-one-region gains, and all frozen genus-bootstrap quantiles recomputed from CSV, maximum absolute discrepancy 9.66e-14, valid-draw counts identical (9998 full/9979 excluded). Phylogeny matrix 160x160, unit diagonal and positive-semidefinite checked. This replays scoring, not a separate numerical refit or re-download of raw environmental rasters. Executed audit script SHA256 108c6cb06ccca655e43d8bfefd20c01ac712032bbf7b8c9f0379533b4c474483, output JSON f8932f18ebb0a063104b63de5165f546d34de8299437be2a98bc2beccf6fae57, delivered as local files.

Post-result fixed-prediction diagnostic, NOT a replacement test: assess full-fit predictions only on the same 119 retained rows and reweight within region/genus/species; then compare excluded-refit predictions using original full-fold response scales (avoids scale change).
| design | full cohort A-W joint % | full fit, restricted scoring | excluded refit, common full scale | excluded refit, own scale |
|---|---:|---:|---:|---:|
|24 km|-1.533|2.610|3.649|3.682|
|12 km|-1.324|2.812|4.060|4.095|
|block equal|-1.494|3.900|4.587|4.617|
Most point-estimate change occurs on changing evaluation composition/weights, not refitting; this arithmetic comparison does not isolate causal lineage effects or supply a new significance test. Primary conclusion unchanged.

Close V55 fallback per frozen contract, no tuning, additional endpoint search, threshold change or new same-data rescue. V50/V51/V52A/V54A support stops and earlier failed transfers unchanged. Broad-scale mapped range association has substantial predictable baseline information but no demonstrated general sensory superiority or robust independent trait mechanism. The next manuscript-level step is evidence synthesis across original macro tests, distinguishing measured profile association, context dependence and actual flight space; independent standardized height-resolved observations are necessary to establish proposed sensory partitioning. No main merge/submission.
