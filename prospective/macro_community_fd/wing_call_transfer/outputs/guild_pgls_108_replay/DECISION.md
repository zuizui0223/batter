# Decision — exact original replay PASS, common-roster external-label ML PASS, fixed-lambda sensitivity FAIL

2026-12-01 JST. Original analysis located at 86c94933d0a6dd944b611fd4d717d68236dff67a. Frozen same-roster comparison 4dc617b94c5954f9c7ab251234ecaa90bf445613, code e44f2f654a4393265f464eeb9d8eb5e08e30b564, workflow 0916c246927c4c2b62bd07496abf714c1044da8a. Run [46635925248](https://github.com/zuizui0223/batter/actions/runs/46635925248), job 142602275562 succeeded. Artifact 15482031175, 5027 bytes, independently retrieved ZIP SHA256 7bd21306192107f34415c76006abb015371257ce9bcd50fbdd3e0b38fc9c35de and CRC checked; JSON 22713 bytes SHA256 1d601675568ca57c395ee2f21f21ee10f29895d469dd12b9898193bb8af61509. Original code, mapping and archived JSON/CSV Git blobs plus V55B input member SHA256 all verified in runner. All 323 numerical JSON entries replay to maximum absolute discrepancy 5.6204e-11, no differences outside frozen tolerance, identical categorical results and byte-identical species table. JSON differs in floating-point final digits. The numerical replay establishes reproducibility of that implementation, not independent validation of its biological conclusions.

## Label agreement

Exact 58/108 animal-eating species overlap external Table S2 (29 genera); remaining 50 not exact matches. Five-class and coarse three-class agreement both 50/58 (86.21%); equal genus 82.18%. Certain 44/47 (93.62%; 23 genera), uncertain 6/11 (54.55%; 7 genera). All 8 discordances are Vespertilionidae. Of 5 original uncertain discordances, several Myotis and open-edge labels differ; 3 discordances had been called certain. External labels not a gold standard and source both uses Denzinger & Schnitzler definitions; labels are independent of this analyst's assignment, not necessarily independently observed habitat use. Agreement on the overlapping cohort cannot establish 108-species accuracy.

| Original / External | open | edge | narrow |
|---|---:|---:|---:|
| open |10|2|0|
| edge |3|23|2|
| narrow |0|1|17|

## Same-roster three-level PGLS

All full-common 58 and certain-common 47 class supports admitted (>=10 species, >=3 genera each). Original estimator uses intercept + log body mass + separate edge/open indicators, narrow reference; no new forest response fit.

| labels / lambda | AR geometric % [conditional t 95% CI] | WL geometric % [conditional t 95% CI] | joint gate |
|---|---|---|---|
| Original ML |23.322 [13.517,33.973]|41.652 [24.280,61.453]|PASS|
| External ML |20.861 [11.444,31.074]|36.908 [20.066,56.112]|PASS|
| Original lambda=1 |7.423 [-6.134,22.938]|26.657 [3.779,54.578]|FAIL|
| External lambda=1 |6.812 [-6.514,22.037]|25.003 [2.179,52.926]|FAIL|

All four full common ML **full-model lambdas are 0**, at boundary; mass-only reduced-model lambdas estimated high. External ML omnibus LR p .046881/.002943, Holm contrast p .00002610 for both. Original lambda1 Holm p .291997/.041935, external lambda1 .325892/.061381. The unadjusted conditional WL interval at lambda1 excludes zero but external joint gate fails and external Holm p is >.05. Certain-only 47 ML passes for both labels, lambda=0 for all full models; original AR/WL +25.822/+44.586%, external +22.838/+40.506%. Fixed lambda1 both fail joint gate: original +10.322/+32.179, external +7.390/+27.806. No selecting lambda by favorable significance. The previous 42-taxon two-level and 97-taxon three-level comparisons are distinct cohorts/models. On this matched roster, replacing labels shifts estimates less than imposing full Brownian covariance, but that difference is a conditional model sensitivity, not variance partition or causal attribution.

## Narrow-guild support and original prediction audit

NF 8 taxa, 2 genera in both label sets, NG 10/5 genera original and 11/4 external. The frozen >=10 taxa and >=3 genera per arm gate fails for NF; no new T2 inference, TOST or convergence claim. Original 108 T2 ratio/non-significance is not equivalence.

T3 original run_T3 estimates a separate lambda for each model using the full set of outcomes before genus holdout, then passes it to BLUP prediction. This is outcome-informed hyperparameter selection, so original genus-held-out errors are not a strictly training-only external validation. The exact replay confirms the code reproduces these scores, not the validity of that prediction design. Preserve original result. Any correction must be a narrowly registered technical audit (same cohorts, formulae, folds and data, estimate lambda on training only); cannot rescue prior V55B failure, establish independent performance, or motivate additional same-data tuning.

Decision: replicate broad guild-wing association under original ML estimator with external labels, but strict covariance sensitivity fails, and no comparative superiority/actual forest use evidence. Original 108 result no longer missing, external prior 42 result, 97 ordered gradient failure and Neotropical comparative failure preserved. No main merge/submission.
