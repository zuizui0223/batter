# MD4J — CT-only transfer to previously unmeasured trait-roster species
2026-12-06 JST. Parent 33de604fa6c9c8d83ee29cde735f3ba809dac069. Protocol 5be54eca9f9016797fa069a8b0d8ba0bbe1f6b33, code 935ad8c2497f6fe78c9e36bc01eca9b50a865a8e, workflow 085eed59810a4d4b0dd4e0d329b70aafe4db7b80. Run 47596674721/job145915170137 SUCCESS. Artifact 15965475088, 166687 bytes, SHA256 4a1667b6c5d2ea0d84623b981161dec8cf8e2b2eab15ca3327ed3784be9a5d1e; result.json SHA256 77cecfa1348de4421a719a50260f79a8626d1928159cf45dca363d0892718956. ZIP CRC/hash verified locally. Same ecological data as prior analyses; independent morphology source, not new ecological replication.

## Support
Exact CT/MD4I archives and pinned field, age, Castillo blobs verified. 98 admitted CT taxa; 17 unflagged common species. Same old 23-row/9-species/7-forest common target cohort reproduced when filtered to common species. CT-only expanded 36 species-condition rows, 18 taxa, 9 forests, 74 pair-condition contrasts. Nine newly available trait taxa all absent from full Castillo97, not merely flagged: Carollia sowelli, Chiroderma trinitatum, Cynopterus brachyotis, Eonycteris robusta, Haplonycteris fischeri, Hipposideros diadema, Mimon crenulatum, Ptenochirus jagori, Rousettus amplexicaudatus. Primary strict forest+genus excludes Paracou (2 donor forests/6 taxa, below frozen >=3/8), leaving 8 forests/16 taxa/38 pairs. Primary novel-any subset 5 forests/8 novel taxa/14 total taxa/21 dependent pairs; no Chiroderma trinitatum. New taxa concentrated in Makiling/Palanan (6 novel taxa, 12 pairs); Neotropics 3 forests, 2 novel taxa, 9 mixed pairs. No aliases, imputation, mixed radius/forearm measurements, acoustic counts or seven-band refit.

## Actual held-genus MAE
B = phylogeny + log CT radius endpoint length proxy; T = B + log(D3/D5); D = B + log(D3/R) and log(D5/R); S = B + mean of two relative digit logs. All training and testing CT only, no Castillo predictor. All models on identical held rows, fixed ridge1, donor scaling, same phylogenetic kernel and group weighting.
| Evaluation pairs | Forests | Pairs | K phylogeny | B size | T ratio | D separate | T improvement vs B |
|---|---:|---:|---:|---:|---:|---:|---:|
|All|8|38|2.16981|1.92259|1.69515|1.82133|+11.830%|
|Previously measured (both)|6|17|2.61473|2.15441|1.86605|2.09205|+13.385%|
|At least one novel|5|21|1.42288|1.42214|1.49684|1.47963|-5.252%|
|Both novel|2|12|1.55242|1.71312|1.58713|1.62945|+7.354%|
|Mixed novel/shared|3|9|1.33651|1.22815|1.43664|1.37976|-16.975%|
Primary novelty gate FALSE: T worse than B, 2/5 wins, delete-one-forest gain [-.127683,+.015223], D also worse by 4.043%. T all-pairs gain positive (6/8 wins) but delete-one-forest range [-.011781,+.377078] includes negative, so not robust on the full roster either. T coefficient positive in all 8 strict held-genus fits (+2.9331 to +8.8581 per unit log ratio), but sign is not evidence of transferable improvement. Novel-any rank B .46, T .4867, D .5267 (MAE primary, no metric switch); shared-only B .7278, T .9278. Novel-any T vs B ordinary forest -2.755%, forest+species -14.093%, forest+genus -5.252%.

## Fixed sensitivity (novel-any strict genus)
|Scenario|Forests|Novel taxa|Pairs|T gain %|D gain %|
|---|---:|---:|---:|---:|---:|
|Primary|5|8|21|-5.252|-4.043|
|Adults|3|4|5|-6.695|-14.309|
|Records >=10|4|7|14|-1.707|+2.654|
|Alternate radius endpoint|5|8|21|-5.399|-4.473|
|Non-Pteropodidae|0|0|0|NA|NA|
|Shared-only donors|2|6|12|+8.422|+7.998|
Non-Pteropodidae has two admissible folds but no novel pairs. Shared-only donors reaches only the two Asian forests (same donor training set), insufficient support; T MAE 1.61150 versus phylogeny 1.53402, not positive against phylogeny-only. Primary novel gain is +7.35% in two Asian forests vs -16.98% in three Neotropical forests; both-novel vs mixed and regional/taxonomic composition coincide, cannot disentangle mechanism. Strong gate FALSE. 
525 fitted ridge models, 3366 held pair-model rows, kernel replay 2.22e-16, augmented LS coefficient max 2.28e-14, internal loss replay zero. Independent local download reaggregation checked 444 MAE/rank groups max discrepancy 6.66e-16, row loss max 8.88e-16. No failed run or code fixes in this stage.

Decision: CT_ONLY_TRANSFER_COMPLETE; NOVEL_TRANSFER_FAIL. Preserve MD4I positive measurement-swap result: it used 34-species original donor roster and only shared taxa evaluated, whereas MD4J CT-only uses 18 taxa and new target composition. These differences are confounded; failure does not establish CT measurements inferior or morphology causally irrelevant. New CT data increase trait coverage but are not sufficient alone for new-species calibration. Next distinct test: fixed dimensionless D3/D5 source-bridged donor union, with exact overlap and no pooling of unlike size proxies, compare same held novel pairs against CT-only and phylogeny/consistent size baseline if available. Need independent new field support to claim generality, retain MD3D/4A unchanged. Main unchanged.