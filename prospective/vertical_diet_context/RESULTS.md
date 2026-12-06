# 捕獲層をまたぐ食物組成の予測（Salto Morato）
2026-12-06 JST。判定: DESCRIPTIVE_SINGLE_CAMPAIGN_BROAD_IDENTITY_TRANSFER_WITHOUT_STABLE_WITHIN_GENUS_GAIN。

## 目的と出典
B63Bの地域間食物同一性検証と追加の識別診断（ce999018974dec575bcbc65b7aef335adc6a4f7b）を、森林内の観測層という別の文脈で評価した。原著は層間のネットワークの非類似や種・相互作用の記録範囲を扱う。今回の新しい記述的 endpoint は、他の2捕獲層における食物組成から除外した層の食物組成を予測し、全種共通・同属共通・種別の学習プロファイルを同じテスト記録で比較すること。
Porto Supi et al. (2026), Oikos e11609, https://doi.org/10.1002/oik.11609 (first published 25 January 2026); data https://doi.org/10.5061/dryad.m905qfvg5. Author repo https://github.com/karolportosupi/Bat-fruit-interaction, fixed source commit 3d4ede895b9c5c2b9419f94458e3badb7440d932. September 2013–August 2014, 61 nights, each layer nominal effort 46,665 m2 h. Data date after the NeoBat compilation's published source-study range (1957–2007); it does not imply independence from every other project panel (e.g. Carvalho 2020 same campaign). No claim of source independence from all prior studies.
Counts are plant-specific occurrences in fecal samples. One sample can contribute several plant taxa. Capture layer is not actual fruit height or ingestion location. Retain literal names and unresolved morphotypes; no taxonomic name correction. The paper's Methods and Table 1 differ in numerical upper-layer description; analysis uses categorical source labels only.

## 1. Source audit
Original pinned layer matrices match the published layer counts:
| Capture layer | Bat labels | Plant labels | Food incidences | Positive matrix cells | Unidentified-genus incidences |
|---|---:|---:|---:|---:|---:|
| Understory |8|27|154|58|14|
| Subcanopy |9|20|109|46|8|
| Canopy |9|17|61|31|9|
Union 9 bat labels, 37 plant labels, 324 food incidences, 135 positive layer-specific matrix cells. Sum of individual matrices matches every cell of the source three-layer pooled matrix. Primary named-genus counts 293, excluding 31 incidences without named genus; named genus morphotypes retained. Raw external matrices not republished; exact source links and blob receipts retained.

## 2. Main held-layer result
Frozen protocol 6905091ddab366d2bb9b373c2851faeb0fb2e1b1. For each held layer, distributions estimated solely on the other two layers, training bats with >=5 named-genus food incidences; evaluate eligible bats with >=5 held incidences. Prediction vocabulary contains training plant genera plus one unseen bucket; all models fixed uniform mixture .10. Equal bat within fold then equal three folds. This is descriptive predictive cross-entropy, not a new fitted occupancy or causal model.
| Held layer | Test bats | Test named-genus incidences | Shared CE | Species CE | Gain |
|---|---:|---:|---:|---:|---:|
| Understory |5|130|1.296493|1.091897|15.78%|
| Subcanopy |5|93|1.338668|1.098590|17.93%|
| Canopy |3|38|1.772540|1.260092|28.91%|
Overall 13 bat-layer cells, 5 distinct bats, 261/293 (89.08%) named-genus incidences evaluated; equal-fold CE 1.4692338153 -> 1.1501928619, 21.7148% reduction, all 3 folds positive, 11/13 bat-layer gains positive. All leave-one-layer means positive. No new geographic replication.
On the separate 11-cell support with >=2 same-nominal-genus training members (Artibeus, Sturnira), genus-pooled CE 1.2047337961 -> species CE 1.2010959964, reduction 0.30196%; 1/3 fold positive, deleting canopy yields negative mean gain. Do not subtract percentages from different supports; the species/global and species/genus comparisons do not partition the same improvement.
| Sensitivity | Test cells | Shared -> species relative gain | Positive folds | Same-genus -> species relative gain | Positive folds |
|---|---:|---:|---:|---:|---:|
| min1 |26|+14.0495%|3/3|−12.6614%|0/3|
| min10 |9|+23.8097%|3/3|+3.6728%|2/3|
| alpha .05 |13|+22.5304%|3/3|−0.1728%|1/3|
| alpha .25 |13|+18.9548%|3/3|+0.6800%|2/3|
| literal plant/morphotype labels |13|+7.7369%|2/3|+0.7601%|2/3|
All negative gains retained. Sensitivities are not independent replicates, and the within-genus signal is not stable.
For the primary >=5 counts cells, mean total variation of named-genus incidence composition is .314388 within same bat across layers (11 pairs, 5 bats) and .522945 between bats within layers (33 pairs, 3 layers). These are different pair and weighting supports, a descriptive corroborating pattern, not a test of the magnitude difference or evidence of all species' invariance.

## 3. Ecological conclusion and limits
The source-conditioned diet profile carries transferable information across capture strata relative to a pooled multi-bat reference; the gain does not reliably exceed a same-bat-genus pooled reference. Together with B63B's weak geographic identity discrimination, this motivates distinguishing broad taxonomic food affiliation from finer species-specific use. It is not evidence that height has no effect, that genus is the causal trait, or that all congeneric bats share diets. Five focal bats and one forest, aggregate fecal incidence counts, temporal/net/detection confounding and lack of local fruit availability prevent individual-level inference. We did not fit a measured fruit trait/height model; FG8 plant-stature and FG9 direct fruit-position support stops remain. FG8 observed full raw stature contrast +.3563465 log units on limited support but within-family residual −.1127050; its common-family result reversed, so do not treat vegetative height as direct fruit height. FG9 recovered zero eligible direct New World regions. No earlier failed gate reopened.

A genuinely new multi-region check needs independent diet networks with source overlap removed plus locally measured fruit traits/season/quantity (and position for a vertical mechanism). A candidate for an expanded source census is Corro et al. (2021) DOI 10.1098/rsbl.2021.0478 (44 compiled networks 1975–2017; https://doi.org/10.6084/m9.figshare.17039935); source overlap must be audited, raw matrices not recovered here. Oliveira et al. DOI 10.5061/dryad.0rxwdbs29 (molecular food webs during ENSO) is another distinct candidate; not assumed independent or height-resolved without audit. Do not claim either is admitted into today's result.
No model refit, new p-values, actual fruit-height calibration, manuscript change, or main merge.

## Reproduction
Retrieve four pinned source matrix files listed in SOURCE_RECEIPT.json. Run `node prospective/vertical_diet_context/run.mjs <matrix_directory> <new_output_directory>` with original file bytes; Git object hashes checked, existing output files not overwritten. This analysis was executed in connected JS environment, CLI wrapper not separately run. Independent reconstruction from source sparse counts checked 6,806 values (max absolute diff 8.88e-16), including 917 prediction rows, 87 score rows, 162 support rows and 44 TV pairs. See independent_audit.json.
