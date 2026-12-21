# batter 鉛直層 統合DB v1（2026-12-21）

`integrated_v1.sqlite` は、リポの拡張DB（凍結v13 → intake v1〜v7 を手元で再実行したもの）の全表をそのまま残し、`int_` で始まる4表と1ビューを足したものである。目的は、リポ各所に散っていた種×層の観測を**記録の質ごとの段（tier）**に分けたうえで、1つの長い表にまとめること。v7までの表は一切変更していない。

## 再現

SQLite本体はリポに入れていない（`replay_chain.sh` で再構築できる）。`tables/` には `int_` 表をCSVで置き、`MANIFEST.json` には入力のハッシュと行数を記録した。


`bash replay_chain.sh /path/to/batter WORKDIR`

この1本で、凍結ZIPの復元（SHA-256照合）、v1〜v7の再実行、リポから4表の取り出し（git blob idで固定）、統合、読み戻し検証、種順位の一致検定までが通る。2026-12-21にきれいなフォルダで再実行し、行数・合計・検定結果が一致することを確認した。

## 表

| 表 | 中身 |
|---|---|
| `int_layer_obs` | 7,124行。1行 = 1出典 × パネル/地点 × 層 × 種。`count`、`proportion`、`rate`、`presence` のどれか、層の順位 `layer_rank`、相対位置 `layer_rel`（0 = 最下層、1 = 最上層）、努力量、元の表と行キー |
| `int_source` | 99出典単位。tier、元の表、cohortとの関係、`stack_group`（同じ調査の別表現。**同じstack_groupの行は絶対に足し合わせない**）、元のゲート、既使用歴 |
| `int_taxon` | 原表記 → `taxon_key`（表記そのもの、誤記修正済み）→ `concept_key`（DBが見つけたMDD候補が1つだけの場合はそのMDD受理名）、それぞれの対応規則 |
| `int_landscape` | 景観 → 国・地域・DBの代表座標 |
| `int_default_frame`（ビュー） | tier A、A+、B、C。A2（別表現）を除き、1調査1表現にしたもの |

## 段（tier）

| tier | 定義 | 出典単位 | 行数 |
|---|---|---:|---:|
| A | 対になった二層カウントで、努力比が既知または公称等努力（v6作業ビュー、31景観・777対・1,554セル） | 34 | 1,554 |
| A+ | Aの景観にある新しい区画。Erasmy Białowieżaの8区画のうち、DBにないE2〜K4の7区画（3高度、検出器夜） | 7 | 756 |
| A2 | Aと同じ調査の別表現。3〜4層版、区画・夜・時間単位、Nouraguesの採食バズ付きパス（31,117パス、バズ7,538） | 16 | 3,890 |
| B | カウント・割合・率があるが、層ごとの努力量が不明または対応していない。Iwokrama、Pakitza、San Rafael、Yurubí、Francis（Kuala Lompat、Sepilok）、Andreozzi（レッドウッド5地点）、Menzel、Tanshi 2021 | 9 | 782 |
| C | 在のみ、検出、最頻層のみ。Whybird、Gonzalez Makiling、Kenya Meru、Simandou、Hodgkison、Pounsin | 6 | 142 |
| M | 層の周辺合計しかない（Duco、Trinidad、Hodgkisonの層努力、Zubaid、Tanshi 2019、Basham等）。登録のみで行はない | 9 | 0 |
| G | GPS高度の軌跡（Movebank 9件）。登録のみで、データは読み込んでいない | 9 | 0 |
| X | 鉛直でない資料（Sabahの河畔点、ATLANTIC BATS、GBIF等）。登録のみ | 9 | 0 |

## 規模（同じ種を2回数えない既定の枠）

| 枠 | 景観 | 種（concept） | 記録 |
|---|---:|---:|---:|
| 統合前：対の群（A） | 31 | 204 | 196,923 |
| + A+ | 31 | 204 | 198,640 |
| + B | 40 | 269 | 286,471 |
| + C（既定の枠） | **44** | **308** | 286,571 |

地域ごとの景観数は、アフリカ 1→4、アジア 3→6、北米 1→3、オセアニア 0→1、南米 20→24、欧州 5（変化なし）、中米 1（変化なし）。新しく入った104種のうちアフリカが52種を占める。この104種には、凍結形質表の翼の値（AR）が1種もない。

## 読み戻し検証（`verify_integrated.py`、30項目すべて合格）

- tier Aは、v6ビューと景観×方法ごとに行数・合計とも一致した（33単位、1,554セル）。
- nativeの8ビューも、行数・合計が元の表と一致した。
- Yurubíの合計296、Tanshiの地上16・林冠61、Francisの108と113は、いずれも元の表と一致した。
- Pakitzaは区分の合計が元のセルと一致した（616。印刷合計は615で、元表の照合で不一致とされた2行を含む）。
- Erasmyの合計2,417は元のCSVと一致した。E1では全夜が、cohortが使った対応夜を含んでいた。
- 出典内の重複セルは0件。整合性チェックも合格した。

## 分類の注意

- 対の群の中にも同じ種が別名で入っている。たとえば artibeus_cinereus と dermanura_cinerea、lonchophylla_thomasi と hsunycteris_thomasi、mimon_crenulatum と gardnerycteris_crenulata など。`concept_key` でまとめると219表記が204種になる。
- MDDの候補が1つだけでも、そのMDD名に寄せると、DBが「historical concept not certified」とした統合も含まれる（例：molossops_paranus → cynomops_planirostris）。そのため検定は `taxon_key` でも再実行した。
- sturnira_adrianae と S. ludovici、pteronotus_rubiginosus と P. parnellii、Balionycteris maculata と B. seimundi は統合せず、`int_taxon.note` に記録した。

## 最初の使い道：種の鉛直位置はほかの段・ほかの景観でも再現するか（`cross_tier_concordance.py`）

**手順**

1. tier Aから種の得点を作る。応答は y = log((U+.5)/(L+.5)) − log(努力比)。パネルと種の加法モデルで、重みは 1/(二項分散 + τ²)、種にはリッジの事前分布を置く。
2. 対象の出典ごとに、種の上下の位置を出典の中だけで得点化する。使うのは順位だけなので、出典内で一定の未知の努力比は打ち消される。
3. 対象の景観がAに入っている場合（Białowieżaの新区画、Makiling 2016〜18年）は、その景観を除いてAの得点を推定し直す。
4. 共有種が5種以上の出典をFisher zでプールする。Białowieżaの7区画は1出典として扱う。

**結果**

| 枠 | 出典 | 種×出典 | ρ | 95%区間 |
|---|---:|---:|---:|---|
| 全体 | 8 | 173 | **0.32** | 0.17–0.46（並べ替えp = 0.0002、7/8が正） |
| Aにない景観だけ | 6 | 151 | 0.31 | 0.15–0.45 |
| 同じ科の中（科平均を除く） | 6 | – | 0.27 | 0.10–0.42 |
| 同じ属の中（同属種） | 4 | – | 0.47 | 0.21–0.67 |

- 出典別の値：Iwokrama 0.38（65種、p = 0.0008）、Pakitza 0.29（45種、p = 0.027）、San Rafael 0.11（26種。4層すべてが下層0〜10.5 m）、Yurubí 0.50（5種）、Pounsin 0.71（5種）、Gonzalez Makiling 0.34（10種）、Białowieżaの新区画 0.50（12種、p = 0.054）、Andreozzi −0.10（5種）。
- 頑健性：τ² = 0.25 と 4、事前分散 1、`taxon_key` のどれで計算しても、ρは0.30〜0.34の範囲に収まった。

**注意**

- 探索的な解析であり、事前登録はしていない。
- Iwokrama、Pakitzaは同属種の解析（vertical_congeners）で、San RafaelはU4A診断で、すでに一度見られている。厳密な独立holdoutではない。
- 共有種が5種未満の出典（Francis 2地点、Tanshi、Menzel、Simandou、Whybird、Kenya、Hodgkison）はプールに入れていない。
- Iwokramaの割合は丸めのため同順位が多い（65種中37）。
