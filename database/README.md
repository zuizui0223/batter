# コウモリの上下利用データベース BatVerticalDB v1.1（2026-12-25）

森の中でコウモリが使う高さを、種ごと・層ごとにまとめたデータベース。あわせて、形質、食べ物、森の構造、群集、出現地点、このリポジトリで得た結果の一覧も入れた。元は公開されている論文、学位論文、公開データで、自前の野外調査ではない。

*A compilation of bat use of forest height (species × layer × site) from published surveys, joined to traits, diet, forest structure and occurrences.*

## 規模
29表、合計約59万行。柱になるのは `layer_records` で、次の内訳になる。

| 層別の記録（重複を除いた主表示） | |
|---|---|
| 地点 | 53（捕獲38、録音15、ほか） |
| 種 | 329種、15科 |
| 記録の行 | 8,085 |
| 国と地域 | 27（`sites` の59地点で） |
| うち統合解析に使った森林 | 44 |

**どういう意味で最大か。** 探した範囲では、コウモリの高さ利用（種×層×地点）を集めたものとしては最大。比べた相手は熱帯林の脊椎動物の上下利用をまとめた Basham et al. 2023（*Biological Reviews*）で、その公開表のコウモリは22研究だった。コウモリのデータベース全体として最大という意味ではない。洞窟の DarkCideS や GBIF のほうが、種数や行数は多い。

## 使い方
```
python3 to_sqlite.py        # tables/ から BatVerticalDB.sqlite を作る（追加のライブラリは不要）
python3 check.py            # 主な結果をこのデータベースだけから計算し直す（pandas、SciPy）
```
CSV のまま `tables/*.csv.gz` を開いてもよい。種の名前は `accepted_key` でどの表ともつながる（MDD 2.0 の分類）。

## 表
| 表 | 中身 | 行 |
|---|---|---|
| `layer_records` | 層別の捕獲・録音。`primary_representation=1` が主表示、0は同じ調査の別の切り方 | 8,352 |
| `forest_species` | 統合解析で使った「森×種」の上層の割合 | 749 |
| `layer_hourly`、`feeding_passes` | 時間ごとの上下、餌取りの音 | 37,438 |
| `heights` | 実際に測った高さ（3次元の飛行位置、鉄塔、同位体からの推定など） | 15,557 |
| `acoustic_events` | 1回ごとの自動録音（ボルネオ 134,920、カンシリオ 64,275）。高さの情報はない | 199,195 |
| `layer_community` | 種ではなく群集で報告された層別の値 | 88 |
| `traits`、`trait_values`、`trait_basis` | 種の代表値、元の値すべて、指の値の質 | 82,846 |
| `foraging`、`food_links`、`resources` | 食べ方、食べた物、虫や果実の量 | 19,525 |
| `forest_structure` | 林冠と葉の量 | 2,953 |
| `community`、`occurrences`、`country_list` | 高さを問わない群集、出現地点、国別の種 | 190,185 |
| `species`、`species_names`、`name_alerts` | 1,485種の一覧、元の表記との対応、名前の注意 | 5,990 |
| `sister_species`、`relatedness` | 姉妹種、系統の近さ | 18,114 |
| `sites`、`sources` | 地点と座標、出典と利用条件 | 1,499 |
| `findings` | これまでの結果103項目。強さと限界つき | 103 |
| `documents` | 全ブランチの文書4,269点の索引（題、場所、日付） | 4,269 |
| `branches` | 448本のブランチと扱い | 448 |
| `table_map` | 元の317表が、どの表に入ったか | 317 |
| `literature_screened` | 探した文献の候補 | 660 |

## 使う前の注意
- `layer_records` の主表示は、同じ調査を二重に数えないように選んである。全行をそのまま足すと重複する。
- `community` と `occurrences` は、元のデータどうしで同じ個体を含むことがある。足し合わせて個体数にしない。アフリカの GBIF 記録4,444件は African bat database と重なる可能性があり、`maybe_in_african_database` に印をつけた。
- `community` のボルネオとカンシリオは、`acoustic_events` を地点と日付で数えた値。両方を足さない。
- `acoustic_events` の種名は自動判別で、努力量もそろっていない。音のグループまでしか分からない録音は、種を空欄にした。
- 層の切り方と努力量は調査ごとに違う。森の中での順位で比べる。
- 42地点の座標のうち一部は、保護区の中心などのおおよその位置（`coordinate_note`）。
- `trait_basis` の `level 4` は、亜成体や近縁の型から取った指の値。主な結果では使っていない。
- 指の値の疑わしい1種（*Molossops temminckii*）は `name_alerts` に書いた。別の資料の値に替えても、骨の結果は .50 から .51 で変わらない。

## v1.1 で加わったもの
前の版の一時保存 `integrated-vertical-db-v27` にだけあったデータを入れた。層別の記録と主な結果は v1 と同じ。

- アフリカとアジア16か国の GBIF 出現記録 108,200件。すでにあった15,681件を除く92,519件を追加した。インドネシア、フィリピン、ケニアは途中までの取得
- ボルネオ SAFE の録音（45地点）とカンシリオの録音
- セヴェンヌ42林分の録音、林の構造、ガの数
- フィリピンの保護区のオオコウモリの捕獲数 190件

## 入っていないもの
- 11月の広域解析で使った欧州の GBIF 記録 219,960件。一時保存 `gvsm-gbif-fixed-snapshot`（2027年2月23日まで）に入っているとみられる。
- GitHub の一時保存は、ほかに約4,250個ある。名前から元データらしいものは290種類で、中身は開いていない。整理版に入っている表の元データも含まれる。一覧と期限は `legacy/STORED_FILES.csv`。

## 利用条件
出典ごとに違い、`sources.licence` に書いた。

- 層別の調査の出典25件のうち、再利用してよいと確かめられたのは6件（CC BY か CC0）。残り19件は未確認か、制限がある。
- 東南アジアの記録（SEABCRU）のすべてと、新しく加えた GBIF 記録のうち23,465件は CC BY-NC 4.0 で、商用には使えない。
- ボルネオとカンシリオの録音は CC BY 4.0。
- GBIF の16か国分は検索結果の写しで、引用用の DOI がない。論文に使うときは GBIF で派生データの DOI を取る。

データベースとして論文に付ける前に、19件の条件を確かめること。

## 作り方
`build/build.py` と `build/finish.py`。元は `analysis/vertical-db-integrated-20261221` ブランチの v27（SHA-256 `593fe69f…1376` の zip）。大きい入力（v27 本体と全文書の本文）は入れていない。整理版に入れなかった177表は `legacy/old_tables/` に残した。
