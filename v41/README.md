# v41　歴史標本の翼指比と鉛直利用

2026-12-18。v13凍結入力の729行を対象にした追加表。元のSQLiteを変更しない。v37/taiは別の捕獲年比較であり、この分母に含めない。

## 照合と採否

[inventory.csv](inventory.csv) の taxon_key で左結合し、augmented を使う。729行中3行はキー欠落、6行は二名式外。二名式203キーのうち原表の有効なLD3/LD5は61キー335行。旧名照合で1キー8行、標本で7キー38行を追加して69キー381行。種名の重複を含む。残る134キー中24キーに範囲だけがあり、110キーは未補完。全欠損種について文献が存在しないという判定ではない。

[標本列](specimens.csv) は原表の左からの列番号、単位mm。[集計](audit.csv) は完全な59標本10分類群。中手骨と各指節骨を足し、長さの種平均同士を割った。P33の0は第3指第3節の掲載欄がない表での加算分。欠けたセルは空欄で個体ごと除外。測定部位・集団差を含み、現地個体の全指長とは一致を保証できない。

- [Husson 1962](https://repository.naturalis.nl/pub/317869/ZV1962058001.pdf) 表III、V、IX、XI、XIX、XX、XXI、XXIX。PDF先頭を1として42、54、103、119、169、174、179、242ページ。Vは [Peronymus leucopterus](https://www.mammaldiversity.org/taxon/1004788/)、XXは A. lituratus fallax。XXIは先頭2点のみ。XIXは [Artibeus cinereus](https://www.mammaldiversity.org/taxon/1005003/) に既存の有効値があるので Dermanura cinerea にその値を割り当てた。既存値との重複3種で標本由来値の相対差は−2.6%、−1.4%、+7.3%。標本画像で数値を照合し、OCRだけの表は採用せず。
- [Andersen 1912 p.675](https://archive.org/download/catalogueofchiro01brit/page/675/mode/1up.jpg) の成体3点は table=675。画像は catalogue.py で再取得可能。別途 pymupdf、requests、pillow が必要。
- [範囲情報](ranges.txt) の A は同目録のページ。各部位の最小・最大の和から外側の範囲を作成。A743は雌雄別合計の外側。数字のみは [Dietz & von Helversen 2004](https://www.fledermaus-bayern.de/downloads?_hash=MRMyufFgFfY9_TUyQcFQ17ptBjZOXx1Aa-rX4hgq8fs&ctx=a%3A1%3A%7Bs%3A2%3A%22id%22%3Bi%3A186%3B%7D&d=attachment&f=illustrated_identification_key_to_the_bats_of_europe.pdf&file=files%2Fupload%2FDownloads%2Fbestimmungshilfen%2Ffledermaus_bestimmungsschl_ssel.pdf&p=upload%2FDownloads%2Fbestimmungshilfen%2Fillustrated_identification_key_to_the_bats_of_europe.pdf) のテキスト抽出行。指長の範囲の中点同士を割る感度解析専用。下限D3lo/D5hi、上限D3hi/D5loは信頼区間ではない。範囲追加比較で相手と区間が重ならない対は捕獲・音響ともゼロ。

## 結果

[順位](scores.csv) は同一パネル内で指比が大きい種ほど努力量補正後の上層割合が高いと予測。同順位は0.5。全対平均と、パネル平均を森林内で平均して森林を等重みとする値を併記。学習を伴わず、他森林から順位を学ぶ77.9%の検証とは別。

- 捕獲の元の14森林で68.0285%から68.0235%。15森林全体で70.16%。対を等重みとすると75.15%から73.66%。対象の変化を予測改善と解釈しない。
- [標本で新たに成立した比較](capture_added.csv) は14森林216対、森林平均66.90%。参加した新規4種だけで比を入れ替えた24通りのうち観測以上3通り。交換可能性を仮定した探索的な片側p=0.125。標本を種内復元抽出した5,000回の中央95%は65.64–72.27%。森林間や既存値の不確実性は含まない。A. lituratus を外すと3森林73対で66.44%。音響は1森林9対で55.56%、新規1種で置換不能。
- [森林間変動](variation.csv) はv38の手順。森林間の上層割合差の絶対値から条件付き標本誤差期待値を引き、森林対ごとにまとめ、種ごとに平均。平均位置の50%からの距離を調整し、対数指比を追加。捕獲5以上で28→32種、22属。1標準偏差当たり−0.28ポイント、偏相関−0.030、両側19,999回置換p=0.877。属ごとに外したRMSEは9.68→9.76ポイント。10以上でも23種、11.88→13.29。音響は標本追加だけでは反復8種・5属の条件に届かない。種内の移動、競争、上下各層の捕獲率変化を識別する解析ではない。

再現はリポジトリ直下で OPENBLAS_NUM_THREADS=1 python v41/check.py 。Python 3.12、NumPy、pandas、SciPy、v27/common.py、v38/run.py、v13凍結入力を使用。
