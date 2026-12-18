# 方法と原資料の照合

## 捕獲割合と区間

[前回の計算](../README.md)に合わせ、同じ調査で両種とも５捕獲以上を対象にした。上層 U、下層 L、努力比 r（上／下）に対し 100 U/(U+rL)。１森林に複数の調査があれば両種がそろったものの平均をとり、比較元の各森林に同じ重みを与えた。種名は[前回の対応表](../../wing_distance/inputs/coverage.csv)のキーで表示。旧名や種概念の地域差は解消していない。

[check_eight.py](check_eight.py) は各種×調査の補正前確率に独立な Beta(U+0.5, L+0.5) 事後分布を置き、努力補正を通した累積分布から重み付きの確率質量を計算する。各項の和・差の分布を畳み込みで求めた。単位区間を24,576、98,304分割して照合。joint_grid_lo、joint_grid_hi は離散化の幅で信用区間を示さない。履歴と評価の記録が重ならないため、履歴で翼指比の大きい種が下位になる確率と、評価地で上位になる確率を掛けた。変化幅は同じ種の評価地と履歴平均の差の絶対値で、逆転したことによる再条件付けはしていない。点推定は観測割合の差で、区間は差の事後分布の2.5・97.5百分位。事例間には同じ調査や種を共有する依存があり、モデルは検出率の違い・再捕獲・過分散を含まない。比較した別の事前分布は一様分布。

[changes.py](changes.py) は感度解析に49,152分割を使用。primary はParacouを一次林に限定し再度５捕獲以上を要求。primary_no_min は５未満でも正なら残す。primary_harp はハープトラップ分を一次林側から１件引き、nets は全調査のうちParacouの *C. perspicillata* の下層を1,048に変更。modified はParacouの改変地、no_vismia は餌木付近の捕獲18件だけを除く。r1 は全て努力比１、gu_5_7 と gu_1 はGuaribasの網の寸法の別表記を使った感度。中間ファイルのフラグは消さず[ゼロ照合表](inputs/zeros.csv)を別に保持。

## 原資料

- [Simmons & Voss 1998](https://doi.org/10.5281/zenodo.4545052) の[本文](https://www.researchgate.net/publication/286726408_The_mammals_of_Paracou_French_Guiana_a_Neotropical_lowland_rainforest_fauna_Part_1_Bats)の各種 Field observations。該当ページは[焦点種](inputs/paracou.csv)と[比較対象の果実食種](inputs/fruit_more.csv)の page 列に収録。p.23の環境分類、pp.171–174の努力量を使用。一次林下層は乾燥・湿地・渓流沿い・倒木ギャップの合計18,625 net-metre-hours、上層は道路以外の倒木ギャップと湿地の合計772（2,722−1,950）。改変地は下6,332、上1,950。下層にハープトラップ各１が含まれる *C. perspicillata*、*R. pumilio* は一次林側の配分が読めず両端を試した。餌木周辺はp.112、誘引はpp.15, 197。網の高さと配置が完全にそろう比較はできない。
- [Pereira et al. 2010](https://academic.oup.com/cz/article/56/4/469/5559887) [本文](https://www.researchgate.net/publication/44926490_Vertical_stratification_of_bat_assemblages_in_flooded_and_unflooded_Amazonian_forests) p.471、Annex I pp.477–478 から[７種](inputs/amana.csv)。tf は非浸水林、var は白水浸水林、iga は黒水浸水林。high と low は水位、L と U は網の層。上３・下10枚、網面積は同じ。高水期の白水・黒水浸水林は上層未調査のため上下とも集計から除外。全て元DBの７種の捕獲数に一致。[Marques et al.の同地の調査](https://mamiraua.org.br/documentos/57a444e38703111c2870cbdbe3f0d857.pdf)の食性分類と森林別の結実量（pp.186–189）は状況証拠に限った。
- [Franco-Guayazan et al.](https://doi.org/10.31687/saremMN.26.33.01.09.e1131) Mocoa表１、pp.6, 10。下・上各648 net-hours。原著の昆虫食分類で全20分類群を確認。種未確定の２分類群と少数捕獲を含む集計は背景の記述に限定。通常の共存種の計算では二名式の種だけを使う。
- [Nunes 2013](https://repositorio.ufpb.br/jspui/bitstream/tede/4132/1/arquivototal.pdf) Guaribas SEMA3、pp.21–22、表２ p.32、p.41。下45,360、上38,880 m²h。17時〜５時に同時に開網した。
- [Salto Moratoの食性資料](https://doi.org/10.5061/dryad.m905qfvg5)と[捕獲資料](https://hdl.handle.net/1884/41807)。[抜粋](inputs/salto.csv)は BatVertical_resources_v4.zip の salto.csv の pooled ２行。３層の植物種別の種子出現回数を属内で合算した。上層側の指標は Ficus、Cecropia の和をこの２属と Piper、Solanum、Vismia の計で割ったもの。鉛直順位は中層を外した捕獲数を用いた。ZIPのSHA-256は `c8f58f9832eb6202e539e6cdcee87273366f199d36570c372566388aebd72808`。

## 環境と群集

[habitats.py](habitats.py) はAmanãの２林型で種×捕獲層のオッズ比が等しいという仮説を検定した。林型ごとの種別・層別合計と、両林型を通した翼指比の大きい種の上層合計を条件に全配置を列挙した。各林型で、種別合計から上層数を選ぶ２つの組合せ数の積を重みとし、両林型での積が観測以下の配置の確率を合算。種単独の林型差にはFisherの両側正確検定を使用した。林型別非独立性や季節差は残る。２森林での果実食群の平均差には種等重み、10万回の条件付き事後抽出を使った。群の拡張、季節別比較と誘引の注意のある種の除外は事後の点検。

[context.py](context.py) の母集団は８件を含む前回の162件。元の重みは食い違いを選ぶ前の各種対の比較可能森林数の逆数。各回で評価森林を履歴・学習から外した。モデルの損失、傾きの罰則、標準化は[前回](../models.py)と同じ。各指標は単独追加。森林等重みでは各森林内の行の損失を単純平均してから森林間で平均した。8件に関しては、同じ調査パネルで比較できる両種以外の種（調査ごとに各５捕獲以上、翼形質不問）の変化の中央値も併記した。調査の組、次に比較元の森林に等重みを置いた。

群集は焦点２種を除く全ての適格な二名式の種（１捕獲以上）の相対捕獲数を使用。Bray–Curtis非類似度、各焦点種と同じ採餌区分の相対捕獲割合の差を計算した。後者の絶対値を２種で平均したものが guild_change、大きい翼指比の種から小さい種を引いた符号付きの差が guild_balance。同じ採餌区分なら後者は０。採餌区分の未知種も分母に含む。未記録は捕獲数０として扱い、真の不在とはみなさない。評価地の捕獲構成を使うため事後の説明力の点検になる。

植生は既存の12 km景観16層（2019〜2023年）と[個別観測の集計表](inputs/footprints.csv)を使用した。後者は BatVertical_footprints_v1.zip の results/metrics.csv、ZIPのSHA-256は `5bafa0a044a72de271d1a52a9633111002f244bc3df88cfc44fcd5bdd9886093`。[GEDI L2A・L2B](https://gedidb.readthedocs.io/en/latest/user/tiledb_database.html)の2019年４月〜2025年６月の観測で、主解析は代表点５ km内の品質管理済み観測。heterogeneity は０〜30 mの６層の植物面積密度を観測ごとに規格化した層別分散の和の平方根、pgap はレーザー方向の空隙確率、gap は上下のピークに挟まれた落ち込みの相対的な深さ、low は０〜10 mの平均植物面積密度。結果の contrasts は評価側−履歴側。予測モデルで abs_ がつく項は各森林との絶対差を履歴森林間で平均したもの。網の位置、調査当時の植生やコウモリが通過できる空間の実測ではない。
