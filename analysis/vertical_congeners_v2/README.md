# 翼指比の近い同属種と鉛直利用

前版の系統対応済み標本から、疑義のある翼指計測を除き、LD3/LD5 の大きい方が小さい方の1.05倍以内にある10種対を抽出した。8森林23比較で、各種5記録以上。上層割合は上層数を上層数と努力量補正済み下層数の合計で割ったもの。飛行高度そのものやニッチ全体の重なりは測っていない。

## 結果

- JDFのピーク周波数が両種にある4属7種対では、同順位1件を除く15件中11件で低周波種の上層割合が高い。全15件は捕獲比較。翼指比の大きい種を上とする規則は同じ15件中5件。一致率は森林、種対、属を順に等重み化すると75.8%と49.2%。低周波側の一致率を属内置換で評価すると両側 p=0.167。両規則の差自体の検定ではない。
- 同順位も含めた低周波種の平均優位は6.79ポイント（両側 p=0.139）。Artibeus を除くと2.43ポイントで、一致率の差も67.8%対65.6%に縮む。両規則が逆を予測した12件は Artibeus と Carollia のみで、低周波側が9件一致した。10記録以上に絞ると全体の一致は8/10。既に参照済みの別森林 Iwokrama と Pakitza では4/4だが同じ3種対を再利用した。
- 周波数の対数差の絶対値と上層割合の絶対差の属平均間の順位相関は4属で−0.40（両側 p=0.75）。分離幅が広がる証拠は乏しい。帯域幅と持続時間は各2種対しかなく、狭帯域側1/3、長時間側2/3。
- 餌10区分が揃う7種対中6種対で全区分の割合が同じ。唯一異なる Phyllostomus discolor と P. hastatus は前者の上層割合が Madre Selva で20.9ポイント高く、Paracou で19.3ポイント低かった。食性の違いの一般的な効果は識別困難。食性同値かつ周波数既知の5種対では低周波側が9/12で一致。種ごとの粗い区分は現地での餌種や採餌高度の違いを捉えない。

## 再現と解釈

Python 3.11以上とNumPy、pandas、SciPyを使用。展開してこのフォルダで python verify.py を実行すると、同梱の前版2表と凍結DBから6表を一時ディレクトリに再生成して照合する。リポジトリではv13の同一DBを使用する。

results/summary.csv の primary が主集計。mixedPF のみ Myotis riparius を functional で補った感度解析。plant の方向は植物由来4区分の合計、距離は餌10区分の全変動距離。pair_traits.csv の diff は翼指比の大きい種から小さい種を引いた形質差で、周波数と帯域幅は予測方向に合わせて符号反転。pf_rows.csv の advantage は低周波種から高周波種を引いた上層割合差。pf_checks.csv は事後の追加解析で、gap_ge_10pp は応答による選択のため記述用。

方向は上層割合と対象形質の同値を除外した。各属内で種の形質ラベルを全通り並べ替え、同一種には全森林で同じ値を割り当てた。分離幅は同順位を含めて絶対差を平均し、属間で距離を並べ替えた。検定は3属以上に限定。属の交換可能性を仮定する探索解析で、多重性補正なし。森林間の反転、測定条件、体サイズなどを統制した因果効果や系統樹に基づく独立効果は未検証。

## Manuscript wording

Among seven congeneric pairs differing by at most 5% in wing digit ratio, the lower-frequency species had a greater effort-adjusted upper-stratum capture share in 11 of 15 non-tied comparisons. Concordance was 75.8% after balancing forests, pairs and genera (two-sided within-genus permutation P = 0.167). Peak frequency was a candidate predictor of relative ordering, with little evidence that larger frequency differences accompanied greater vertical separation. Broad dietary profiles were identical in six of seven pairs with dietary data.
