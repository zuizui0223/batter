# 同属種の上層利用と体サイズ補正

前版の翼指比差5%以内、JDFピーク周波数既知の4属10種7種対。上層割合の同順位1件（音響）を含め16比較で差を推定し、順序は残りの捕獲15比較で評価した。種の平均形質を使う探索解析で、独立した追試ではない。

## 結果

周波数が10%低い種の努力量補正済み上層割合は、体重調整前に2.50ポイント、調整後に2.53ポイント高いと推定された。体重の別資料で2.77、前腕長に置換すると2.87、単一体重資料で1.95、捕獲だけで2.59ポイント。1属ずつ外すと2.26〜3.82ポイント。4属しかなく、係数の符号の安定性から有意性や独立な因果効果は判断できない。

大型種と低周波種が異なるのは Artibeus concolor を含む2種対だけで3比較とも小型かつ低周波の同種が上。残り5種対は両規則が同じで8/12一致。Artibeus 除外時は説明変数の重み付き余弦が0.883に上がり、係数の分離が難しい。

## 予測検証

同じ16比較の上層割合差を予測し、絶対誤差を森林内、種対内、属内、全属の順に等重みで集計した。単位はパーセントポイント。ゼロ予測は両種の上層割合が等しいと仮定する。

| 学習から除外 | ゼロ予測 | 体重 | 周波数 | 体重＋周波数 |
|---|---:|---:|---:|---:|
| 対象属 | 13.21 | 15.49 | 13.91 | 11.33 |
| 対象属と対象森林 | 13.21 | 13.73 | 14.28 | 18.02 |

後者でも併用モデルの方向一致は11/15。ただし Paracou で A. concolor の A. jamaicensis に対する優位を実測24.9ポイントに対して69.0ポイントと過大推定した。学習種対が少なく森林をまたぐ分離幅の予測は不安定。これらの分割は同じデータからの内部評価で、形質選択は評価データの影響を受けている。

## 再現

Python 3.11以上、NumPy、pandas。展開後にこのディレクトリで python verify.py を実行。凍結DBと前版の比較表に依存する。種別体重は functional_analysis_mass_g を優先し、欠測の A. jamaicensis のみ conenna_body.mass を採用。代替は mass_Mass.g と同じ補完。種対の向きは翼指比の大きい種から小さい種を引き、応答は上層割合の差、説明変数は体重の対数差と周波数の対数差の符号反転。種対の向きを逆転しても整合するよう切片をゼロとした。森林平均を種対ごとに平均し、属内種対数の逆数で重み付けした最小二乗法。翼指比は対象選択に使用し、残差としての翼指比差や系統樹はモデルに含めていない。

results/models.csv のR²は原点基準の標本内適合度。folds.csv は森林平均後の種対を予測する補助解析であり、比較ごとの予測は predictions.csv と panel_scores.csv を使う。zero の方向一致は評価対象外。実測値が同じ比較も絶対誤差には含む。

## Manuscript text

Across seven congeneric pairs with similar wing digit ratios, a 10% lower peak frequency was associated with a 2.53 percentage point higher upper-stratum share at equal mass. Only two pairs, both involving Artibeus concolor, separated the predictions of larger size and lower frequency. When both the focal genus and forest were withheld, the joint model correctly ordered 11 of 15 non-tied comparisons but predicted the magnitude of separation less accurately than a zero-difference baseline.
