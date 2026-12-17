# 第5稿補足案　音響と餌組成を考慮した翼指比の予測力

本解析はBatVertical_Analysis_v5.zip の v5 にある観測、系統共分散、照合用予測、種対表を使用した事後解析。主解析と同じ資料であり、独立検証ではない。Python 3、numpy、scipy、pandas で python run.py の後に python detail.py を実行。入力4ファイル同梱。第5稿の予測73行、指長比モデルの種対差211行、果実食種の調査内誤差を照合する。

## 推定対象
各調査の森林と同調査の全対象属を訓練から外した。訓練内の種で標準化し、第5稿の系統リッジと同じ重みを用いた。上層U、下層L、上下の努力比rから ln[(U+0.5)/(L+0.5)/r] を予測。誤差は調査内、森林内、森林間の順に平均。gain は100×(1−追加後MSE/追加前MSE)。プラスが改善。minLOO と maxLOO は評価森林のみを順に外した範囲で信頼区間ではない。

## 結果の読み方
- summary.csv は subset=all、scheme=panel、lambda_=1 が主比較。mse は種ごとの総誤差、mean は調査平均の二乗誤差、centered は調査平均との差のMSE、contrast は符号付き種対差のMSE、mae は観測努力下の捕獲割合の平均絶対誤差（ポイント）。genus は当該属と森林を除外。pred.csv の m番号はピーク周波数1、植物食割合2、指長比4の合計。末尾は罰則。全て前腕長、翼のアスペクト比、系統を含む。clean は未確認ゼロを除外、noMol はMolossus除外、ten は10捕獲以上。
- detail.csv の replace_plant は植物食割合を餌10区分の比率の平方根ベクトルに置換。訓練種で中心化し分散の合計を1とした。add_details は食性なしにこのベクトルを追加。PF_details、S_details は詳細な食性を含むモデルでピーク周波数または指長比を最後に追加した結果。2種類の食性表現間で改善率の分母が異なる。餌内訳の導入自体は総MSEを5.16%増やした。
- fruit_center は第5稿の果実食種の調査内成分。82比較を構成した45記録、8分類群、11調査、9森林。n種の全種対差のMSEに (n−1)/(2n) を掛け、調査内で中心化した誤差を復元。fruit は直接の種対差。種対は種を共有する。属の除外範囲を変えると第5稿で指長比の改善は0.6%に低下した。餌構成に対する頑健性と、訓練属の選び方に対する頑健性を区別する。
- 音響は種平均のピーク周波数だけ。録音による活動量、音声の帯域・長さ、飛行高度、現地の採餌資源や競争を測定していない。

## Proposed supplementary results

With the test forest and all genera represented in its panel withheld, adding log peak frequency to a model containing digit ratio, plant fraction, forearm length, aspect ratio and phylogeny increased mean squared error by 3.7%. Adding the digit ratio reduced error by 14.7% with frequency included and by 16.3% without it. When ten dietary fractions replaced plant fraction, adding the digit ratio reduced error by 19.3%, although the full model with detailed diet performed worse than the full model with plant fraction alone. The corresponding gain from frequency was small (1.5%). Among fruit eaters, the reduction in within-panel error from adding digit ratio was similar under both dietary specifications (13.6% and 13.5%). These results depend on the genera withheld. Across all diets, adding digit ratio did not improve prediction of signed within-panel differences.
