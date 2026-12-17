# Wing digit proportions predict vertical capture patterns across bat genera

[Revision 7 PDF](BatVertical_Letter_v7.pdf) · [Editable manuscript](BatVertical_Letter_v7.docx)

## 追加解析の再現

リポジトリ直下で Python 3.12 の環境を使う。

```bash
python -m pip install -r manuscripts/bat_vertical_letter/v7/requirements.txt
python manuscripts/bat_vertical_letter/v7/replay.py
```

既存のv13凍結入力のハッシュを照合し、一時ディレクトリで再計算する。expected の4表と数値を比較し、差が許容誤差を超えると停止する。原稿と図は固定版。再実行の対象はS12とS13の追加解析。既存の本文全解析と図の再生成は含まない。

## 結果の範囲

- [S12・表S6](expected/paired.csv)　11森林73記録。未知の森林と対象属を除外した予測で、指長比を加えると上層捕獲の対数オッズの平均二乗誤差が14.7%減少。食性10区分では19.3%減少したが、10区分を用いたモデル自体の誤差は大きい。[食性別](expected/detail.csv)
- [S13・表S7](expected/matched.csv)　帯域幅を利用できる8森林33記録で比較。ピーク周波数を含むモデルに帯域幅を加えた総誤差の改善は4.96%、調査内成分は0.13%。両音響形質を同時に加えると総誤差は3.32%増加。[感度解析](expected/scores.csv)
- 区間は予測を固定した森林単位の再抽出。既知の記録を用いた探索であり、飛行高度や競争の直接測定は含まない。全ブランチ統合メモの未照合の相関係数は採用していない。bw/audit.py の順位集計は対象数の診断に限る。

## 入力と読み方

sound 内の観測表、系統共分散、照合用予測と種対表は第5稿の解析に由来する。観測表には記録ごとの出典を収録した。[モデルの詳細](sound/README.md)。帯域幅はv13のSQLiteのtrait_source_valuesからBandを抽出した。matched.csv のpanelは調査の全対象属、genusは焦点属を除外し、いずれも当該森林を除外。noB、noPF、noS、noBothはそれぞれ帯域幅、ピーク周波数、指長比、両音響形質を除いたモデル。gain は誤差の減少率。
