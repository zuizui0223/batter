# 再現手順

PR #104 のリポジトリでこのディレクトリを作業場所とする。Python 3、NumPy、pandas、SciPy、Matplotlib、rasterio、PyMuPDF、Biopythonを使う。原入力の著者・測定単位・利用条件はリンク先の各公開資料に従う。解析計画は [DESIGN_JA.md](DESIGN_JA.md)、結果は [RESULTS_JA.md](RESULTS_JA.md)。

## 保存した数値からの再計算

```text
python -B field/extract_pairs.py
python -B field/compare_field_axes.py
python -B predict.py
python -B projection_scores.py
python -B global_sensitivity.py
python -B map_scenarios.py PATH/TO/phylacine_release.zip
python -B figure.py
python -B verify.py
```

- 森林の原表を出典とともに保存した。森林は外部検証の単位で、同じ森林の複数の環境は同じ森林として保留する。[追加計数](field/paired_counts.csv)
- 主検定は実測の翼・同じ第3倍音の声の共通名簿。補助の翼単独は利用できる名簿全体で再推定するため、同じBM基準を使っても標本が異なる。「声」はパルス持続時間、ピーク周波数、平均開始−平均終了周波数による掃引幅。主検定の観測は捕獲、形質の録音状況は放逐後の測定。対象森林と両属を学習から外し、森林内の対比を固定効果と系統効果の両方について中心化する。[予測と応答](predict.py)
- 水平基準と立体予測の採点には、同じ2種の種別合計と上下合計を条件としたFisherの非心超幾何分布を使用。予測された種間対数オッズ差を指数変換したものが非心パラメータ。周辺和から種別の上層件数が一意に決まる表は識別に寄与しない。種ごとの全森林出現や全捕獲の尤度を予測する検定ではない。[採点法](projection_scores.py)
- 地図はリポジトリに既存のWorldClim気候格子・アマゾン常緑樹林の比較地域、PHYLACINE分布域から作る。水平の学習は固定された既存関数を使用。上下は各シナリオ内で一定の配分。地図上の3対は未知森林で実測がある対の一部で、学習＋検証が全て独立な3種対の連続高度地図ではない。[地図各バンドの説明](layer_overlap.csv)

## 一次資料から形質を再抽出する場合

```text
python -B prepare_traits.py PATH/TO/Bobrowiec.pdf PATH/TO/Yoh.pdf
python -B global_sensitivity.py --source PATH/TO/Conenna_original_not_imputed.csv --work PATH/TO/PHYLACINE_DIRECTORY
python -B diet_check.py PATH/TO/Bravo2012.pdf
```

Bobrowiecの翼表S2の本文でアスタリスクは体重による推定を表す。除いた7種の形質を補完していない。Yohらの表1でHME=3の25行のうち、2種がまとめられた1行を除く24種を抽出し、翼の実測と正確な種名で一致する18種を使った。別々の報告や異なる倍音を混ぜて焦点対のピークを比較していない。補助の世界形質表では原研究ごとの測定文脈が異なり、絶対体重は同じPHYLACINE表から取得した。[翼](https://ppbio.inpa.gov.br/sites/default/files/Tese_Paulo_Estefano_Bobrowiec_2021.pdf#page=141)・[声](https://kar.kent.ac.uk/81873/1/s13364-020-00503-0.pdf)・[全球形質](https://doi.org/10.5061/dryad.tmpg4f4xm)・[食性](https://faculty.lsu.edu/kharms/files/bravo_etal_2012.pdf)

PHYLACINE 1.2.1の公式配布ZIPを `phylacine_release.zip` として用いる。生物名を剪定する前の姉妹条件は既存の159対の抽出に従う。学習種の分岐年代ファイルは既存の `sister_species_layers/dated_layers.py` の `extract(work, species, output)` を、`regional_wings.csv` の全種と `regional_node_ages.npz` の出力先を引数にして再生成できる。`global_sensitivity.py --source ... --work ...` は二つ目の名簿用の同等のファイルも生成する。20樹で各樹の冠年齢を単位に相関化したBM共分散を固定した。[元の樹と分布図](https://doi.org/10.1002/ecy.2443)

遺伝・夜内時刻の原入力、全球形質の別の進化検定のソースと再現方法は別表に記す。V97・V98は固定されたコミットの一次報告を用い、主要な割合と予測誤差の増減を再計算した。[接触域と時刻](genetics/RESULTS_JA.md)・[全球の形質と同位体](macro_traits/RESULTS_JA.md)・[V97・V98](V97_V98_JA.md)
