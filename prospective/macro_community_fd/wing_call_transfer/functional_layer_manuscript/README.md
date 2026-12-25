# コウモリの機能形質と森林の鉛直配分

[日本語の主原稿](MANUSCRIPT_JA.md)と[同じ論文の英文](acoustic_resource_validation/MANUSCRIPT_EN.md)。[最終主検定](niche_complementarity/RESULTS_JA.md)は水平ニッチの重複と鉛直分離の関係を13景観89種で評価した。[全球戦略と層利用の比較](global_strategy_layers/RESULTS_JA.md)と[系統・資源の結果](acoustic_resource_validation/README.md)は同じ原稿の補助解析である。

[論文原稿](MANUSCRIPT_JA.md) ／ [検証設計と追加検証の履歴](DESIGN_JA.md) ／ [森林別の図](validation.png)

[ギアナ2森林での外部検証](guianas_layer_forecast/RESULTS_JA.md)に、ブラジル3森林からの姉妹種・群集予測、常緑広葉樹・樹冠高を用いた二層地図、同所の遺伝標本の照合を収録した。

[メートル単位の立体SDM](height_sdm/RESULTS_JA.md)では、欧州・南米の16種について、高さを切り替えられる[地図](height_sdm/height_sdm.html)と[緯度・経度・地上高のNetCDF](height_sdm/forest_height_sdm.nc)を公開した。

## 同封の入力から再計算する

このディレクトリで次の順に実行する。必要なPythonパッケージはNumPy、pandas、SciPy、Matplotlib。系統共分散、入力表、上流の集計済み録音表はこのブランチにある。

```sh
python -B forest_validation.py
python -B forest_validation.py --mass-sensitivity
python -B field_checks.py
python -B shared_pair.py
python -B threshold_check.py
python -B figure.py
```

[入力](field.csv)には上・下層の観察値、上／下の努力比、調査法を収録した。音響の単位は原研究の検出分・パス・シーケンスなどが異なる。捕獲と音響は同じ地域でも学習を分けた。Greensboroは屋上を除く2地点、Nouraguesは同定と位置を照合した2塔の比較用時刻。上下の名目努力比は1だが、録音機ごとの実稼働秒数や周波数に依存する検出距離は補正できない。全132種を含む野外表は学習適格種だけの名簿ではない。[形質表](traits.csv)はこの132種に着想の2種を加えたもの。[学習・評価に使用可能な種数](coverage.csv)には欠測、形質の変異不足、学習森林数の制約も含む。

[森林別結果](scores.csv)の主指標は基準モデルの誤差から当該形質追加モデルの誤差を引いた `gap_gain`。100倍すると百分率ポイントになる。`zero_gap_mae` はすべての種を同じ高さとした誤差、`logloss_gain` は種別観測割合の対数損失の減少量。評価対象 `activity` は録音なら活動、捕獲なら網に入った個体の上下配分。`buzz` は原録音で採餌バズが記録された通過の上下配分で、活動データで学習したモデルを固定して採点する。[種別予測](predictions.csv)から第三の計算で全森林の誤差を再構成して照合する。`source=core` は順に保留して評価。`source=external` は全モデルの学習から除外。稼働情報・層の定義・資料や種の共有は[原稿](MANUSCRIPT_JA.md)を参照。

`field_checks.py` はCatuabaの名目網努力比2通りと、Nouraguesの種・塔・夜別の通過あたりの採餌バズを計算する。両層で一定数の通過がある組だけに限定。各塔の上層比率から下層比率を引き、同一種・夜内は上下通過数をU、Lとして UL/(U+L) に比例して重みづけし、その後は種、夜の順に等重みとする。ゼロ通過の層には率を代入しない。塔別、夜別、1夜除外、[音源の位置注釈を変えた場合](feeding_location_sensitivity.csv)の値を保存する。`shared_pair.py` は探索的に気づいた南米の同じ2種を2森林同時に保留した検査。`threshold_check.py` は記録閾値5と10の評価名簿の共通部分を用いる。

## 種別入力の来歴

2026年12月2日に元の内耳資料・形質表の抽出から全解析を再実行し、このディレクトリのCSV 16表と図のハッシュが一致した。別の場所で系統樹から作り直した124種の名前と共分散行列は全要素が一致した。種別予測1,494行から244通りの森林別比較の誤差を再構成した。各行は解析設定を含み、独立な種や森林の追加数を表さない。

既存の公開ファイルを再取得して種別入力を作る場合は、[野外層別調査と系統](../multicontinent_observed_strata/SOURCES_JA.md)、[形質・環境資料の抽出](../resource_climate_layers/prepare.py)、[外部捕獲](../integrated_layer_transfer/RESULTS_JA.md)、[録音ファイルと設置位置の確認](../foraging_transfer/lagged_activity/RESULTS_JA.md)を参照。調査名・元表にない種・調査法の組み合わせをゼロとして補っていない。

今回追加した内耳形態はDaviesらの補遺Table S2の種名、基底膜長（mm）、蝸牛回転数。レビューに引用された測定値と当該研究が測定した値が混在するため、各測定の出典欄をそのまま保存した。数値範囲のみの回転数は欠測とし、種名の完全一致で照合した。基底膜長と蝸牛回転数は受聴器官の形態で、可聴域の測定値とは異なる。[DOI](https://doi.org/10.1186/1742-9994-10-2)・[補遺の原ファイル](https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2F1742-9994-10-2/MediaObjects/12983_2012_219_MOESM1_ESM.doc)・[採用行の来歴](hearing_sources.csv)

上流抽出にはpython-docx、rasterio、Biopythonも使う。既存の作業用データをまとめたディレクトリを下記の WORK として指定。内耳の元ファイルを WORK/functional_layer_sources/hearing.doc に保存し、Wordの「名前を付けて保存」で同じ場所に hearing.docx として保存する。元のDOCのSHA256、表番号・行数を抽出時に検査する。系統樹は配布元の完全樹1,000本から一定間隔の20本を選び、平均BM相関を得る。入力から再作成する場合のコマンドは次の通り。

```sh
python -B prepare_inputs.py WORK
python -B ../multicontinent_observed_strata/make_phylogeny.py WORK/phylacine_release.zip .
```

体重はCOMBINE側の値とPHYLACINE側の値、後者の測定・推定フラグ、比、採用値を全候補種について保存した。2倍以上違う種を保留し、独立資料との照合ができた *P. macrotis* は5.4 gを採用した。元表と4種除外の感度を全森林で残す。系統＋体重＋翼に声を加える主比較の平均誤差減少幅は体重の3通りで変わらなかった。内耳の2種比較は体重に強く依存した。[体重照合表](mass_audit.csv)・[2種の予測](shared_pair.csv)・[感度の全表](mass_sensitivity.csv)
