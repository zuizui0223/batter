# 入力の来歴・重複確認・再計算

## 野外記録と翼

- 既存の7森林は、同じ森林・種・方法の原計数を保持した名簿から捕獲のみを採用した。Paracouは統合表に一度だけ含まれる。Guacharacalの13種は下1,246、上890 net-hoursで別途追加した。元データの著者が野外採集と形態測定を行い、本研究は異なる森林での同一予測・系統帰無・地図の適用範囲を評価した。[既存の捕獲表](../global_strategy_layers/field_match.csv)・[研究別の採集位置と努力](../../multicontinent_observed_strata/SOURCES_JA.md)・[コロンビア原著](https://doi.org/10.14709/BarbJ.12.1.2019.11)・[ギアナ地域の原資料と調査地重複](../guianas_layer_forecast/README.md)
- Dzibilchaltúnはメキシコの新しい調査地。Pech-CancheらTable 1の17種を全行転記した。地上網119、地上8 mの網32、ハープトラップ56の小計を照合し、比較には同サイズの網・各層努力72の2列を用いた。表の空欄を0にしたのは、その行が調査された各方法の完備した捕獲表で、全列の小計も一致するため。未調査の森林へのゼロ補充は行っていない。[原著](https://www.revista.ib.unam.mx/index.php/bio/article/view/683)・[Table 1](https://www.scielo.org.mx/pdf/rmbiodiv/v82n3/v82n3a16.pdf#page=4)・[転記表](mexico_table1.csv)
- 全球翼値はCraneらの資料をもとに既に標準化された物理計測種平均。地域値にはDuyaの実測8種、Guacharacalの7種、および追加取得したBobrowiecのTable S2（印刷頁141–142）を用いた。原表48種からアスタリスク付き推定7種を除外した。複数地域値がある種ではフィリピン、コロンビア、アマゾンの固定順を使用。複数の翼資料が同じ原測定を引用しうるため、種平均の別資料を独立個体の反復とは扱わない。食性・系統・分布図はPHYLACINE。種名は同じ綴りのみで照合し、旧種概念の集団差が残る。種平均の不確実性は資料優先順の感度で調べ、個体レベルの翼計測誤差はモデル化していない。[全球翼資料](https://doi.org/10.5281/zenodo.4309199)・[既存の翼値の来歴](../../outputs/wing_guild_lineage/wing_guild_lineage.py)・[Duya](https://doi.org/10.3161/15081109ACC2017.19.2.007)・[Bobrowiec Table S2](https://ppbio.inpa.gov.br/sites/default/files/Tese_Paulo_Estefano_Bobrowiec_2021.pdf#page=141)・[アマゾン翼測定の原研究](https://doi.org/10.1139/cjz-2013-0127)・[PHYLACINE](https://doi.org/10.1002/ecy.2443)
- Iwokramaは過去の外部評価に使用済みで、森林名と集計範囲が同じ。種別×層の整数分母は一意に復元できない。既存の可能解から、最小の総捕獲数が基準を満たし、2種の補正済み割合区間が分離する場合に限り符号を採点した。[復元した分母](../guianas_layer_forecast/iwokrama_denominators.csv)
- 追加の2森林は主解析の9森林およびIwokramaと地理的に別。Pedras GrandesはCarvalhoらのTable IIで、下173、中153、上159、上下の努力比26,460/26,910。下層は2005–07年、上層は2009–10年に調査され、高さと調査年は交絡する。Paranapiacabaは原著Table 2で下64、中30、上23、全層各6,300 m² h。2017–18年に同じ5調査地点で設置。3層の原表を保存し両端だけを採点した。どちらも同じ個体の反復を識別できない。[Pedras Grandes原著](https://new.scielo.br/j/zool/a/SYLY4GY9pzQZWsNCVgZ34cS/?ilang=en&lang=en)・[Paranapiacaba原著](https://ojs.brazilianjournals.com.br/ojs/index.php/BJAER/article/download/22981/18463/59237#page=9)・[両表](southern_tables.csv)
- Salto Moratoの2013–14年の研究は2報で同じ採集キャンペーン。原著Table 1は種別の総捕獲・再捕獲、2026年論文の公開名簿は種×層の出現、定量行列は糞中の種子との相互作用。新たに回収したCarvalho学位論文の第1章表1で、全25種の下473・中437・上290捕獲を確定した。第3章表3では同じ層と調査年の月別結実強度を復元できた。[学位論文](https://hdl.handle.net/1884/41807)・[追加森林を使った検証](resource_reversal/RESULTS_JA.md)。マレーシアのPounsinらでも複数層にまたがる種の累計を各層へ配分できなかった。Francisのマレーシア調査とHenryらの西アフリカ調査は候補として残り、この時点で種別の層計数・努力を一緒に採用できる原表を取得できていない。資料探索は系統的レビュー全件の網羅を主張しない。[Salto Morato原著Table 1](https://mn.sarem.org.ar/wp-content/uploads/SAREM-SBMz_MastNeotrop_27-1_07_Carvalho.pdf#page=4)・[同じ調査の資源分析](https://doi.org/10.1002/oik.11609)・[公開データ](https://doi.org/10.5061/dryad.m905qfvg5)・[マレーシアの補足表](https://pmc.ncbi.nlm.nih.gov/articles/PMC5893236/)・[Francis](https://www.cambridge.org/core/journals/journal-of-tropical-ecology/article/abs/vertical-stratification-of-fruit-bats-pteropodidae-in-lowland-dipterocarp-rainforest-in-malaysia/675AE5B69389DB7E51C9750BFAD67252)・[Henryら](https://doi.org/10.1017/S0266467404006145)

## 系統と地図

食性の主条件はPHYLACINEのDiet.Plant=100、補助条件のコード50はDiet.Plant>50。系統共分散は20本の年代樹で共通祖先までの時間を用い、樹ごとの最大分岐年代で規格化して平均。種ごとの共有成分に1.5倍の共分散、種×森林に分散0.5、記録誤差に4/(min(n,30)+1)を置いた。名簿と共分散を固定して片側検定。地域外予測には森林切片分散1、全体切片分散9、各傾きの分散0.25を加えた。単純なARの符号検定と、BM＋形質モデルによる保留予測は異なる問いである。

樹冠高はETH 2020衛星製品の数値タイル。各森林の代表座標周辺で625点、欠測を維持し約1 km区画へ集約。Paranapiacabaは論文記載の保護区座標範囲の中点。Pedras Grandesは面積約7 haなので衛星値は周囲の土地利用も含む。気候（気温、log(1+降水量)）と分布域は既存の等面積格子を使用。種ごとに分布域の外周から10格子までの陸域で、クラス等重みの二次ロジスティック回帰を推定。5分割の空間ブロックでテスト地点の隣接格子も学習から外し、正負両方を含む分割だけで水平成分を検証した。この試験は専門家分布域との整合性を測る。実際の出現を独立な現地観測で点検する作業は残る。地図は地域予測時の森林切片を0に設定し、上層配分はロジット予測の中央値。予測区間は新しい森林・種×森林変動を含み、水平成分の不確実性は含まない。[ETHの数値サービス](https://www.arcgis.com/home/item.html?id=2a3dfb00c2c6425f85bd70da420d58eb)・[数値タイルの識別子](canopy_sources.json)・[水平予測の既存実装](../height_sdm/model.py)

## 再計算

このフォルダに保存した名簿、樹、気候分布マスクと樹冠高を使い、リポジトリを取得してこのフォルダで次を実行する。Python 3、NumPy、pandas、SciPy、rasterio、pyproj、netCDF4、threadpoolctl、matplotlib等のリポジトリ依存を使用。

```text
python analysis.py
python diagnostics.py
python southern_holdout.py
python layer_map.py
python figure.py
python check_results.py
```

入力から組み直す場合は `python assemble.py WORK PDF_DIR`。WORKにはPHYLACINE原版の `phylacine_release.zip` と既存の `optimal_wing/primary_LSA_physical.csv`、PDF_DIRには上記原著PDFを `batter_dzibi_source.pdf`、`batter_bobrowiec_thesis.pdf` として置く。PDFと系統樹のハッシュを照合する。衛星値を再取得する場合は `python canopy.py` と `python canopy.py --external` を実行する（requests、lercが必要）。最新のサービスによる差分は保存済みタイルハッシュと比較できる。生物学的な独立反復とは別に、検算では観測順位を原計数から、主条件で両種・森林を外した予測を別形式の一般化最小二乗推定から再現し、保存したNetCDFを再読して上下和と地理的な欠測を確認した。
