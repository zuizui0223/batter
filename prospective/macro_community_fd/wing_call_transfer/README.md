# 翼・反響定位音と森林の鉛直構造の全球種間比較

[日本語の主原稿](functional_layer_manuscript/MANUSCRIPT_JA.md)・[その英語版](functional_layer_manuscript/acoustic_resource_validation/MANUSCRIPT_EN.md)。全球の戦略、翼と声の予測、姉妹種の二層SDMを一つの議論にまとめた。13景観89種の全種対による[最終主検定と図](functional_layer_manuscript/niche_complementarity/RESULTS_JA.md)、[同一戦略内の層差](functional_layer_manuscript/global_strategy_layers/RESULTS_JA.md)、[統合の記録](MACRO_FINDINGS_AND_PAPER_JA.md)を参照。

[ギアナ2森林での外部予測](functional_layer_manuscript/guianas_layer_forecast/RESULTS_JA.md)では、ブラジルの姉妹種で予測した上層捕獲差を独立資料で評価した。常緑広葉樹と樹冠高を用いた[二層地図](functional_layer_manuscript/guianas_layer_forecast/paired_forest_layers.tif)と、調査森林で同日採集された[両種の遺伝標本](functional_layer_manuscript/guianas_layer_forecast/shared_voucher_dates.csv)を収録した。

[英文原稿・進化比較と採餌予測](functional_layer_manuscript/acoustic_resource_validation/MANUSCRIPT_EN.md)と[日本語原稿](functional_layer_manuscript/MANUSCRIPT_JA.md)を更新した。13景観89種の鉛直ニッチをBM・OUで比較し、イタリアの独立林では区画別の餌情報を使った予測を検証した。洞窟群集、斜面移動、姉妹種の差を、異なる証拠として位置づけた。

前段の4大陸12景観の統合では、翼・声・内耳・採餌法・食性を未知の森林・種で評価した。[資料と再計算](functional_layer_manuscript/README.md)には、内耳と体重の照合、採餌バズの塔別感度も収録した。

同じ7種で別森林への鉛直予測を検証し、近縁2種の平面分布に高さを加えた重複を計算した。林冠まで調べた森林では種間差の誤差が縮まり、亜林冠までの森林では増えた。[森林間の検証、二層SDMの重なりと種分化への接続](integrated_layer_transfer/RESULTS_JA.md)

3大陸の73種で林冠・下層の利用を進化形質としてBMとOUで比較した。アマゾンの姉妹種1対では2景観で高さの差が再現した。[鉛直ニッチの進化、外部検証と姉妹種の二層SDM](sister_species_layers/RESULTS_JA.md)

[北米都市林の512夜・3高度配置と、豪州・南アフリカの採餌空間への外部予測](foraging_transfer/RESULTS_JA.md)で、観察された種間の層利用差が年をまたいで続くか、別大陸の翼・声・食性モデルが系統と体重の予測を改善するかを検証した。

[スイス・ベラルーシの高さと林冠開放、コロンビアの果実・花蜜食の外部予測](structure_height_transfer/RESULTS_JA.md)では、アマゾンで学習した高さ利用、スイスで学習したギャップ利用、熱帯5景観の食性比較を検証した。

[ブラジル・ドイツで高さをそろえた森林内3層の大陸外予測](multicontinent_strata_profiles/RESULTS_JA.md)には、アマナ原表の単種全22行と学名の再照合を反映した。4大陸の二層比較の更新値も収録した。

[4大陸の種別観測を使った鉛直ニッチの大陸外予測](multicontinent_observed_strata/RESULTS_JA.md)に、体重・系統を基準とした翼・声・食性の比較と、フィリピン・ブラジル4森林で層別の観測努力を補正した二層予測を収録した。

地域と科を外した採餌区分の予測、系統帰無との比較、欧州・北米の鉛直構造応答への転移を[適応仮説の論文草稿](outputs/global_trait_structure/MANUSCRIPT_JA.md)にまとめた。[再計算手順](outputs/global_trait_structure/README.md)から種別結果と全感度検証を確認できる。

世界6地域・17属の延べ127種対について、対象の属と地域を学習から除外し、同属種間の森林構造差を予測した。正則化係数1で翼と声を基準モデルに加えると、地域を等重みにした平均二乗誤差は分布域内の樹冠高で12.80%減り、植生の下半分への配分で1.15%減った。樹冠高の改善は6地域中5地域で、北米は9.18%悪化した。正則化係数0.1、1、10で樹冠高の改善は10.38～12.80%、下半分への配分は−1.04～+1.38%。属だけを外した同型モデルの樹冠高の改善は係数1で5.51%。声の追加効果は対象と検証方法に依存した。応答は分布図上の森林構造で、森林内の個体の飛翔高度や採餌利益は測定していない。

別の全球比較で、食性を無脊椎動物食にそろえ、比較可能な2科109種で体重と科を調整すると、空中採餌種の翼の縦横比は6.97%、翼面荷重は12.72%高かった。系統情報がある116種（空中108種）に限り、固定した系統共分散を全面的に適用すると、体重調整後の差はそれぞれ+2.54%と−3.28%で、両95%区間はゼロを含んだ。採餌戦略の反復進化や最適性を示す結果としては扱えない。

## 再計算

このディレクトリから Python（NumPy、pandas、SciPy）で順に実行する。種単位の結合表とV55Bの予測表・共分散行列を同梱した。

```sh
python outputs/macro_vertical_pairs/analyze.py
python outputs/macro_foraging_wings/robustness.py
python outputs/macro_foraging_wings/transfer_phylogeny.py
```

翼の種表と最初の効果量表を結合前から作り直す場合は、COMBINE v4の報告形質表（figshare file 27703263）を work/combine_reported_v4.csv に、batterの物理翼表（Actions artifact 15069663941）を work/optimal_wing/primary_LSA_physical.csv に配置して outputs/macro_foraging_wings/analyze.py を実行する。このスクリプトが原表のSHA256を照合する。森林側の入力は batter Actions run 46547549643 の macro-fd-v55b-regional-exposure に由来する。

森林予測の各行は属・地域ごとの種対誤差の平均。属を地域内で等重みにしてから地域を等重みにし、モデル間の平均誤差の比から改善率を計算する。地域・属除外時の各モデルの結果は outputs/macro_foraging_wings/double_holdout_errors.csv、系統相関の強さを変えた翼の推定値は同じフォルダの phylo_wing.csv に収録した。
