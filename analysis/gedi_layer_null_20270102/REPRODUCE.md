# 競争・形質配列と2層SDMの再現
このディレクトリから bash run_all.sh で両方を再計算する。Python 3.12、numpy 2.3.5、pandas 2.2.3、scipy 1.17.0、matplotlib 3.10.8 で検証した。入力の完全性、種対数、順位変化数、保留森林のFD方向・逆転数をvalidate.pyで照合。個別のREADMEは元の解析時点の記録で、GitHub版のパスと実行順序はこのファイルおよびrun_all.shを優先する。
## 入力と由来
#199の../paired_vertical_20270101/current.csvとgeo/null_profiles.csvを直接再利用。inputsのtraitsはdatabase/tablesの既存形質表から93種の採餌ギルドと食性を抽出。sharedは異名対応済みの共有系統履歴。diet_matrixはBatPair_Competitionで集約した植物科と節足動物目の餌構成。environmentは同じ資料の5 km GEDI要約、15 kmの餌植物高から推定した上層果実ポテンシャル。sitesとclimateはBat_3D_SDMの既存地点とPHYLACINE–WorldClimスコアから対象種の分布域内正値だけを抽出。生の観測点や新しい原資料の表は含めない。
## 結果
- [鉛直順位と絶対差の図](joint/BatJointSimilarity.pdf) と [推定表](joint/effects.csv)。26調査群484組、同一採餌様式133組。類似度が最大の群で順位の一致が最も強まる仮説は支持されなかった。中間群の上昇は事後的な記述。二次項は不確定。未記録は不在を保証せず、進化的形質置換や競争の因果効果は示さない。
- [森林別FD図](sdm/BatForestSDM.pdf) と [森林外評価](sdm/summary.csv)。15森林群17パネルで既知リストの感覚・運動FD方向は15/17、17/17。水平分布から予測すると9/17、8/17。共通種5種以上に限定した逆転再現は0/12と0/9。森林比較は独立ではない。
- 主な集計表とPDFを収録。各種の予測、全照合、除外結果、大きな中間表は実行時に生成。reassess.logは各行の順に順位一致率、幅で重み付けした一致割合、符号付き差の変化。4つの配列は推定、95%半幅、ギルド内置換P、属内置換P。いずれも探索的。

## 地域種プールを用いた追加解析
[共記録と鉛直分化の二段階検証](pool/README.md) は pool で bash run.sh を実行する。

## 反響重複距離とGEDIの個別観測
[20森林群の層別構造と利用環境の比較](echo/README.md) は echo で bash run.sh を実行する。

## 形質距離と観測由来の層別FD
[保留森林での距離比較](distance/README.md) は distance で bash run.sh を実行する。

## 論文草稿
[5図構成の英文草稿と解析対応表](paper/README.md)
