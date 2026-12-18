# 翼のアスペクト比とピーク周波数の交互作用

同属制限を解除した探索解析。59種36属、26森林31パネルの226種×パネル記録で、ARと周波数の交互作用はβ=0.0082、近似95%区間−0.0869〜0.1033、両側p=0.860。20樹を別々に使った推定は−0.0077〜0.0372、1森林を除くと−0.0136〜0.0198、1属を除くと−0.0151〜0.0226。捕獲限定、音響限定、5種以上、10記録以上、果実食割合調整でも区間はゼロを含んだ。前回は同属2種の平均ARから低周波側が上位になる確率を予測した。今回の種ごとの連続形質の積とは推定対象が異なる。

## 方法

統合DB v13凍結入力のv0.9表で各種5記録以上かつ努力比が正の138種380行を調べ、体重、AR、ピーク周波数が揃う59種に限定。全59種に分岐年代あり。体重はfunctional、Conennaの順、ARはfunctional、JDF、Conennaの順、周波数はJDF、functional、Conennaの順。種名は保存済みキーで照合。別ブランチの補完データは未統合。

上層割合 U/(U+rL) のパネル内平均順位を (順位−1)/(種数−1)−0.5 に変換。2種以上で順位差があるパネルを使用。体重、AR、ピーク周波数は種単位で自然対数変換、全59種で標準化。M、A、P、A×Pを固定効果とし、パネルごとの切片を直交射影で除いた制限最尤推定。βはARが1標準偏差上がるときの周波数1標準偏差あたりの相対順位傾きの変化。低周波優位が高ARで強まるなら負が予測される。

残差に独立種切片、系統種切片、森林別交互作用のランダム傾きを追加。独立種分散と森林別傾き分散は主解析でゼロ境界。森林差の不在を示すものではない。区間は分散推定を固定した標準誤差と森林数−1自由度のt分布に基づく近似。資料間の測定差や順位の離散性は残る。20本の樹は独立反復ではない。

## 予測と再現

1森林ずつ全パネルを除き、同じランダム効果構造で再推定。固定効果のみを用い、パネル内で予測値を中心化。絶対誤差および実測同順位を除いた全種対の順位一致率をパネル内、森林内、森林間で順に平均した。標準化は共通で、全主効果を含む無罰則回帰のため再中心化と再尺度化は予測を変えない。種は森林間で重複する。加法モデルの平均絶対誤差0.32368、交互作用あり0.32404、全種中央予測0.32920。順位一致率47.47%と47.78%。交互作用による実質的改善は認められない。

Python 3.11以上、NumPy、SciPy、pandas。python verify.py で4表を再生成して照合。data.csv は入力、models.csv は係数と感度解析、cv.csv と forests.csv はパネル別と森林別予測評価。ages.npz はv08保存版のnode_ages_archived.npzからprepare.pyで抽出。系統相関は1−分岐年代/樹高。各樹の樹高は元行列の最大年代。v13と重なる28種の20樹全要素を照合した。

## Manuscript wording

Across 59 species in 26 forests, we found little evidence that wing aspect ratio modified the association between peak frequency and relative vertical rank after accounting for body mass, phylogenetic covariance and survey panel (interaction estimate 0.008, approximate 95% CI −0.087 to 0.103). Adding the interaction changed leave-one-forest-out pairwise concordance from 47.5% to 47.8%.
