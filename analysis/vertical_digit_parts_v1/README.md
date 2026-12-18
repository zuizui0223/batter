# 翼指の相対長と鉛直順位

## 結果

同じ32種21属、17森林22パネル、161種×パネル記録を比較した。前腕長を共変量としたARの標準化係数は+0.189。第3指／第5指を加えるとARは+0.039、翼指比は+0.224。種別対数ARと対数翼指比の相関は0.74。共通する情報があり、指比にはARで捉えきれない順位との関連がある。

前腕長、前腕に対する指の幾何平均長、AR、第4指の相対的な張り出しを調整した翼指比の係数は+0.242（近似95%区間0.079〜0.404、p=0.0062）。1森林除外で0.222〜0.260、1属除外で0.207〜0.298、20本の樹別に0.220〜0.257。捕獲限定と指測定標本2以上でも正。共変量としての前腕長、指全体の相対長、AR、第4指の偏差は各区間がゼロを含んだ。

同じモデルを前腕長、AR、各指／前腕長で書き直すと、第3指+0.261、第4指−0.082、第5指−0.291。第5指は他指と前腕長を一定にしたとき短い側ほど上位。1属除外では第5指の係数は常に負だが最大p=0.083。第3指と第5指の係数の絶対値の差は確証できない。第4指／第5指と第3指／第4指への再表現でも両成分が正。これらは同じ説明空間の別表現で独立した追試ではない。飛行性能や翼面の実形状は未測定。

## 比較方法

統合DB v13凍結入力のv0.9表を使用。各種5記録以上、正の努力比、疑義のない指測定、分岐年代とARが揃い、同じパネル内で2種以上かつ上層割合が2値以上。ARはfunctional、JDF、Conennaの順。上層割合はU/(U+rL)。パネル内平均順位を (順位−1)/(種数−1)−0.5 に変換した。全森林の平均高度を比較する解析ではない。

3指長の自然対数をi,j,k、前腕長の自然対数をFとした。L=(i+j+k)/3−F、S=i−k、B=j−(i+k)/2、A=log(AR)。D34=i−j、D45=j−k、R3=i−F、R4=j−F、R5=k−F。全変数は32種で種等重みに標準化。係数は形質1標準偏差分の相対順位の変化。調査パネルの切片を直交射影で除き、独立種差と20樹平均の系統共分散による種差を制限最尤法で調整。近似区間は分散推定を固定した標準誤差と森林数−1自由度のt分布を使用。探索的で多重性補正なし。

1森林ずつ学習から外し、固定効果から上下順序を予測。実測同順位は除外。パネルごとに全種対の一致率を算出し森林内と森林間で等重み。共通の前腕長を含めたとき翼指比73.4%、第4指／第5指72.3%、第5指／前腕長66.0%、AR63.8%。翼指比とARの差は+9.57ポイント。17森林の予測済み成績を対にした再抽出2万回の95%区間は−0.77〜20.54ポイント。森林間で共有する種や学習標本への依存は残る。異なる森林で必ず優れるとは言えない。

## 再現

Python 3.11以上、NumPy、SciPy、pandas。展開後 python verify.py で6表を照合。ages.npz はv08保存版のnode_ages_archived.npzからprepare.pyで切り出した。main.csv は主解析入力、scaling.csv は変換定数、models.csv は係数、cv.csv はパネル別、forests.csv は森林別、comparison.csv は改善量。AR、ratio、34、45、R3〜5の各モデルには前腕長を含む。ARonlyとSonlyは単独。all、relative、adjacentは等価。noAR_requiredだけはAR欠測種も含む。

## Manuscript wording

Across 32 species, relative vertical rank increased with the third-to-fifth digit ratio after adjustment for forearm length, mean relative digit length, fourth-digit deviation, aspect ratio and phylogenetic covariance. A relatively short fifth digit contributed to this association. Leave-one-forest-out concordance averaged 73.4% for the digit ratio and 63.8% for aspect ratio with forearm length in both models, although the paired forest resampling interval for the difference included zero.
