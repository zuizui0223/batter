# 同属種の周波数と上層順位の対応は何によって変わるか

## 判定

v4と同じ凍結DBから14属50種対129比較を再構築。ピーク周波数と上層割合の順序が定まる124比較で探索した。音響形質はピーク周波数に限定。帯域幅や持続時間への一般化、系統補正、機構の特定はできない。

- 2種平均の果実割合50%以上では46/63で低周波種が上位だが、属等重みでは46.7%。Artibeusを外すと9/16。無脊椎動物割合50%以上では27/56、属等重み55.3%。果実群は全件捕獲、無脊椎群は44/56が音響。果実群と無脊椎群は属も重ならない。食性欠測はotherに含み、連続量モデルからは除いた。
- 両種の採餌ギルド記号が一致する27比較でEAは5/12、OAは2/3、NGは3/12。NGは全てMyotis。記号は凍結資料のままで、採餌行動を現地測定していない。ギルドのない種や異なるギルド間には適用しない。
- アスペクト比の平均が大きい種対ほど低周波側が上位となる予測が強まった。属を留保したBrierスコアは0.254から0.238。Artibeusを除いても0.258から0.244。Molossusを除くと0.285から0.279、属と森林を同時に除くと0.276から0.261。後二者は常に50%の予測（0.250）に及ばない。属内の種対間で平均アスペクト比が異なる5属では正3、負2。一般的な同属内機構の証拠は弱い。
- 翼面荷重の追加は0.268から0.264、翼指比は0.212から0.242。各形質で標本が違うため同一行のモデル間で比較する。多数の探索で選んだ候補であり、統計的な確証はない。

## 方法と再現

Python 3.11以上、NumPy、SciPy、pandasで python verify.py を実行。v13の凍結入力を使用。各種5記録以上、同一パネルの同属種で努力補正後の上層割合を比較。周波数はJDF、functional、Conennaの順、体重はfunctional、Conennaの順。ARはfunctional、JDF、Conennaの順。WLはfunctional、翼指比は疑義計測を除いたLD3/LD5。資料間の測定条件は未統一。

低周波側の上層割合が高い場合を1とするリッジロジスティック回帰。基準は低周波種から高周波種を引いた対数体重差、音響観測フラグ、絶対対数周波数差、対象形質の符号付き種間差（同一ギルドでは省略）。追加モデルは2種の形質平均または共通ギルドを加える。これにより低周波側が上位となる確率の条件差を検証した。連続周波数の傾きの交互作用とは異なる。標準化は訓練内のみ。各属の総重み1、属内の各種対、種対内の各森林、森林内の各パネルを順に等重み。切片を除くL2罰則の強さは1、感度検証は0.1と10。

models.csv のmainは対象属を丸ごと、jointは対象属または森林のいずれかに当たる全行を学習から除く。repeatは複数種対の属のみ。betaは全標本での標準化係数。baseとfullは平均二乗確率誤差で小さいほど良い。predictions.csv は予測、groups.csv は集計、within.csv は属内の種対平均形質と方向一致符号の共分散。data.csv と species.csv は解析入力。共有種と共有森林があり、比較行数を独立反復数とは扱わない。

## Manuscript wording

Pair-mean aspect ratio modestly improved prediction of whether the lower-frequency congener ranked higher in the vertical profile. The augmented model did not outperform a constant 0.5 probability when both genus and forest were withheld. Dietary groups differed strongly in taxonomic composition and survey method, limiting attribution to foraging ecology.
