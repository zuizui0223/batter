# BatVerticalDB v18 | 同じ評価対象での形質の予測利得
2026-12-16 JST。v15の既存予測を使った事後診断。新たな外部検証や再推定は行っていない。batter 29d5ae5a0aaf43a98accf510606bc13e6da1a2a6 の prospective/bat_vertical_db/consolidation/v15/readback/reference_row_predictions.csv を使用。単独実行用にフルモデルの標本内評価を除く予測表を同梱。Python（pandas、numpy、matplotlib）で python v18/matched.py を実行する。

## 比較
全109組のうち3分割すべてで評価できた73組、19分類キー、14属、13パネル、11森林。Fは森林、Sは森林と評価パネルの全種、Gは森林と評価パネルの全属を学習から除外。Dは植物食割合と共通階層効果、TDはさらに前腕長、指骨長比2種、翼の縦横比、ピーク周波数を含む。パネル内で行を等重み、森林内でパネルを等重み、森林を等重みとした。森林を対応させた復元抽出5万回の百分位区間は学習集合が重なるため記述的。3努力量条件は同じ記録を使う感度解析。

contrasts.csv は正が形質追加による改善、G-Fは改善幅の差。logは対数予測密度、maeは上層捕獲割合の絶対誤差減少（ポイント）、rankは同一パネル内で観測された上層捕獲割合の高い種を当てた割合の変化（ポイント）。211種対のうち観測同率7対を除外、予測同率は0.5。種対は互いに依存し、全204対を独立とみなさない。少数種パネルでは1対の逆転の影響が大きい。観測割合の標本誤差も含む。

## 解釈
基準努力量比6/7。G-Fは対数予測密度で+0.148［0.057, 0.236］、絶対誤差の減少幅で+6.15［2.92, 9.25］ポイント。森林を1つずつ除くと後者は5.46〜7.18。GのTD自体の誤差28.09はFのTDの23.55より大きい。形質で補える幅が広がった。モデル間で学習量・構成も変わるので系統情報の消失だけの効果とは特定できない。
Gでの種対正答率差は−5.10［−29.26, 16.11］ポイント。改善も低下も確定しない。mse.csvは平均二乗誤差をパネル平均のずれの二乗とパネル内で中心化した誤差の平均二乗に分けた結果（ポイントの二乗）。Gで前者は900.17→654.68、後者は560.94→407.85。相対減少は両方約27%。改善した森林は各9と4で、パネル内の改善は一部の森林に集中する。平均だけが改善したとは言えない。

## Proposed Results
On the same 73 taxon–panel records from 11 forests, adding five traits to a plant-diet model reduced mean absolute error in upper-stratum capture fractions by 0.23 percentage points when forests were withheld, 4.54 when forests and focal species were withheld, and 6.38 when forests and focal genera were withheld. The paired difference in error reduction between genus and forest holdouts was 6.15 points (descriptive 95% forest bootstrap interval 2.92 to 9.25). Under genus holdout, traits improved panel mean predictions in nine forests, whereas centred within-panel errors decreased in four. Pairwise ordering accuracy changed from 63.8% to 58.7% (difference −5.1 points, interval −29.3 to 16.1). Thus, improved prediction of capture fractions did not establish more accurate local species rankings.
