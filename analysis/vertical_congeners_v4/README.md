# 同属種の鉛直順位とピーク周波数の追加予測力

## 判断

翼指比が近い少数の種対に見られた低周波側の上層利用は、属を越えた一般則としては支持されなかった。前版の7種対は再利用しており、独立追試ではない。環境による調節や食性の因果効果は検定していない。

## 入力と推定

統合ブランチv13の凍結入力内のv0.9比較表を全件走査。同一パネル・同属・各種5記録以上・努力比正の94種対186比較。前版で用いた系統樹への対応は追加条件にしなかった。上層数を上層数と努力比倍した下層数の和で割った割合を比較。捕獲と音響の混在を考慮して捕獲限定も併記。これらは実飛行高度の測定値ではない。

疑義フラグのある翼指計測を除外。LD3/LD5の大きい値を小さい値で割った比から1を引き百分率にした。JDF周波数・体重・翼指比が揃う5属10種対で上限を順に変更。体重はfunctional_analysis_mass_g優先、欠測時のみconenna_body.mass。周波数をJDF、functional、Conennaの順に補った広域解析では翼指比を要求せず、14属50種対129比較を採用。資料別の測定条件は未統一。functionalのみ、品質フラグ除外、捕獲のみ、各種10記録以上でも感度を点検。

## 結果

- 翼指比差5%、10%、15%、上限なしの順に低周波種が上位だったのは11/15、12/20、12/22、17/27。追加の3種対は6/12。上限なしで体重・翼指比調整後の周波数10%低下あたりの上層割合差は+3.03ポイント、Artibeus除外で−1.27。捕獲限定では17/24で、未知の属と森林での平均絶対誤差は22.05から18.10へ減少したが、ゼロ予測も18.28だった。
- 広域では75/124。Artibeusが38/50で残りは37/74。方向を採点できる12属の等重み一致率50.43%、属単位の両側符号反転p=0.969。JDF対象5属以外は23/50。functionalのみで37/65。広域の体重調整係数は−1.46ポイントだが各種10記録以上では+0.57。逆向きの一般則も確立していない。

## 計算と表の読み方

Python 3.11以上、NumPy、pandas。展開先で python verify.py を実行。screen.csv は候補全件、traits.csv は種別資料、summary.csv は解析ごとの成績、predictions.csv は検証予測、genus.csv は属ごとの方向一致率。pfとmixedの比較列は種1の周波数を種2で割った対数。応答は種2から種1を引いた符号付き割合差。wins は低周波側上位の件数。方向は同順位や同周波数を除く。パネルを森林内で、森林を種対内で、種対を属内で平均し属を等重み化。帰無分布は属別の一致率から0.5を引いて全符号反転を列挙した。属間独立・符号対称を仮定する探索的診断で、森林共有や系統樹での相関は未補正。前版の種ラベル置換とは異なる。

体重と翼指比の対数差を使う切片なし重み付き回帰をbase、低周波側を正にした周波数対数差を加えたものをfullとする。broad以下は翼指比の欠測を許すためbaseは体重のみ。genusは対象属を、jointは対象属または対象森林に該当する全行を除き重みを再計算。各モデルの誤差は同じ評価行の符号付き上層割合差に対する平均絶対誤差で単位はポイント。zeroは差ゼロ予測。分離の絶対幅だけを対象にした評価ではない。順位一致の件数とモデル予測の的中数は区別する。

## Manuscript wording

Lower peak frequency correctly ordered 11 of 15 non-tied comparisons among congeners with similar wing digit ratios, but only six of 12 additional comparisons. Across a broader analysis set with available body mass and frequency data, genus-balanced concordance was 50.4%. Adding peak frequency to body mass increased prediction error when both the focal genus and forest were withheld.
