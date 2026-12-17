# 同属種の鉛直順位を翼指比で判別できる条件

## 結論

同属種では翼指比の差が小さい比較が多い。差が小さいと、同じ森林の異属種でも上下の判別が難しくなる。ただし、差を揃えても同属種の成績がやや低く、形態の類似だけで違いの全てを説明できない。大差群は2属3種対に集中し、属固有の性質と翼指比の差の寄与は分離できない。これは既存データの事後解析である。

|条件|同率を除く一致|異なる種対数（同率を含む）|
|---|---:|---:|
|前回の全同属比較|27/51|18|
|注意フラグなし|20/33|13|
|同上・差5%以内|9/21|10|
|同上・差5%超|11/12|3|
|同上・差5%以内・各10記録以上|6/13|9|
|同上・差5%超・各10記録以上|6/7|3|

## どの説明が残ったか

1. **形質の差が小さい。** 注意フラグなし、反復と同率を含む比較で翼指比の差の中央値は同属1.23%、異属7.48%。同属の10種対は0.11〜1.72%、残り3種対は8.84〜15.14%。2〜8%のどこで切っても同じ組に分かれる。v28の5%区分は生理学的閾値を意味しない。小差でも上層割合の差の中央値は17.5ポイントあり、両種が同じ高さを使うとは限らない。
2. **異属対も差が小さいと精度が落ちる。** 注意フラグなしの異属種全体は619/802。調査、焦点種、指長比の上下方向を揃え、対数差が最も近い異属相手を選んだ。対数差のずれ0.01以内の小差群15比較で同属43.3%、異属55.0%。大差群7比較では85.7%、100%。ここだけ同率0.5点、両側の焦点種が適格なら平均、対照の再利用あり。差の区分ごとの構成を揃えるだけでは異属の成績は65.8〜75.1%と区切りに依存した。
3. **測定値の影響。** 注意フラグ付きは7/18。Artibeus lituratus を含む17比較だけで7/17。この種を除くと20/34。第3指長と前腕長が原典で同値のため原値と除外を併記した。測定誤りを確定していない。フラグを除いても小差の正解率は低い。
4. **小標本と順位の入れ替わり。** 注意フラグなしの小差5種対が複数森林の捕獲調査で同率以外の比較を持ち、4種対で森林間の方向が入れ替わった。各10捕獲・録音以上に限っても精度は改善しきらない。逆転だけで行動変化とは言えない。
5. **順位が同じでも分離の強さは変わる。** 反復捕獲8種対のうち共通オッズ比仮説からの逸脱がHolm補正後に残ったのは Phyllostomus elongatus と P. hastatus の1組（p=0.00537）。後者は5森林すべてで上層割合が大きく、差は9.2〜100ポイント。Madre Selvaを除くと未補正p=0.073。調査の違いを含み、森林が原因とはいえない。小差の逆転例には補正後の支持がなく、標本変動の寄与が残る。

## 反復と不確実性

[属内置換](results/permutation.csv)は注意フラグなし・上下同率を除く33件について、属内だけで翼指比を交換し、同種には全調査で同じ値を割り当てる全6,912配置。種対を等重みにした一致率59.6%、両側p=0.481。大差群と小差群の一致率差48.8ポイントは各配置で組分けをやり直すと両側p=0.092。事後の探索で、独立な33試行としての検定を避けた。signed_log_gapは指長比の対数差に観測方向を掛けた種対等重み平均。
 
[条件付き検定](results/conditional.csv)は捕獲だけを用い、各調査で種ごとの総数・両種の上層合計、全調査を通じた一方の種の上層総数を固定した。共通オッズ比の下で可能な配置を全列挙し、二項係数の積に比例する確率を正規化。観測配置以下の確率の配置を合計し8検定をHolm補正。null_switchは調査パネル間で両方向が現れる条件付き確率。森林平均の逆転とは集計が異なる。共通努力比は調査内でオッズ比から消える。再捕獲、網の配置や過分散は未調整で、検定対象は相対オッズの異質性である。

## 照合と再現

- 前回の系統解析と同じ14森林・42分類群を再構成し[全54同属比較](results/comparisons.csv)を照合。対数翼指比の大きい種の上層記録割合 U/(U+rL) が大きければ一致。大きい比を小さい比で割って1を引いた百分率がpct。資料はv13凍結入力、前回のmapped.csv用分類群と照合用reference.csv。
- BatVertical_rank_v4.zip の既存表で捕獲のみの37分類群135行を照合。単純な指長比の順序では小差8/18、大差7/8。これは学習した予測の森林等重み評価とは異なる。[既出の外部資料](results/external.csv)も元の同属種対の範囲で小差2/5、大差3/4。Iwokramaは46夜の割合、Pakitzaは合計一致かつ5捕獲以上で5 m超。測定法が異なるため主標本に合算しない。新しい独立検証ではない。
- 出典は[指長表](https://doi.org/10.6620/ZS.2020.59-60)、[Iwokrama](https://doi.org/10.1017/S0266467401001481)、[Pakitza](https://repository.si.edu/handle/10088/4631)。source内はv4照合用。分類名は既存DBキーのまま。
- Python 3.12、NumPy、pandas、SciPy。python verify.py で12表を再作成・照合。GitHubではv13入力、配布ZIPではfrozen.zipを使用。[種対別](results/pairs.csv)・[条件別](results/scores.csv)・[対照](results/match_summary.csv)・[森林間の方向](results/switches.csv)。

## Manuscript wording

Among congeners without flagged digit measurements, the species with the larger digit ratio had a higher upper-stratum record fraction in nine of 21 untied comparisons when ratios differed by at most 5%, and in 11 of 12 when they differed by more. Only three species pairs contributed to the latter group. The difference was uncertain under within-genus reassignment of species traits (two-sided permutation P = 0.092). The limited range of digit proportions among most congeners may therefore constrain discrimination, but the data do not establish a threshold.
