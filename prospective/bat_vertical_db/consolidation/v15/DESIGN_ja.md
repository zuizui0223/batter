# BatVerticalDB v15 — 植物食調整後の形態・サイズ／PFブロック除外比較

固定日：2026-12-15 JST。基準コミット：`ba7fc41f1cbe2160e4202adf981993fb5a293f43`。

## 1. 主目標と分析の位置づけ

v13・v14で観察した、属を保留した予測における全5形質の追加利得について、植物食ともう一方の形質ブロックを残したときの予測追加情報を調べる。新しい独立データによる検証ではなく、結果を既に見た109行の開発データに対する、事前に比較を固定した事後的な追加解析である。

主要な評価対象は `leave_landscape_and_panel_genera` の **posterior-mixture beta-binomial log predictive density**。MAEは副次指標として併記する。森林保留、森林＋種保留も全て公開し、成績に応じて主要な保留方法を変更しない。全森林の平均を主要集計、Guaribas単独とGuaribas以外を記述的な感度集計とする。

## 2. モデルと比較を固定

全モデルに同じ捕獲努力量offset、切片、森林効果、系統的種効果、独立種効果を含む。

| 記号 | 共通階層に加える変数 | v15での扱い |
|---|---|---|
| D | 植物食割合 | v13/v14の検証済み固定参照 |
| DW | 植物食割合＋翼形態・サイズ4指標 | 全て新規推定 |
| DA | 植物食割合＋PF1指標 | 全て新規推定 |
| TD | 植物食割合＋全5形質 | v13/v14の検証済み固定参照 |

Wは `log_FL`, `log_LD3_FL`, `log_LD5_FL`, `log_AR`。FLは前腕長で線形サイズのproxyを含み、2つの比は指骨長／前腕長、ARは収録されたaspect ratioである。Aは `log_PF`（収録されたpeak frequency）の1列だけであり、音響特性全体を代表するとはしない。出典定義は既存v09 MODEL_SPECおよびwing_convergenceのJDF29_PROTOCOL/JDF29_DECISIONを維持する。新規の形質定義、分類群概念変更、欠測補完は行わない。

| 比較名 | 比較 | 役割・解釈 |
|---|---|---|
| wing_beyond_acoustics_and_diet | TD−DA | 主要：植物食＋PFに対するWの条件付き追加情報 |
| acoustics_beyond_wing_and_diet | TD−DW | 主要：植物食＋Wに対するPFの条件付き追加情報 |
| wing_beyond_diet | DW−D | 副次：植物食に対するWの追加情報 |
| acoustics_beyond_diet | DA−D | 副次：植物食に対するPFの追加情報 |

log scoreは後モデル−前モデル、MAE改善量は前モデル−後モデルとし、いずれも正が改善。TD−Dの既存27集計（3努力量×3保留方法×3群）も固定参照として残す。WとPFは相関するため、TD−DAとTD−DWをTD−Dの加法的な内訳として扱わない。

v01–v14のこのcount-model系列には同じブロック除外比較はない。ただし別のwing_convergence系列にはdigit/AR/PF×GEDIの比較があるため、「初めて翼と音声を分離した」とは表現しない。

## 3. 不変のデータ・分割・標準化

- 元の729行アーカイブから固定した109組、24 taxon keys、16属、13森林、15パネルを用いる。元の11入力ファイル、109行の全フィールド、K24の名前付き主部分行列は変更しない。
- v13の45候補fold、41適格fold、35一意学習集合をそのまま用いる。森林／種／属の保留で評価する109／73／73行、13／11／11森林も同一である。
- 学習データの一意taxon keyだけで5列すべての平均・母標準偏差を計算する。元の5列のscalerを保存し、DWでは列0–3、DAでは列4だけを尤度に入れる。変数を減らしてもcohortやsupport floorを変えない。
- 学習尤度の入口で、保留行の上層捕獲数と合計捕獲数をともに0にする。保留数を標準化、初期化、事前分布、選択に使わない。
- 潜在効果は全13森林・24 keysを保持し、同一保留森林の行では同一の森林効果を共有する。K24を再正規化しない。

## 4. 努力量3通りと新規216推定

Guaribas_SEMA3の8行に、出典に既に記録された比を適用する。

| scenario | 上層／下層の努力量比 | 名目値から変わるoffset行 |
|---|---:|---:|
| nominal_6_7 | 6/7 | 0 |
| ratio_1 | 1 | 8 |
| ratio_5_7 | 5/7 | 8 |

元CSVは変更せず、尤度と保留予測の両方に数値overlayを適用する。`overlay_pair_ids`は3条件とも対象8行、`changed_pair_ids`は実際に数値が変わる行を表す。各条件でDW/DAを新たに推定し、旧posteriorの初期値利用、再重み付け、係数の事後的な0置換はしない。各条件は2 full＋70 CV＝72 fit、3条件合計6 full＋210 CV＝216 fit。数値的に同じ尤度となる学習集合も新規に実行する。

nominalのD/TDはv13、残る2条件のD/TDはv14を固定参照とする。各参照の行別予測、scoring receipt、独立数値readbackをSHA256で結び、対象行・重みを照合する。旧posteriorをv15で再計算したとは主張しない。

## 5. 尤度・事前分布・実行条件

`U | N ~ BetaBinomial(N, p*kappa, (1-p)*kappa)`、`logit(p)=log(E_upper/E_lower)+共通階層+植物食+選択形質`。

切片Normal(0,2)、各形質係数と植物食係数は独立Normal(0,1)、ランダム効果SDはHalfNormal(1)、rhoはBeta(1,4)、kappa=(1−rho)/rho。W4係数とPF1係数でブロック全体の事前分散は異なるが、既存モデルとの整合のため係数ごとの事前分布を再調整しない。prior predictiveはseed20261215、6000 drawsで数値健全性を確認する。

Python3.12.16、v10の固定requirements、float64、4 chains。第1試行はwarmup1500/draws1000/target_accept0.95、診断に不合格の場合だけwarmup2500/draws2000/target_accept0.99の固定再試行を1回行う。max_treedepth12。rank Rhat<1.01、bulk/tail ESS≥400、divergences=0、BFMI≥0.3。全試行履歴を保存する。

seedはSHA256(`BatV15|`＋fit_key＋`|attempt`＋0始まり試行番号)の先頭4 bytesをlittle-endian整数化し、2147483647で剰余を取る。scenarioをseedに含めず同一モデル／学習集合／試行で共通にするが、旧D/TDとのMonte Carlo誤差が結合されているとは主張しない。

全6 full fitの診断通過を確認してからCVを開始する。全216 fitが完了し診断を通過するまで、ブロック比較の成績を集計・開封しない。基準を通過しないfitは成績で選ばず、未完了として残す。

## 6. 集計・不確実性・独立再計算

行→パネル→森林の順で平均し、森林を等重みとする。森林単位のpaired bootstrap10000回を用い、seed labelは`v15:{group}:{mode}:{contrast}:{metric}`として3努力量条件で共通にする。delete-one-forest、森林ごとの改善符号、MAE、signed bias、coverageも保存する。固定TD−D参照のbootstrapは旧seed labelを維持する。

区間は少数森林と重なり合う学習集合に基づく記述的区間であり、独立な確認検定や複数比較補正済みの確証とはしない。Monte Carlo誤差の反復run推定は含まない。区間が0を含むことを、変数不要・同等性・効果不在の証明と解釈しない。

独立verifierは保存潜在変数からetaとpを再構成し、SciPyのbeta-binomial PMF、ArviZの診断、集計とbootstrapを再計算する。producer/scorerをimportして数値を再利用しない。連続量の許容差は既存1e−9を維持する。正負・0の件数は、照合済みの保存森林差分から厳密に数える。微小差に新しい丸め閾値を導入しない。v14で明らかになった浮動小数の符号境界は監査記録を残す。

## 7. 主張できる範囲

条件付きで観測された上層／下層の捕獲配分に対する予測情報を比較する。翼の飛行コスト、探知機構、検出補正済み利用、連続高度、3D占有を直接推定する解析ではない。FLはサイズproxyを含み、PFは音響の1指標だけである。4列対1列、相関形質、系統相関を含むため、ブロックの優劣から生物学的機構の優劣や個々の形質の原因効果を結論しない。

3つの努力量は同じ記録の代替仮定であり、独立反復として平均・poolしない。最良条件の選択はしない。Guaribas以外での集計にも、学習側のGuaribasが入り得ることを明示する。
