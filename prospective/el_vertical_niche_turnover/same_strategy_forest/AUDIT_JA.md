# 新規の効果を計算する前に照合した資料

12月7日。PR #104の親は17ae70d9441e0cbf805725ca6d96a4aae63736b8。元DBのSHA256は3b3fa6acf702a7445ba1e6297ae200a192f3200b9a45b1fc711716d5380a81d8。下記は今回の問いに関係する実行記録・数表・入力の精査である。全ブランチにある全生データからの再実行ではない。

| 既存の検証・出典 | 今回の判断 |
|---|---|
| [V1–96の版別台帳](../../macro_community_fd/wing_call_transfer/macro_inventory_20261203/VERSION_RESULTS_JA.md)、[V97・98・100・102の物理プロファイル解析](https://github.com/zuizui0223/batter/tree/e21685e95c50f134d6677264ab67fc2b9a72b03a/prospective/macro_community_fd) | 全球の形質構成と環境の変動を扱う。V97の125行中124行のプロファイル形状と中心の違いは環境側の結果。V98の形質移転は不成立。V100・102は同じ物理入力を使うため、生物側の独立反復に数えない。 |
| [B5、24–25、30、41、48–49、55、57](https://github.com/zuizui0223/batter/tree/5c894f538de916cbe6c6b17bc1179a2916c745bc/prospective/macro_layered_sdm) | 系統・翼と上層の関係、森林別の変動、検出歪みが既に検討済み。B48–49は上下2バンドから真の飛翔高度を同定できる範囲を示した。B55の分布域と食性・採餌場所1,035種は全球組成の背景。B57の感覚形質の科内の地理的超過は東アジアに集中。実測点の代用にはしない。 |
| [FD8・30・39・41・44・45](https://github.com/zuizui0223/batter/tree/ce0e86278084099c7866a746ffc6b114112ed507/prospective/vertical_fd_sdm) | FD8は検出の歪みを考慮すると順位が部分的にしか識別されないこと、FD30・41・44は集約値と物理環境の識別限界を扱う。FD45で照合した既刊集成の種なし表は新規の種対を供給しない。 |
| [戦略内の順位予測](../../macro_community_fd/wing_call_transfer/functional_layer_manuscript/same_strategy_rank/RESULTS_JA.md)、[戦略集約による層差の損失](../../macro_community_fd/wing_call_transfer/functional_layer_manuscript/global_strategy_layers/RESULTS_JA.md) | 旧13景観の既知種対で約75%の順位一致。系統と観測誤差を保つ帰無の範囲内だった。Iwokramaで12対中8対が同方向だが、差の大きさの誤差は差ゼロ予測より大きかった。順位を予測したこと自体は新発見ではない。 |
| [森林間の順位・間隔と観測誤差](https://github.com/zuizui0223/batter/blob/2983779/prospective/el_vertical_niche_turnover/ORDERING_NOISE_AND_SCALE_DECISION_20261207.md)、[分布域での環境と層利用](https://github.com/zuizui0223/batter/blob/2983779/prospective/el_vertical_niche_turnover/EXPOSURE_USE_BRIDGE_DECISION_20261207.md) | 同一の種名簿での群集間隔を比較すると過分散で説明できる変動があり、普遍的な順位固定・間隔可変は既に支持されていない。今回の単位は戦略を共通にした同一種対の森林別の符号付き割合差。生態機構と観測誤差を同一視しない。 |
| [V5の個体行動モデル](../../macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/v5_traits/RESULTS_JA.md)、[16種の連続高度版](../../macro_community_fd/wing_call_transfer/functional_layer_manuscript/height_sdm/RESULTS_JA.md)、[71種の二層版](../../age_vertical_separation/RESULTS_JA.md)、[餌高度の照合](../isotope_transfer/RESULTS_JA.md) | 個体の記録高度・相対音響活動・上層捕獲配分・植物由来の餌高度は別の応答。同じ方法・種対・森林で比較可能な71種版を今回の直接の地図対応とする。反復予測に同位体と地図セルを追加しない。 |

## 入力照合と判定

- 24森林・27パネル・594行を、森林×方法×条件×種の4項目で固定PRの観測表に突合。両側だけの行0、重複キー0、上下数と努力比の相違0。Pinkaitiの2欠測は不明のまま。捕獲は17森林、録音9森林、2森林が重なる。方法を足し上げず、Pinkaitiの条件も森林内でまとめる。
- 広域COMBINEの報告値と出典ファイルをB55に記載されたハッシュで検証し、層別台帳の名前に一意に完全一致し、食性3成分の合計100、採餌場所が既知、補完でない154種を抽出した。旧森林戦略表と重なる123種で分類の不一致0。31種が追加、旧表2種は本定義で除外。出典表の分類は各原著の層別記録と独立にここで定義するが、源資料がすべて独立という意味ではない。検証成果は種別鉛直DBを使うマクロ解析であり、原著ごとの係数を足し合わせる効果量メタ解析ではない。
- v1には出典間の差が10%を超える種×形質が42件（体重41、翼縦横比1）。DBの採用値と出典固定形質を別々に検証。同じ採餌戦略を「林冠食」等の属由来の仮ギルドから作らず、独立に付された採餌場所と食性を使う。
- [U0の調査台帳](https://github.com/zuizui0223/batter/blob/e2ad5ddc0f671bf18ce5808e83c07a4174252d3d/prospective/integrated_3d_sdm/panel_registry.csv)で別集計・重複と努力量を点検。3層元表とその2層版を重ねない。Salto Morato、Paranapiacabaは今回2層版のみ。BDFFPは1森林として保留。各森林の上層は現地の調査帯で、統一した地上高ではない。網と音響の単位・検出特性も異なる。森林を越える「順位逆転」は観測順位について述べる。
- 新たな効果を見る前の品質感度として、捕獲の年代不一致PedrasGrandes、装置・努力が交絡するMakiling、調査重複留保BDFFP、録音の公表・寄託値不一致Amanaを一緒に除いて名簿を組み直す。その他の森林でも検出補正が保証されるわけではない。[U0の原調査照合](https://github.com/zuizui0223/batter/blob/e2ad5dd/prospective/integrated_3d_sdm/README.md)
