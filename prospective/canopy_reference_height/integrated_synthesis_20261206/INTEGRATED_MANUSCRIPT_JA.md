# 鉛直機能ニッチの森林間変動：統合原稿設計（2026-12-06 JST）

**状態：統合ドラフト。新規適合・原観測の独立再取得・外部文献の網羅的な新規性検証は行っていない。** 既存12月5日台帳を置換せず、VNV1–6aおよび最新のMD4を接続する。根拠資料と保存数値は当ターンに個別取得した。全ソースの一括再取得はコネクタ呼び出し上限で停止したため、末尾は個別取得で確認したコミット・blobを記録する。全ブランチの網羅監査ではない。運用SDMとmainは変更しない。

## 1. 主張と題名

**Vertical functional organization in bats is not fixed by species composition: context-dependent layer use and its consequences for multidimensional distribution models**

和題：コウモリの鉛直方向の機能的分化は種構成だけでは決まらない：森林間で変動する層利用と立体分布モデルへの含意。

中心仮説は「地域種プールと種に固有の機能差は鉛直群集を制約するが、実現する層別の機能構成には森林ごとに異なる成分が残る」。実データで支持される最も狭い命題は、**同じ種・形質を保持した場合でも努力補正した層別捕獲構成の機能的分化が変化し、その記録差を予測するには森林間変動を許容する必要がある**。生態的な高さ利用と観測過程は識別できないため、タイトルの「organization」は観測された層利用を意味することを本文冒頭で定義する。真のニッチの可塑性、森林構造の因果効果、競争・種分化の機構は主張しない。

## 2. 要旨草案

種分布モデルが推定する水平の分布と、同じ森林内における鉛直方向の機能的分化は、同一の対象を表すとは限らない。公開されたコウモリの層別観測、翼骨格と反響定位音の形質、系統、植生構造を照合し、種に固有の層利用差が森林間でどの程度予測可能であるかを検証した。広域の採餌空間の区分は翼形態から予測できた一方、同じ採餌戦略内でも上層利用順位には種差と森林間変動が残った。骨格形質とピーク周波数が共通して得られた28種、8森林の4,352捕獲記録では、努力補正した層別記録に基づく機能分化の相対的な強さが森林間で異なった。共通種を一致させた12森林条件対のうち5対で骨格と音響の分化の強さが逆転した。反復観測された種対の14森林で、学習森林のみから森林間変動を推定した条件付き捕獲配分モデルは、固定的な種対差の推定不確実性を考慮した基準に対して予測対数損失を15.3%低減した。多層捕獲モデルでも変動を許容すると捕獲数全体の確率予測は改善したが、平均層配分の予測は悪化した。平均配分から計算した機能的分化は、変動する配分ごとに計算した分化の期待値を大幅に下回った。後者を用いた骨格FDの確率予測は5森林で平均的に改善したが、音響FDでは改善が不安定だった。これらの結果は、鉛直機能群集の推定に平均的な種分布だけでなく、森林間での配分の変動と種間の共変動が重要であることを示す。ただし、捕獲・録音の観測過程や未観測高度は実現ニッチと分離できない。立体SDMの成果は観測支持範囲内の条件付き予測として評価し、全高度の地図は仮定付きシナリオとして扱う。

注：上記は結果を統合した草案。サンプル数は解析ごとの名簿・単位であり合計しない。翼の分類と森林内FDは同じ応答尺度ではない。音響形質FDは捕獲種の周波数形質を使ったFDであり、録音由来FDと同義ではない。

## 3. 結果の4段階（主本文）

### R1 種に固有の差はあるが、粗い機能区分は十分でない
- [WING] 地域と科を同時保留した6地域で開放/狭所採餌ラベルの予測が改善。元分類62種・外部分類32種で対数損失改善0.481/0.446 nats。名簿は重複し、ラベルの定義は形態と関連する。飛行高度の因果実証とは区別する。
- [STRATEGY, LEDGER] 87種13景観の層別種組成を12採餌戦略へ集約するとTVの保持率は音響4.2%、捕獲40.6%。分散説明率ではない。集約は距離を増やせないため、具体的な保持率を示す。同戦略内の再現順位75.5/75.6%はBM帰無内（補正p=.298）。
- [RANK] 捕獲16森林89種、音響9景観44種の拡大名簿では、既知の層利用順位が他森林で反復する一方、系統BMの条件付き配分も森林によって失敗する。両方法を独立標本として合算しない。
- 翼と音響の役割が完全に分離するという主張は避ける。細かな骨格形質の増分は候補であり、厳格な一括形質モデルの全ゲートは通過していない（旧台帳R5–7）。

### R2 同じ種群でも、層間の形質分化の相対的な強さが変わる
- [V6] 捕獲28種・8森林・9条件・88種条件行・4,352記録。骨格（標準化log D3/FL, D5/FL）と周波数（標準化log PF）のB/gammaは9.6890/11.8999%。固定周辺度数帰無との差は+8.1097/+10.1435 pp。
- 骨格−音響の超過差DはPinkaiti +16.243、Paracou -20.185、BDFFP -24.285 pp。全森林平均-2.034 ppは森林除外で符号が変わる。Pinkaitiの2条件を2森林と数えない。
- [V6a] 12森林条件対（11森林対）、共通5種以上。5対でDの符号逆転、4対で無補正配分・0.5擬似カウント・努力補正の全3条件で逆転。Amana/Paracou共通13種でD=+3.479/-20.263 pp、各10記録以上の共通10種で+2.172/-21.012 pp。これは同じ観測名簿での差であり、種構成の入替のみでは説明できない記述的例。森林対の非独立性、捕獲高度・検出差は残る。全体の分化軸を決める森林構造回帰は支持停止（8森林→厳格4森林、同時期の局所植生照合0）。

### R3 固定種差より、変動する配分を扱う方が捕獲数全体を予測できる
- [V2, V2b] 14森林、171種対、659捕獲表。両種の総捕獲数と合計上層数に条件付け、学習森林のみで中心と共通幅を推定。V2の固定→混合: .070419→.055278 nats/record、21.5%改善・12/14森林。V2b有限学習標本による固定中心の推定不確実性込み基準→追加幅: .065716→.055655、15.3%改善・11/14森林。保守的学習情報量制限でも7.5%改善。V2とV2bは同一評価表であり独立再現でない。
- [V3] 努力既知5森林・21種・36種森林行・1,197捕獲。単一種×森林の潜在傾きを全2–3層で共有した混合多項分布。森林保留のcount-vector log-kernel損失 .763535→.744579、森林+属保留 .855332→.781761、各4/5森林。固定ゲート通過。BDFFP未知努力4層は学習感度分析のみ。
- 同じ比較で平均層配分のCEは.763535→.856232、厳格.855332→.950378。90%層別周辺区間は包含率52.7→74.0%、相対幅38.5→79.6%。区間較正も完全ではない。幅の上限を選んだ場合があり、真の高さSDではない。VNV1で種固有の幅および形質依存幅の転移ゲートは失敗している。

### R4 群集の予測では平均化と変動の順序が重要
- [V4, V5] 観測区間の等種重みFD骨格16.6098%、音響17.8658%（別の観測演算子・5森林であり、V6の値との直接比較不可）。
- 固定型潜在配分FD 5.3392/4.4788%、変動型の平均区間質量FD .6809/.8062%、シナリオごとのFD平均7.8777/7.7737%。比は11.57/9.64。ただし観測FDとの差を埋め切れず、数学的凸性そのものは新たな生態的検証ではない。
- 観測総数に条件付けた捕獲反復のFD-CRPS: 固定Z .121797/.081985、独立種変動U .090683/.095309、共有森林変動S .117841/.129131、平坦F .129329/.146503。U対Zは骨格25.5%改善、音響16.3%悪化。骨格の平均改善は固定した感度分析すべてで正、主3/5森林。両形質を要求した総合ゲートは不通過。
- UとSは種ごとの周辺配分が同じで、種間共変動だけを変更した比較。UがSより骨格4/5、音響3/5森林でCRPS改善。両極端のシナリオ間の比較であり、実際の種間独立性の推定・因果的な種別可塑性の証明ではない。
- V4の反例：観測外に共通50%を配分して観測捕獲確率を厳密に保ったまま、骨格FD 4.951→35.113%、音響FD 5.794→36.929%を構成可能。これらは別々の形質整列シナリオであり、真の上下限や予測ではない。未観測質量を制約しなければ正の全高FD下限を一般には保証できない。

## 4. 数理的な接続：平均化で消えるFDの厳密な分解

固定した種重み w_s（和1）と形質ベクトル x_s、種ごとの規格化層配分 Q_{sz}（各種で和1）とする。各層の重み W_z=sum_s w_s Q_{sz}、形質和 A_z=sum_s w_s Q_{sz} x_s、条件付き平均 mu_z=A_z/W_z、全体平均 mu=sum_s w_s x_s、総形質分散 gamma=sum_s w_s ||x_s-mu||^2 >0。空層では W_z=0、W_z mu_z=0 とする。

層間FD割合は
B(Q)/gamma = [sum_z W_z ||mu_z||^2 - ||mu||^2]/gamma.

Q が森林文脈の確率変数なら、bar W_z=E W_z, bar A_z=E A_z, tilde mu_z=bar A_z/bar W_z と書ける。bar W_z=0 の層はゼロ寄与。すると

E[B(Q)] - B(E Q)
 = sum_z { E[W_z ||mu_z||^2] - bar W_z ||tilde mu_z||^2 }
 = sum_z E[ W_z ||mu_z - tilde mu_z||^2 ] >= 0.

最後の等号は E[W_z mu_z]=bar W_z tilde mu_z から展開して得られる。gammaで割れば、FD割合の差は層内平均形質が文脈間で動く成分に等しい。等号成立は、各層に重みがある文脈において層平均形質が一定の場合に限る。

重要な区別：
1. 固定種重みと固定形質、共通層空間、二乗ユークリッド型の分散分解に対する恒等式。任意の距離FDや変動する種重みへの無条件の一般化はしない。
2. 観測配分pから努力・幅を補正してqに変換するgは非線形。恒等式のB(E Q)はB(g(E p))とは異なる。V5では前者を比較し、後者も別に保存。
3. V5の期待FD−平均配分FDは骨格約7.20 pp、音響約6.97 pp。これはモデルの文脈シナリオから計算した差で、実際の環境要因による寄与率ではない。
4. シナリオFDが高くなること自体は数学的に予想される。生物学的な価値は未知森林のFD分布を適切に予測するかによって判定する。音響のCRPS悪化を本文に明記する。

## 5. 立体SDMの位置付け（主結果の応用・境界）

水平側は種プールや分布域スコア、鉛直側は観測演算子に対応する条件付き層配分。現状の実用的なモデルは「種×場所×高さ」の真の占有・密度ではなく、既知名簿・総数に条件付けた相対捕獲配分と、そのシナリオである。
- [MD3D] 53,941 native cells・1,127 parents・28 taxa・8,635,417 supported species-cell-height values/model。0–35mの7層。既存17,007セルを保存した拡張で、新規野外観測なし。環境外挿フラグ2種がともにクリアなのは7,261セル（新規1,304）。フラグクリアは生物学的妥当性を保証しない。
- [MD4A] 相対検出歪みの仮定K=1.25の下でフラグクリアセルのD3/FL-高さ共分散の正符号が保たれたが、K=1.5でparent-equal 32.60%、K=2で2.25%。K未較正、ゼロ検出や未観測帯を含まない。PFやD5はさらに脆弱。
- [V3A, V4] 実測5森林プロファイルでも変動型の55.66%の質量が名目観測区間外、端の2帯に65.56%。平均高さや全7帯FDの実測とは解釈しない。
- [MD4B–E] 観測方法の応答差、熱画像イベントに対する音響マッチと追跡時間の対応、音響再構成の速度効果の不安定性を示す。高さ別・種別の検出確率の較正にはならない。別の実験・地域から検出比を代入しない。

## 6. 図の構成（最大5図）

Fig.1 概念とデータ：水平種プール、観測された上下層、種重みと形質、固定対変動の区別。異なるデータ名簿・観測演算子・森林数を凡例と表に記載。
Fig.2 実測での機能分化：8森林の骨格−音響の超過FD差、共通13種Amana–Paracou、厳格共通10種の照合。値の符号と支持数を示し、森林構造による説明は行わない。
Fig.3 条件付き捕獲予測：V2bの14森林別損失差とV3の5森林の固定/変動比較。対数損失の異なる応答尺度を同じ軸に混ぜない。平均配分CEの悪化を併記。
Fig.4 FD平均化の恒等式とシナリオ：固定、平均Q、E FD(Q)の比較；U/S/ZのCRPS、音響の不成功を表示。これはモデルから生成した条件付きFD分布。
Fig.5 全高の非同定性：同じ観測確率の2つの全高配分、MD3Dの7層シナリオと支持フラグ。地図は応用例であり検証結果ではない。完全な較正を要する場合は補遺へ移す。

補遺：全森林のサンプル重複・選別、VNV2–6の全ゲートと負結果、CRH1–3、VNV1、PF×植生の厳格保留失敗、元の補償的ニッチ仮説（821対）不支持、観測演算子の数理と再現手順。独立した野外調査の再取得のようには記述しない。

## 7. 分離すべき別の主張と次の一手

[V67] 159種地域の短い分布域群で、距離・方角を条件にした構造環境曝露の記述的超過（樹冠高約20.7%、下層割合約11.5%）は支持。これは分布域とGEDIの物理構造の対応であり、森林内の利用とは別。V68/69の環境条件付き支持不足、V70の共同ゲート停止、V72の形質転移失敗、V75の共分散スクリーン失敗、V79の構造残差スクリーン失敗、V82の分布境界予測失敗を省略しない。独立した構造曝露論文の候補として残すが、本稿で実測FDの環境機構の証拠には使わない。

本稿の次の作業は、新しいデータ取得のために既存地図を増やすことではない。先行研究との比較（森林の鉛直層別、形質による環境フィルター、階層的な観測SDM、FD平均化の文献）を行い、主張を既知の結果から区別する。追加解析を行う場合は、同一方法・同一高度/努力演算子で複数プロットの同時期植生を持つ独立調査が必要。原観測が不足する限り、森林構造回帰・種固有幅・全球地図の再適合を繰り返さない。

## 8. Source ledger

以下は当ターンの個別読取で得た出典固定先（blobが得られたものは併記）。リンク先の原著者データ来歴・制約は各原文に残る。既存統合台帳の全数値を今回独立再計算したわけではない。

- V2: [VNV2_RESULT_20261205.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV2_RESULT_20261205.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `c1360514a47a9a33647574dc01b7edf95a5e8a74`.
- V2b: [VNV2B_RESULT_20261205.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV2B_RESULT_20261205.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `67169dc8c353f57451334db5e3aa9701c07644f0`.
- V3: [VNV3_RESULT_20261205.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV3_RESULT_20261205.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `42a05a71a0642a9ffb576c0639521f82a89ed505`.
- V4: [VNV4_RESULT_20261206.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV4_RESULT_20261206.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `ce5b664c9b4efefabfca19ba197bd9a80bc1f04b`.
- V5: [VNV5_RESULT_20261206.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV5_RESULT_20261206.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `75a1abb7d060699755b77470edda9d1d6100c955`.
- V6: [VNV6_RESULT_20261206.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV6_RESULT_20261206.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `41315c64a52326691bc6a93c8e407b70208c5475`.
- V6a: [VNV6A_RESULT_20261206.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV6A_RESULT_20261206.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `b74739074ab325ac713dafd6e5b64884a42d9d8e`.
- CRH2: [CRH2_RESULT_20261205.json](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/CRH2_RESULT_20261205.json) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `90346517342f4d9cde363fe0ee67db1eec23cd0d`.
- CRH_DECISIONS: [CRH2_DECISION.md](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/CRH2_DECISION.md) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`.
- V1_DECISION: [VNV1_DECISION.md](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV1_DECISION.md) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `7e92ea39e0ea59c52cd8741ee5f45c1b38aec338`.
- V3A_DECISION: [VNV3A_DECISION.md](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV3A_DECISION.md) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `c9799f5ef884a7d97f54478d979c51d857556699`.
- V4_DECISION: [VNV4_DECISION.md](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV4_DECISION.md) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `fb50388895505462508fe401f0f0e5630d40b1a5`.
- V5_DECISION: [VNV5_DECISION.md](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV5_DECISION.md) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `51fa837d9c1c15b2296211f86ee23d85d8410c54`.
- V6_DECISION: [VNV6_DECISION.md](https://github.com/zuizui0223/batter/blob/ecf534908d8a09c90811a6c058a4dc1f116f05b1/prospective/canopy_reference_height/VNV6_DECISION.md) — commit `ecf534908d8a09c90811a6c058a4dc1f116f05b1`, blob `a50eca7ee124430fcd018bebdf4c8ff4e130eb39`.
- LEDGER: [CLAIM_LEDGER.md](https://github.com/zuizui0223/batter/blob/d2c5cd72950225e32e5fd27b936d37399b3d9524/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/integrated_synthesis_20261205/CLAIM_LEDGER.md) — commit `d2c5cd72950225e32e5fd27b936d37399b3d9524`, blob `ecb9c9ce293f7484cbb85ed41cc2de935319cabb`.
- RANK: [RESULTS_JA.md](https://github.com/zuizui0223/batter/blob/d2c5cd72950225e32e5fd27b936d37399b3d9524/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/RESULTS_JA.md) — commit `d2c5cd72950225e32e5fd27b936d37399b3d9524`, blob `ba82685f2c7604738e3cdc82352437c96a757a31`.
- STRATEGY: [RESULTS_JA.md](https://github.com/zuizui0223/batter/blob/d2c5cd72950225e32e5fd27b936d37399b3d9524/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/global_strategy_layers/RESULTS_JA.md) — commit `d2c5cd72950225e32e5fd27b936d37399b3d9524`, blob `4053ea62510eea5cd302e95937722fc24ef385e6`.
- WING: [POSITIVE_RESULTS_JA.md](https://github.com/zuizui0223/batter/blob/d2c5cd72950225e32e5fd27b936d37399b3d9524/prospective/macro_community_fd/wing_call_transfer/POSITIVE_RESULTS_JA.md) — commit `d2c5cd72950225e32e5fd27b936d37399b3d9524`, blob `b24d1355ccafa073bd17a2870b4469c2eafa59c4`.
- PF: [RESULTS_JA.md](https://github.com/zuizui0223/batter/blob/e6fec7cdec5487961d93434900a98308e1044125/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/pair_rank/vegetation/RESULTS_JA.md) — commit `e6fec7cdec5487961d93434900a98308e1044125`, blob `c7b8f66a69d02079fd629db881fe81429079ade6`.
- MD3D: [MD3D_RESULT.md](https://github.com/zuizui0223/batter/blob/b5ab343f92c05533b778a7b61d4b63c6e0f95241/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v3/MD3D_RESULT.md) — commit `b5ab343f92c05533b778a7b61d4b63c6e0f95241`, blob `90aba691445ce0677931eeae85d2e25f5c52b261`.
- MD4A: [RESULT.md](https://github.com/zuizui0223/batter/blob/b5ab343f92c05533b778a7b61d4b63c6e0f95241/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v4/RESULT.md) — commit `b5ab343f92c05533b778a7b61d4b63c6e0f95241`, blob `31f5b07fc951d7a0e69c5b1bee9c54936df09125`.
- MD4B: [MD4B_RESULT.md](https://github.com/zuizui0223/batter/blob/b5ab343f92c05533b778a7b61d4b63c6e0f95241/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v4/MD4B_RESULT.md) — commit `b5ab343f92c05533b778a7b61d4b63c6e0f95241`, blob `eb9d57696f8bbf4c51064449028f52e02fb68822`.
- MD4C: [MD4C_RESULT.md](https://github.com/zuizui0223/batter/blob/b5ab343f92c05533b778a7b61d4b63c6e0f95241/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v4/MD4C_RESULT.md) — commit `b5ab343f92c05533b778a7b61d4b63c6e0f95241`, blob `a75238668d83653165ed0d42bb89a1ac97bcf6e6`.
- MD4D: [MD4D_RESULT.md](https://github.com/zuizui0223/batter/blob/b5ab343f92c05533b778a7b61d4b63c6e0f95241/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v4/MD4D_RESULT.md) — commit `b5ab343f92c05533b778a7b61d4b63c6e0f95241`, blob `d13cada1acd7aa7b0917b0daa3cd516ce0a53fec`.
- MD4E: [MD4E_RESULT.md](https://github.com/zuizui0223/batter/blob/b5ab343f92c05533b778a7b61d4b63c6e0f95241/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v4/MD4E_RESULT.md) — commit `b5ab343f92c05533b778a7b61d4b63c6e0f95241`, blob `fb24c770e07849799b20705e1f2626dc541c4639`.
- V67: [V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json](https://github.com/zuizui0223/batter/blob/bb173dc1f49ed04c43ac42135901f813044c4133/prospective/macro_community_fd/V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json) — commit `bb173dc1f49ed04c43ac42135901f813044c4133`, blob `ceb07ba24bb29fc578f3b4435c3eabedffee1db5`.
- V69: [V69_CELL_MARGINAL_CONTEXT_EXPOSURE_RESULTS.md](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V69_CELL_MARGINAL_CONTEXT_EXPOSURE_RESULTS.md) — commit `385b12eb18c811b281d7ecacd5d9bc940eea1a6c`, blob `e12dfce9e4fdce01ab415bd32eb26be186b41fd2`.
- V70: [V70_OUT_OF_BLOCK_CONTEXT_RESULTS.md](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V70_OUT_OF_BLOCK_CONTEXT_RESULTS.md) — commit `385b12eb18c811b281d7ecacd5d9bc940eea1a6c`, blob `17476b38e1f236c6451ff36daafa754bc388cd22`.
- V72: [V72_TRAIT_OPPORTUNITY_RESULTS.md](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V72_TRAIT_OPPORTUNITY_RESULTS.md) — commit `385b12eb18c811b281d7ecacd5d9bc940eea1a6c`, blob `7a00d81168e1235a675c26a9c35f21ac6b04b271`.
- V75: [V75_JOINT_STRUCTURAL_EXPOSURE_RESULTS.md](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V75_JOINT_STRUCTURAL_EXPOSURE_RESULTS.md) — commit `385b12eb18c811b281d7ecacd5d9bc940eea1a6c`, blob `f2f65e7ccd817f79c955cabc2eac3995eb7612b7`.
- V79: [V79_ORTHOGONAL_ENVIRONMENTAL_BREADTH_RESULTS.md](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V79_ORTHOGONAL_ENVIRONMENTAL_BREADTH_RESULTS.md) — commit `385b12eb18c811b281d7ecacd5d9bc940eea1a6c`, blob `4b8bfca380f7afcf5668a7aed706a2a568c2a498`.
- V82: [V82_MAPPED_BOUNDARY_PROFILE_RESULTS.md](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V82_MAPPED_BOUNDARY_PROFILE_RESULTS.md) — commit `385b12eb18c811b281d7ecacd5d9bc940eea1a6c`, blob `e662e09b1812f35735b3ff0742cb680e2a441661`.
