# V・FD・B系列を通して、何がコウモリの高さニッチについて分かったか

2026年12月4日16時52分（日本時間）の公開先端を固定した。指定されたB41までに加え、点検中に計算結果が公開されたB42を収録した。主系列は **V1–110、FD1–24、B1–42の176段階**。補訂・枝番を親番号へまとめ、欠番はない。各段階の問い、結果、対象、固定した一次資料は[版別の精査表](SERIES_STAGES_JA.md)に示した。

## V　平面の分布図で失われる森林の情報

最も広く再現したのは、**森林の鉛直断面の形が、葉の平均的な高さよりも狭い空間範囲で変わる**ことだった。V97は同じ平均高でも葉がどの高さに集中するかを比較した。V106は保有する1,426種の分布図から基準を満たす4地域673種を採用した。各種の分布域内の変動のうち、同じ約96 km区画内に残る割合は、葉量で重み付けした重心高42.39%、重心をそろえた断面形状61.77%で、差は**19.38ポイント**。当初の名簿にない567種だけで19.80ポイント、6地域732種で18.46ポイントだった。V108では変動全体を分類群・景観・局所に分けても、局所の割合は重心30.43%、形状52.47%だった。V106は種内比率を平均し、V108は階層全体を分解するため、この二組の百分率は併算できない。[V105–106](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V105_V106_EXPANDED_PROFILE_SCALE_RESULTS.md)・[V108](https://github.com/zuizui0223/batter/blob/385b12eb18c811b281d7ecacd5d9bc940eea1a6c/prospective/macro_community_fd/V108_EXPANDED_PROFILE_HIERARCHY_RESULTS.md)

初期系列は、この結果が生物側で何を意味しうるかを限定する。V9–12では、同じ分布図上の食性・採餌層の組成がクレード構成からよく再構成された。V67–71では粗い格子の内側に残る植生差と地理的配置の寄与を検証した。V83–84は分布図を粗く塗り広げる操作だけでも見かけの環境幅が変わることを示した。V98では、植生断面の局所性を未知属で予測する基準に翼・声を加えると二乗誤差が12.2%増え、未知地域と未知属を同時に外すと15.9%増えた。植生の鉛直変動を検出した強さと、その変動をどの種が利用するかを推定した強さは異なる。V103・109は原稿工程、V110は保存入力からの再現工程だった。[初期各版の比較](../macro_inventory_20261203/VERSION_RESULTS_JA.md)・[V98](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_community_fd/V98_PROFILE_SCALE_TRAIT_RESULTS.md)

## FD　垂直方向の機能的多様性をどこまで予測できるか

FD1–3は層内と層間の機能的多様性を分ける計算を作り、実測翼形質245種、5種以上を含む4,537格子、樹冠内16層で計算した。FD10の同じ種名簿・固定高度モデルで、全体の多様性のうち層間に配分された割合は翼9.52%、声3.53%、両者の統合6.76%。FD16では6種のモデル仮定で共通して高値となった330格子のうち、281格子には開発・外部捕獲検証で層別記録のある種が含まれなかった。モデルによる地図の再現性と、野外での裏付けがどこで離れるかを地理的に明示できた。[FD2](https://github.com/zuizui0223/batter/blob/55fc88a54e6b5670f47b4f0c02eb9290dc220ea5/prospective/vertical_fd_sdm/fd2/README.md)・[FD10](https://github.com/zuizui0223/batter/blob/55fc88a54e6b5670f47b4f0c02eb9290dc220ea5/prospective/vertical_fd_sdm/fd10/README.md)・[FD16](https://github.com/zuizui0223/batter/blob/55fc88a54e6b5670f47b4f0c02eb9290dc220ea5/prospective/vertical_fd_sdm/fd16/README.md)

FD21は観測された種対で翼への音響追加を採点した。予測対象は2種の上層・下層の**記録オッズの差**。未知森林での平均二乗誤差は捕獲8森林で5.983→5.215（6/8で改善）、録音5森林で4.799→5.367（2/5で改善）。主比較に両方法で共通する種は0で、属を外すと捕獲での利得も消えた。食性をつないだFD11–15では、地域間で食性予測が崩れる例があり、同じ夜・地点・高さの餌量からコウモリの種別高度を予測する広域検証は成立していない。[FD21](https://github.com/zuizui0223/batter/blob/55fc88a54e6b5670f47b4f0c02eb9290dc220ea5/prospective/vertical_fd_sdm/fd21/results/summary.csv)・[FD14](https://github.com/zuizui0223/batter/blob/55fc88a54e6b5670f47b4f0c02eb9290dc220ea5/prospective/vertical_fd_sdm/fd14/README.md)

FD23では樹冠高を半分にした際、断面全体の圧縮、上部の切り取り等の仮定で、絶対高の層間機能多様性の減少が31.19%、82.28%、91.82%に分かれた。**林冠高の変化量だけから実際の生態的損失を一意に予測することはできない。** FD24は年ごとの12 km GEDI RH98を取得済み。保存配列には167,361格子があり、有効な平均値は2020年135,831、2021年154,098、2022年151,049格子。年別の森林構造を結合できる段階で、固定先端には動物の年別利用の予測成績はない。[FD23](https://github.com/zuizui0223/batter/blob/55fc88a54e6b5670f47b4f0c02eb9290dc220ea5/prospective/vertical_fd_sdm/fd23/README.md)・[FD24取得実行](https://github.com/zuizui0223/batter/actions/runs/47282938783)

## B　森林外の高さ順位と、観測しやすさ

B2で確認したように、上下2層の調査から直接得られる配分の対比は1つである。B9は255種・5,469格子に16相対層の利用シナリオを与えた。2層の野外記録は上下順位の予測を評価できるが、16層の一つひとつの真の生息確率を識別する情報は持たない。FD2とB9は形質名簿・採用条件を異にする。[B2](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B2_INTERVAL_OPERATOR_DECISION.md)・[B9](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B9_RANGE_SCENARIO_DECISION.md)

B24では42種・19景観群の反復333種対について、別の景観でどちらが上層に多く記録されるかの一致率が66.3%。134対では景観群の間で点推定の順位が逆転した。B30は各種の上層対下層の検出オッズがパネル共通の値から1/K〜K倍ずれうると仮定し、種間では最大K²倍のずれを許す感度分析を行った。[B24](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B24_BROAD_TRANSFER_DECISION.md)・[B30](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B30_DETECTION_SENSITIVITY_DECISION.md)

| 仮定したK | 捕獲で一定順位と両立しない対（333対中、点推定） | 録音で一定順位と両立しない対（50対中、公表値の丸めを考慮） |
|---:|---:|---:|
| 1 | 134 | 21 |
| 1.25 | 81 | 14 |
| 1.5 | 47 | 12 |
| 2 | 14 | 5 |
| 3 | 2 | 0 |
| 4 | 0 | 0 |

K=2でも**差の大きさまで一定**とすると、捕獲97/333対、録音22/50対で両立しない。別の感度分析で捕獲計数の保守的な区間を伝播させると、K=1でも確実に逆転すると判定できた対は0だった。この0は、真の逆転がないという推定ではない。B31–38で再生音、目視・熱映像、機上パルス、アレイの軌跡を照合しても、森林ごと・種ごとのKは実測できなかった。B35–36で1個体の速度と機上記録パルスの関連が時刻調整後も残ったことは、観測される声が行動によって変わりうる具体例になる。[B30](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B30_DETECTION_SENSITIVITY_DECISION.md)・[B36](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B36_TIME_CONFOUND_DECISION.md)・[B38](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B38_FIXED_TIME_STATE_DECISION.md)

## B39–42　森林構造と翼の対応はどの空間・分類階層に現れるか

同じ5地域の潜在群集213種、3,282の広域格子、142,370の森林植生断面を使った連続した解析である。

| 版 | 原数表と判定からわかったこと |
|---|---|
| B39 | 樹木の葉の高さ方向の分布と、分布図上の群集の翼多様性との対応は地域間で異なった。分類群内置換を超える広域の効果は確立しなかった。[B39](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B39_MACRO_STRUCTURAL_FUNCTIONAL_DECISION.md) |
| B40 | 葉の高さ分布のエントロピーが高い場所ほど、潜在群集の平均翼縦横比・翼面荷重が低い方向の傾き（−0.670、−0.505）。形質の平均、分散、共分散の10検定は分類群を制約した帰無の採用条件を満たさなかった。[B40](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B40_TRAIT_FILTERING_DECISION.md) |
| B41 | 負の傾きのうち広い側の2空間成分の寄与は縦横比73.28%、翼面荷重80.77%。これは**符号付き傾きの割合**。145の保留区画で、単一のエントロピー説明変数を4成分に分けると予測利得はそれぞれ−0.00442、−0.00621となった。空間尺度×形質の8検定に属内・科内の双方を通ったものは0。[B41](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B41_SPATIAL_SCALE_DECISION.md) |
| B42 | 同じ相関を科・科内の属・属内の種に分解。翼面荷重では各寄与が +0.101、**−0.649**、+0.044で、合計−0.505。科内属間成分は5地域すべてで負、8設定でも負。同じ科・同じ参照種数の属間で置き換えた1,999回の帰無で4検定のmaxT補正後 **p=0.0345**。翼縦横比の属内種間成分は−0.324だったが、種置換の補正後 p=0.1455。[B42の分類別結果](https://github.com/zuizui0223/batter/blob/1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc/prospective/macro_layered_sdm/STAGE_B42_TAXONOMIC_DECOMPOSITION_RESULT.json) |

B42は、森林の葉がどの高さにどれだけ分布するかと、**どのような翼面荷重の属がその地域の種プールを構成するか**が広域で関係するという探索的結果である。B41の空間成分検定とは帰無が異なる。地域・科内で比較を絞ったB42も、同じ213種からの分類学的な分解である。独立調査による再現、枝長を使ったBM/OUの棄却、個体の層選択、適応の因果は別に検証する必要がある。

## 音響から見えた鉛直ニッチと採餌行動

12月4日17時13分の追補。未知森林で成績が良かったのは探索音の**帯域幅と持続時間**で、応答は種ごとの**上層での記録割合**だった。同じ採餌型の2種の**上下順位**を調べたモデルの音響変数はピーク周波数だった。目的変数と音響形質の両方が違うため、後者の結果だけで帯域幅・持続時間の順位予測力は決まらない。

| 問い | 検証結果 |
|---|---|
| 探索音のどの成分が森林外予測に効いたか | 評価森林と評価種を学習から外し、各種5件以上の録音5森林を等重みで採点。翼だけの平均対数損失0.943に対して、帯域幅を加えると0.611、持続時間なら0.711、ピーク周波数なら0.954、3形質すべてで0.592。全形質で5森林とも改善した。種を等重みにした森林平均の偏りの縮小が、二乗誤差改善の80.9%を占めた。最低10記録の4森林では全形質で対数損失が1.166→0.911と改善した一方、種間の上層割合差を予測する平均絶対誤差は33.7→48.9ポイントに増えた。[成分別の森林別数表](../functional_layer_manuscript/acoustic_resource_validation/component_scores.csv) |
| 同じ層に、声の違う種が集まるか | 新熱帯12森林28種。音で同定しない捕獲を使い、森林と層を等重みにしたとき、同層にいた異種間の帯域幅差は、各種と各層の総捕獲数を固定した無作為配分より4.9%大きかった（Holm補正後 p=0.008）。ここでの距離は帯域幅比の絶対対数。20系統樹と体重に従う模擬形質では同程度の差が生じた（p=0.419）。層を捕獲数比例で重み付けすると超過は−1.1%。同じ高さでの音響干渉回避は未確定。[捕獲による同層検定](../../../acoustic_coexistence/RESULTS_JA.md) |
| 同じ採餌型のどちらが上にいるか | 録音7森林・21種・33種対では、系統基準に翼縦横比とピーク周波数を加えた順位一致は59.0→58.7%。捕獲9森林・9種・8種対でも、系統のみ54.6%、樹冠高追加56.5%、翼と声まで加えると54.6%。別のFD21は種対の記録オッズ差を評価し、声の追加は捕獲8森林で改善し、録音5森林で悪化した。この二つの成績を合算することはできない。[同じ採餌型の順位](../../../open_air_macro/same_guild_sdm/RESULTS_JA.md)・[FD21の数表](https://github.com/zuizui0223/batter/blob/f6c34e00c71421472c63d7d8a03fe183b31abf20/prospective/vertical_fd_sdm/fd21/results/summary.csv) |
| 飛ぶ高さと採餌を試みる高さは同じか | 仏領ギアナの緑塔で *Peropteryx kappleri* の通過は下層227件・上層64件、採餌バズは下層0件・上層10件。これは事後に選んだ観測例で、この種単独には塔・時計時間を一致させた層効果を識別できる枠がない。全種の条件付き比較は9枠・3種・5夜。片方の塔で学んだ上下差は他方の塔で両方向とも予測を悪化させた。3景観で直前に音域が重なる他種の活動を加えても、採餌バズの予測が改善した景観間移植は0/6方向。比較できた活動は仏領ギアナの一つの塔の樹冠上に集中した。[層別通過と攻撃試行](../../../acoustic_coexistence/feeding_interactions/bat_sensory_niche/RESULTS_JA.md)・[景観間の移植](../../../acoustic_coexistence/feeding_interactions/RESULTS_JA.md) |
| 発声の種内変動は何を意味するか | オオヤマコウモリ（*Nyctalus aviator*）の1資料で、2,900声・9日のピーク周波数を日単位で外部予測。同時に記録した発声間隔を使うと基準から平均二乗誤差が30.75%低下し、9日すべてで改善した。高さ単独では改善しなかった。記録時の発声間隔を未知地点の入力として使うことはできず、同じ個体を日を越えて識別できる資料でもない。[発声間隔と高度の比較](https://github.com/zuizui0223/batter/blob/d231bd6dbf7f625e4de424f85d3b6463d377b041/prospective/macro_community_fd/AVIATOR_MIXTURE_OPERATOR_DECISION_20261204.md) |
| 同所性と進化的な音響分化は対応するか | 同属種対の地理的な重複とピーク周波数差の関係は、Castroの1,646対とKotilaの507対で傾きが逆向きとなり、両方の区間がゼロを含んだ。両資料には共有種があり、独立な反復とは数えていない。採餌型による違いも科をまたいで確認できなかった。[同属種対](https://github.com/zuizui0223/batter/blob/d231bd6dbf7f625e4de424f85d3b6463d377b041/prospective/macro_community_fd/ACOUSTIC_CONGENERIC_OVERLAP_DECISION_20261204.md)・[戦略別比較](https://github.com/zuizui0223/batter/blob/d231bd6dbf7f625e4de424f85d3b6463d377b041/prospective/macro_community_fd/ACOUSTIC_STRATEGY_INTERACTION_DECISION_20261204.md) |

音響を生かす論文の主応答として、食虫種の**その層を通過した記録に採餌バズが伴う割合**がある。これを層別通過記録数と組み合わせれば、同じ高さを利用する種が、そこで同じように餌を狙っているかを問える。バズは攻撃試行の指標で、餌の種や捕獲成功は示さない。森林・系統群を外しても帯域幅と持続時間がこの割合を予測し、予測力が層別植生・昆虫量によって変わるかが未検定のマクロ仮説である。録音範囲や強度に起因する検出差も、とくに探索音とバズの比較で評価が要る。

FD24は16時52分の点検後に年別の計算結果も公開された。翼・声・食性を統合した固定モデルで、2020年と2022年の樹高を使った条件付き比較まで完了している。コウモリの発声や採餌の年変化を直接照合した段階ではない。[FD24実行結果](https://github.com/zuizui0223/batter/blob/f6c34e00c71421472c63d7d8a03fe183b31abf20/prospective/vertical_fd_sdm/fd24/README.md)

## 生態学的な知見と立体SDMをどうつなぐか

- **同じ採餌型でも森林を越える高さ順位はある。** 他の森林での種対順位は録音75.5%（8森林28対）、捕獲75.6%（5森林24対）一致した。系統のブラウン運動（BM）帰無はこの一致と両立する。翼と声の追加で録音7森林の順位一致は59.0→58.7%、捕獲9森林では系統のみ54.6%、樹冠高追加56.5%、翼・声まで加えると54.6%。一方、捕獲5森林での上下層の**群集平均形質差**は、翼追加で二乗誤差0.189→0.086。どの種が上になるかと、どんな翼をもつ種がその層に集まるかは、実際に異なる予測成績を示した。[種対の検証と二層地図](../MACRO_FINDINGS_AND_PAPER_JA.md)・[群集平均の検証](README_JA.md)
- **平面で似る種のどれに高さが効くかを評価できる。** 新熱帯71種・619セルの二層地図で、*Artibeus lituratus* と *Carollia perspicillata* は重複Dが0.991→0.657、系統に基づく配分が未知10森林中9森林で平面基準を改善した。同じ *A. lituratus* でも相手が *Uroderma bilobatum* なら0.967→0.962、改善0/6森林。重複指標は高さ軸を加えるだけでも低下しうるので、独自性は**同じ森林外予測でこの種対差を確かめたこと**にある。[二層地図と森林別成績](../functional_layer_manuscript/all_pair_layer_transfer/MAP_RESULTS_JA.md)
- **種内利用・音響・進化には異なる観測がある。** 種内の個体を比較した追跡4パネルで個体の高さ利用の反復性が確認されたが、近接個体間の鉛直距離が帰無より大きかったのは *Phyllostomus hastatus* 2023年のパネル（+3.57 m）で、同種2016年では−0.85 mだった。GPS V11では移動履歴が3パネルで未知個体の水平予測を改善し、V15で植生層回避は検出されなかった。これらを別種間の共存事例には加算できない。[種内の鉛直分離](https://github.com/zuizui0223/batter/blob/00db6ec6c41bb57445cd3cfb2b6e923e36c9e4a6/post_freeze_extensions/3d_niche_partition/COUSE_VERTICAL_SEPARATION_RESULT_V1.md)・[GPS V11](https://github.com/zuizui0223/batter/blob/27e5fb480920a6227df9ab3fda2426e7fe2f540b/prospective/gps_3d_transition/V11_ENVIRONMENT_DECISION.md)・[GPS V15](https://github.com/zuizui0223/batter/blob/27e5fb480920a6227df9ab3fda2426e7fe2f540b/prospective/gps_3d_transition/V15_LAYER_DENSITY_DECISION.md)
- **餌・競争・種分化の現在地。** 3層で採集した糞試料の種子からはコウモリの種と餌植物の組がわかるが、採食した高さはわからない。分布・気候が似るほど鉛直で分かれるという全群集予測は13景観89種821対で支持されなかった。気候が似た同所的な捕獲種対679対・16森林では分岐年代倍増につき上層割合差が3.04ポイント大きかった。地域内置換の補正後 p=0.045に対し、属と地域を固定すると p=1.00（入替可能26対）。資源競争、収斂、形質の変化が遺伝子流動を弱めた過程はここから識別できない。[3層の食性資料](https://github.com/zuizui0223/batter/blob/45929440062055f3f41727290a21bd9ba683a11a/prospective/hidden_vertical_fd/SUPI_V10A_TROPHIC_ALLOCATION_DECISION_20261127.md)・[全群集の相補性](../functional_layer_manuscript/niche_complementarity/RESULTS_JA.md)・[分岐年代と鉛直差](../../../age_vertical_separation/RESULTS_JA.md)

**論文の中心質問は「森林の鉛直構造を加えると、平面で重なるコウモリの何を、別の森林でも予測できるのか」**と置ける。野外検証の主応答は種対の高さ順位、比較対象は同じ水平モデル。Vは省かれていた環境量の規模、Bは野外記録から再現する順位と検出上の限界、FDはその差が群集の翼・声・食性の構成に及ぼしうる帰結を与える。B42の科内属間の対応は翼に関する次の検証仮説として位置づけると、適応・生態的種分化の考察をデータが支える範囲で進められる。

## 点検範囲と再確認の手掛かり

固定時点の295ブランチ・103 PRは重複を除く298先端コミット、全6,892パス。全先端のMarkdown・JSON 3,472パス版を読み込み、Gitのblobハッシュを確認した。版ラベルをファイル名・パス・文書の第一見出しで照合し、関連フォルダーの無番号判定・結果も索引に残した。索引は5,068パス、内容差を含め5,284件（Markdown・JSON 3,022件）で、表、スクリプト、設定も含む。資料の種類はファイル名による検索補助で、科学的な採否は版別の本文と原判定を参照する。[239パスグループの索引](series_families.tsv)・[一次資料・固定コミット・判定抜粋の索引](series_sources.tsv.gz)

GPS V1–15、層別SDM V1–4B、hidden vertical FD、資源・行動SDM、洞窟・斜面・音響を含むROOST/AIRSPACEも同番号の別系列として追跡できる。原稿やソフトの版番号も機械索引には現れる。査読や検定の件数には含めない。過去の全コミットや、配布先にのみある全ZIPの再実行までを含む監査ではない。今回、B41はActionsのJSONがGitと一致し、145区画のCSVから地域を等重みにした保留予測の差と広域成分の比率を再計算した。B42は固定JSONから分類成分、符号、置換の補正値を確認した。FD24はActionsの取得記録と格子配列を確認した。過去の採集、測定、原観測は各公表研究の成果で、比較対象の設計・調査間の接続・森林外予測・制約付き帰無との比較が本プロジェクトの独自の成果である。[B41の実行](https://github.com/zuizui0223/batter/actions/runs/47291526660)・[B42の実行](https://github.com/zuizui0223/batter/actions/runs/47292299505)

[16時34分の全先端一覧](refs.tsv)から16時52分の固定時点に変わった参照をすべて示す。参照の追加・削除はなかった。

| 参照 | 16時52分の先端SHA |
|---|---|
| `refs/heads/analysis/acoustic-sister-disparity-20261204` | `dd781462712fd9a59c9d2dc48a92eaeed53784ab` |
| `refs/heads/analysis/wing-call-forest-transfer-20261201` | `cd695f5029821ae944b7b32d554a93b30d9cd14f` |
| `refs/heads/prospective/macro-layered-sdm-20261203` | `1378e8041549d9c3eb8927fb3d85e10d9e9fd3bc` |
| `refs/pull/104/head` | `cd695f5029821ae944b7b32d554a93b30d9cd14f` |
