# analysis：いま使っている統合解析

コウモリの上下の並びと、骨・声・食べ方・林冠・気温の関係を、森を単位に統合した。すべて既存資料を見た後の探索的な解析で、公開の事前登録はしていない。数字は各フォルダの `RESULT.md` か `README.md` を正とする。
[DB v1.2 の骨・音響の同時解析と7高度層の機能的多様性](voice_bone_v1/joint_open/CURRENT.md)では、42森林版との比較、保留森林での上下差の検証、4形質群の地図、BDFFPの録音重複除去と音響の出典の感度分析を収録。


| フォルダ | 問い | 結論 |
|---|---|---|
| [niche_three_traits_v1](niche_three_traits_v1/RESULT.md) | 翼指比・ピーク周波数・帯域幅の独立寄与とGEDI応答 | BDFFP修正を正式に反映。捕獲中心は翼指比 .227 [.061,.393]、幅・可塑性は未確立。旧 vertical_niche_v1 / gedi_multilayer_expansion_v1 は修正前の履歴 |
| [integrated_v1](integrated_v1/RESULT.md) | 全結果を同じ物差しに置くと何が言えるか | **まとめはここ**。並びは繰り返し、ヘラコウモリ科では指の骨（.53）、虫食いでは声の低さ（.82）に沿う。体重では説明できない |
| [species_share_v1](species_share_v1/RESULT.md) | 高さの違いの何割が種で決まるか | **捕獲で約62%（.44〜.78）**。ヘラコウモリ科ではその41%が指の骨と重なり、体重は0% |
| [trait_food_height_v1](trait_food_height_v1/RESULT.md) | 同じ森の中の高さは餌で決まるか。形質→餌→高さの鎖は成り立つか | 食性の割合だけでは約4%。採餌の型31%、指の骨31%、合わせて44%。鎖の予測は成り立たない |
| [trait_coupling_v1](trait_coupling_v1/RESULT.md) | 骨と声は一緒に変わるか。声の効き方は種群で違うか | 骨と声の結びつきは見えない。種群の差は向きはあるが確定しない |
| [hidden_floors_v1](hidden_floors_v1/RESULT.md) | 地図では同じ森にいる種が、別の階に住んでいるか | **7割の種は上か下の階に偏る。*Artibeus lituratus* は19の森すべてで *Carollia perspicillata* より上。同じ食べ物の組でも31%は高さが3分の1以上離れる** |
| [ground_floor_v1](ground_floor_v1/RESULT.md) | 反響定位をしない果実食コウモリは、森の1階に入れないのか | **旧世界の28種に、下の網を主な場所にする種はほとんどいない（9% 対 47%、P=.0009）。手の形をそろえると差は広がる（+32点）。進化としては1回の比較** |
| [functional_niche_paper_v4](functional_niche_paper_v4/manuscript.md) | 原稿 第4版（日本語、英語の要旨つき） | 主線は「機能的形質からニッチはどこまでわかるか」。先行研究との違いを最初に置いた |
| [how_far_v1](how_far_v1/RESULT.md) | **機能的形質から、ニッチはどこまでわかるか（属を隠して予測、近縁種の分と形質の分を分ける）** | **気候と森の中の高さの違いの約4〜5割。形質が足すのは3〜22ポイント。虫の種類はほとんどわからない。形質だけの主検定は、11軸の補正後は支持されない** |
| [prior_index_check_v1](prior_index_check_v1/RESULT.md) | 一番近い先行研究（Roemerら 2019）のデータと翼の指標を、本研究と比べる | 欧州の塔を除いた5地域でも、低い声の種ほど林冠の上（.79）。あちらの縦横比は指の比とほぼ同じ順位（.95） |
| [trait_niche_map_v1](trait_niche_map_v1/RESULT.md) | **機能的形質は、ニッチのどの軸を表すか（世界、6形質×4領域）** | **声は気候（乾いた土地）と林冠の上、指の比は食べる植物の高さと並ぶ。餌の種類は、どの形質も補正後には表さない** |
| [macro_vertical_food_v1](macro_vertical_food_v1/RESULT.md) | 世界の果実食コウモリで、指の骨は食べる植物の高さと並ぶか | 別々に果実食になった2科で同じ向き（62種 +.57、P=.0003）。オオコウモリ科は21種でまだ弱い |
| [tools_two_niches_v1](tools_two_niches_v1/RESULT.md) | 声と指は、どの虫を食べるかと並ぶか | 並ばない（ヒナコウモリ科61種と36種、主検定4つとも不支持） |
| [two_highs_v1](two_highs_v1/RESULT.md) | 森の中と林冠の上で、高さと並ぶ形質は同じか | 指の比だけがどこでも同じ向き（29/32か所、.48、P=.0003）。声と体の大きさは林冠の上 |
| [three_factors_v1](three_factors_v1/RESULT.md) | 空間利用の変動は、餌の発見・捕獲・資源配置で説明できるか | 一部だけ。林冠の上の虫食いは57%、森の中の虫食いは説明できない。主検定は不支持 |
| [fd_3d_v1](fd_3d_v1/RESULT.md) | 声と指の機能的多様性を、林冠側と地面側に分けた地図は作れるか | 作れる。実際の森での上下の向きを声 13/15、指 15/17 で当てる。上下の差そのものは偶然と区別できない |
| [fd_by_function_v1](fd_by_function_v1/RESULT.md) | 声と指の機能的多様性の世界地図 | 声は世界で描ける（480種）。指は南北アメリカと欧州だけ |
| [tool_roles_v1](tool_roles_v1/RESULT.md) | 高さと並ぶ道具は、餌の見つけ方で切り替わるか | 支持されない |
| [not_obvious_v1](not_obvious_v1/RESULT.md) | 近縁種か体か、翼の重さか形か、隣の種に合わせるか | 翼は重さではなく形。隣の種に合わせる証拠はない |
| [trait_three_niches_v1](trait_three_niches_v1/RESULT.md) | 指の骨と声は、気候・餌・高さのどのニッチを当てるか | 全球153種では気候・餌とも並ぶが科の違いが大きい。気候がほぼ同じ種の中では高さだけ（努力量のわかる森の55種で R² .40、P=.0035。2026-12-30に訂正） |
| [fruit_bat_3d_niche_v1](fruit_bat_3d_niche_v1/RESULT.md) | 果実食ヘラコウモリで、気候（水平）と食べる果実（鉛直）を合わせた立体ニッチを作る | 種の高さの差のうち、果実が39%、気候が0%を説明。系統を考えると中程度の証拠 |
| [finger_roles_v1](finger_roles_v1/RESULT.md) | 第3指と第5指は高さと逆向きに結びつくか。果実食以外でもか | 探索的：ヘラコウモリ科全体（41種、第3指 +.48、第5指 −.48）。非果実食14種の第5指が最も頑健（−.80、未補正 P=.0001、探索的Holm P=.0004）。事前主検定は不支持、他科への一般化は未確立 |
| [shared_plant_bone_v1](shared_plant_bone_v1/RESULT.md) | 同じ植物を食べる果実食の種の間でも骨で高さが違うか | 翼指比は手がかり（系統 P=.057、Holm P=.172）。旧指別検定は無効；訂正後の両指独立効果は未確立 |
| [niche_center_width_v1](niche_center_width_v1/RESULT.md) | 種が持ち運ぶのは中心か、幅か | 中心は保たれる（6森林、P=.015）。幅は決められない。ヘラコウモリ科の種の違いの41%（13〜68）が指の骨と重なる |
| [food_bone_v1](food_bone_v1/RESULT.md) | 骨が似た果実食の種ほど食べる植物が違うか | 支持されない。向きはむしろ逆（−.23、P=.048／系統 .10） |
| [spacing_v1](spacing_v1/RESULT.md) | 同じ森や重なる分布の種は、骨や声が離れているか | 離れている証拠はない。骨の値の粗さを除いても主な結果は残る |
| [displacement_v1](displacement_v1/RESULT.md) | 似た競争相手がいる場所で、同じ種が高さや体をずらすか | ずらす証拠はない（似た相手1種で +0.9ポイント [−1.9, +3.7]）。種はほかの森での高さをそのまま持ち込む（r=.62） |
| [complete_v1](complete_v1/RESULT.md) | 値と森林の漏れを埋めると結果は変わるか | **最新の値はここ**。骨は34森林・103種 .50、ヘラコウモリ科以外でも20森林 .39。木の実 .59（23森林）。鉄塔48基でも狭い声の種ほど高空（.80）。外していた2森林でも並び・骨・木の実が合う |
| [voice_open_v1](voice_open_v1/RESULT.md) | 声は開けた空に出る種を分けるか。録音の届き方だけの見かけではないか | **網と目視だけで .71（5地域29種、P=.0002／系統 .0045）**。開けた土地とは対応しない（.09）。計画した新しい4地域の検定は .38 で系統に届かない（.067） |
| [new_sources_v1](new_sources_v1/RESULT.md) | 保存ファイルから見つかった資料でも結果は同じか | 並びと骨は変わらない。声は .46 から .41 に下がり、系統の基準に届かない。高空では .68〜.80 |
| [all_families_v1](all_families_v1/RESULT.md) | 骨は他の科でも効くか | complete_v1 に置き換えた |
| [meta_v1](meta_v1/README.md) | 上下の並びは森をまたいで保たれるか。どの形質が対応するか | 並びは保たれる（捕獲 .58、録音 .50）。ヘラコウモリ科の骨 .53、21/23森林。虫食いの声 .48、10/10森林だが補正後は届かない |
| [verify_voice_bone_v1](verify_voice_bone_v1/RESULT.md) | 骨と声は、食べ方・系統・新しい地点でも残るか | **果実食は木の実を食べる種ほど上（.60、21森林、P=.003／系統 .027）**。骨は食性と系統を入れても残る（P=.017、*Phyllostomus* 属に頼る）。声は新しい4地点で開けた空間に対応（.60、P=.015／.029、バイエルンに頼る） |
| [guild_structure_v1](guild_structure_v1/RESULT.md) | 食性グループと森林構造 | 果実食は拾い食いより14/14森林で上。森どうしの樹高・被覆率との関係は見えない |
| [guild_check_v1](guild_check_v1/RESULT.md) | 骨は食性グループの違いだけか | グループの中だけでも .42（P=.012／系統 .053） |
| [temperature_v1](temperature_v1/RESULT.md) | 気温で結果が変わるか | 変わる証拠はない。`voice_bone_v1/rank7/THERMAL.md` の「暖かい森ほど差が縮む」は、気温を地点の標高に直すと弱まる（−3.9→−1.8ポイント/℃、P=.70） |
| [fd_map_v1](fd_map_v1/RESULT.md) | 上層と下層の機能的多様性の地図 | ヘラコウモリ科では下層が高いと推定。全科では差がない |
| [map3d_check](map3d_check/README.md) | 前の立体SDM地図は今のDBと合うか | 新熱帯では合う。旧世界では合うとは言えない |
| [community_map_pilot](community_map_pilot/README.md) | 種が多い所で骨の幅は広がるか | 偶然と区別できない |
| [canopy_gap_v1](canopy_gap_v1/RESULT.md) | 狭い声の種は林冠の隙間に多いか | 2森林12種で .76。スイスに頼る |
| [canopy_open_v2](canopy_open_v2/RESULT.md) | 開けた場所との関係は別の地域でも出るか | 声 .60、骨 .68。補正すると .082 で届かない |
| [common_scale_v1](common_scale_v1/README.md) | 共通の尺度の初版 | meta_v1 に置き換えた。リポの肯定結果61項目の仕分け（`results/ledger_mapping.csv`）はここ |

## 途中で直したこと
- 声の統合値の区間は [.37, .57] ではなく [.17, .70]。
- 「声と開けた側 .72」は発見に使ったスイスを含む。除くと .46 で支持されない。
- 「下層のほうが機能的に多様」はヘラコウモリ科に限る。
- `temperature_v1/results/tests.csv` の1・2行目の P は甘い。`slope_test_check.csv` を使う。

## 再計算
`meta_v1/analyse.py` → 各フォルダの `run.py` など（順は各 `RESULT.md`、`fd_map_v1` は `fd.py`→`check_rule.py`→`map_full.py`→`draw.py`）。必要な抜き出しは同梱。いまのデータベースは [database](../database/README.md)。前の版（DB v9）の本体が要るのは `meta_v1/build_inputs.py` と `common_scale_v1/more_forests/` だけ（環境変数 `BATTER_DB`）。Python、NumPy、pandas、SciPy、図は matplotlib と pyshp。

- [形質と保留森林・同属除外の予測検証](trait_transfer_v1/RESULT.md)：音響と翼指比を同一種集合で体重と比較（2026-12-26）。

- [第3指・第5指の分解](digit_decomposition_v1/RESULT.md)：ヘラコウモリ科23森林で逆方向の関係、両指比が保留森林・同属除外の予測で安定（2026-12-26）。

- [採餌ギルド・餌植物共有による骨の感度検証](guild_matched_v1/RESULT.md)：23森林の種対比較、同属同ギルドで形態の対応を確認するが、努力量と種依存性に敏感。餌共有による間隔拡大は未支持（2026-12-26）。

- [鉛直ニッチ中心・幅・重複の三形質同時検証](vertical_niche_v1/RESULT.md)：中心の翼指比を支持、幅・重複の独立効果は未確立。3層以上の努力量補正パネルは4森林（2026-12-26）。

- [GEDI × 音響形質のニッチ応答](gedi_niche_response_v1/RESULT.md)：7森林の中心でピーク周波数×上部密度の候補、同一種・同一種対の変化は未確立。幅・重複はデータ不足（2026-12-26）。
