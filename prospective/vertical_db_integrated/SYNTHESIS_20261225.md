# 2026-12-25 の統合解析：入口

コウモリの上下の並びと、骨・声・食べ方・林冠・気温の関係を、森を単位に統合した。すべて既存資料を見た後の探索的な解析で、公開の事前登録はしていない。数字は各フォルダの `RESULT.md` か `README.md` を正とする。

| フォルダ | 問い | 結論 |
|---|---|---|
| [meta_v1](meta_v1/README.md) | 上下の並びは森をまたいで保たれるか。どの形質が対応するか | 並びは保たれる（捕獲 .58、録音 .50）。ヘラコウモリ科の骨 .53、21/23森林。虫食いの声 .48、10/10森林だが補正後は届かない |
| [verify_voice_bone_v1](verify_voice_bone_v1/RESULT.md) | 骨と声は、食べ方・系統・新しい地点でも残るか | **果実食は木の実を食べる種ほど上（.60、21森林、P=.003／系統 .027）**。骨は食性と系統を入れても残る（P=.017、*Phyllostomus* 属に頼る）。声は新しい4地点で開けた空間に対応（.60、P=.015／.029、バイエルンに頼る） |
| [guild_structure_v1](guild_structure_v1/RESULT.md) | 食性グループと森林構造 | 果実食は拾い食いより14/14森林で上。森どうしの樹高・被覆率との関係は見えない |
| [guild_check_v1](guild_check_v1/RESULT.md) | 骨は食性グループの違いだけか | グループの中だけでも .42（P=.012／系統 .053） |
| [temperature_v1](temperature_v1/RESULT.md) | 気温で結果が変わるか | 変わる証拠はない。`voice_bone_v1/rank7/THERMAL.md` の「暖かい森ほど差が縮む」は、気温を地点の標高に直すと弱まる（−3.9→−1.8ポイント/℃、P=.70） |
| [fd_map_v1](fd_map_v1/RESULT.md) | 上層と下層の機能的多様性の地図 | ヘラコウモリ科では下層が高いと推定。全科では差がない |
| [map3d_check](map3d_check/README.md) | 前の立体SDM地図は今のDBと合うか | 新熱帯では合う。旧世界では合うとは言えない |
| [community_map_pilot](community_map_pilot/README.md) | 種が多い所で骨の幅は広がるか | 偶然と区別できない |
| [common_scale_v1](common_scale_v1/README.md) | 共通の尺度の初版 | meta_v1 に置き換えた。リポの肯定結果61項目の仕分け（`results/ledger_mapping.csv`）はここ |

## 途中で直したこと
- 声の統合値の区間は [.37, .57] ではなく [.17, .70]。
- 「声と開けた側 .72」は発見に使ったスイスを含む。除くと .46 で支持されない。
- 「下層のほうが機能的に多様」はヘラコウモリ科に限る。
- `temperature_v1/results/tests.csv` の1・2行目の P は甘い。`slope_test_check.csv` を使う。

## 再計算
`meta_v1/analyse.py` → 各フォルダの `run.py` など（順は各 `RESULT.md`、`fd_map_v1` は `fd.py`→`check_rule.py`→`map_full.py`→`draw.py`）。必要な抜き出しは同梱。DB v9本体が要るのは `meta_v1/build_inputs.py` と `common_scale_v1/more_forests/` だけ（環境変数 `BATTER_DB`）。Python、NumPy、pandas、SciPy、図は matplotlib と pyshp。
