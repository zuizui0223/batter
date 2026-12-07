# コウモリの広域鉛直ニッチDB 第3版

[SQLite第3版をダウンロード](./batter_vertical_db_v3.sqlite.zip) · [今回のマクロ解析結果](./RESULTS_JA.md) · [第2版の調査台帳と用語](../README.md)

2026年12月7日。リポジトリの323本のリモートブランチ（異なる先端321件）のファイル一覧から分布・森林構造・系統・形質・観測のデータを特定し、関連する原表と成果物を照合した。異なるパスは9,802件。全ファイルの内容を再査読した件数ではない。第3版にはv2の全表を保存した。追加の元データは公開研究による。今回新しく作ったのは、全種の分布―系統―形質―植生の照合、現地観測への接続と比較である。

## このDBで使える規模

| 内容 | 実際の単位と収録範囲 | SQLiteの入口 |
|---|---|---|
| 全球分布と系統 | 正の分布格子を持つ1,141種、15,206格子、335,117種×格子。約96.5 km等面積格子。全1,141種を元の種名でPHYLACINEの固定20樹に一致させ、種間距離とブラウン運動相関を収録 | `map_species`, `map_membership`, `map_grid`, `map_phylo`, `grid_geometry` |
| 採餌戦略 | 採餌層と植物・脊椎・無脊椎の3食性割合がある1,035種、300,122種×格子。分割元や名称照合のフラグも保存。v2と重なる154種の採餌層と3割合は単位変換後に一致 | `map_strategy`, `macro_species_support` |
| 翼と音声 | Conennaの元の915種行と出典列。翼縦横比378種、ピーク周波数514種、持続時間509種。分布種に完全一致し両方の値があるのは翼＋ピーク325種。別出典も含む既存の体重・音声・形質表はv2の定義で残る | `conenna_traits`, `traits_long`, `traits_primary` |
| 衛星で実測した森林構造 | 6地域の12 km格子167,361個、0–80 mを5 m刻みにした2,677,776格子×高さ帯。各帯の植生面積密度（PAVD）と観測数を収録。親格子の品質基準を満たす3,774格子に905種、165,284種×格子 | `foliage_native`, `foliage_native_band`, `foliage_parent` |
| 現地の層利用 | 同一条件で上下を比較できる台帳24森林、27パネル、194種名（正の記録193種）、594種×パネル。さらにペルー・San Rafaelの別調査1景観、29原表ラベル×4層、448捕獲を収録。上下二層の比較には従来の24森林を使用 | `layer_counts`, `capture_strata_v3`, `san_rafael_capture` |
| 音響と軌跡 | 元の高さ台帳1,837行を判定・出典付きで収録。うち5森林71行は検出補正のない多高度音響の診断用。仏の太陽光施設・対照地では15,346三次元測位点、29地点ラベル、地点内1,319軌跡、17分類コード | `height_source_ledger`, `array_positions` |

`map_grid` は分布または植生の品質基準に該当する15,213格子を含む。種が分布する15,206格子との差は7格子。親格子の原集計をネイティブ植生から再構成する場合は `parent_id` **と** `region` の両方を使う。南北アメリカの境界の6親格子が複数の地域にまたがる。両キーで親格子の元の観測数159,454と、全3,774格子の植生重心を再現した。残りのネイティブ格子にも観測値がある。

San Rafaelでは0.5–3、3–5.5、5.5–8、8–10.5 mという方法欄の高さと、表の異なる高さ表記の両方を収録した。条件をまとめた4層別の総数は100、153、111、84。3地区の6調査単位が合算され、絶対努力量の記載にも相違がある。網ごとの稼働時間や樹冠調査として使用せず、元の綴り・同定未確定名を保持した。追加したのは既にリポジトリで転記されていた調査のDBへの取り込みである。[出典と照合記録](https://github.com/zuizui0223/batter/blob/e2ad5ddc0f671bf18ce5808e83c07a4174252d3d/prospective/integrated_3d_sdm/U4A_PROTOCOL.md)・[原資料](https://hdl.handle.net/20.500.12737/7998)

仏の三次元測位点には時刻・種コード・受音アレイ基準の相対xyz座標・上下の位置誤差境界・有効なバズ確率を保存した。軌跡は同定個体ではなく、分類コードには種群を含む。公開CSV内の測位点数と論文本体の集計数は異なる。森林の鉛直調査の母数には加えていない。[測位データ](https://doi.org/10.5281/zenodo.10149959)・[調査方法](https://doi.org/10.1111/1365-2664.14555)

## 既存の立体SDMとの関係

- PR #104の71種版は二層の適性を地図化した。11種対はその地図と現地の同じ森林がそろう反復照合の標本数。今回の全森林集計にはこの制約をかけていない。[二層地図と現地の照合](../../el_vertical_niche_turnover/sdm_profile_scale/README.md)
- B9は255種、3,474,355種×12 km森林格子に16帯などの鉛直配分を投影していた。広域に投影した種・格子数と、高度を観測した種数は別に評価する。[B9の固定版](https://github.com/zuizui0223/batter/blob/5c894f538de916cbe6c6b17bc1179a2916c745bc/prospective/macro_layered_sdm/STAGE_B9_RANGE_SCENARIO_DECISION.md)
- MD3Dは28種、53,941格子、7高度帯で、モデルシナリオ当たり8,635,417の有効な種×格子×高さの予測値を持つ。第3版ではこれらの予測数を観測として加算せず、背景に使った植生を種の分布と結合した。今回新たに推定したのは、種の分布内の森林構造と形質の関係である。[MD3Dの固定版](https://github.com/zuizui0223/batter/blob/750b8a854d67cc10ed062632056e91e6f6a4734b/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v3/MD3D_RESULT.md)

## 利用と再現

ZIPを展開すればSQLite単体で問い合わせられる。展開後のSQLite SHA-256は `28e01e4a41abbb4244cefa304a57204d3f98a4d7df4b2a76fe436ebb03151afc`。元のアーカイブ、メンバー、Gitコミット、ファイルハッシュを `macro_sources` に記録した。データ版ごとに異なる採餌割合の単位に注意する（v2は百分率、v3の地図表は0–1）。

```sql
SELECT COUNT(DISTINCT taxon_id) FROM map_membership JOIN foliage_parent USING(parent_id);
SELECT region, COUNT(*) FROM foliage_native GROUP BY region;
SELECT forest, stratum, SUM(count) FROM capture_strata_v3
WHERE forest='SanRafael' GROUP BY forest,stratum;
```

ルートで以下を実行する。公開済みのZIPを使って解析だけを再現する場合は、まず `cache/batter_vertical_db_v3.sqlite` に展開し、2～4番目のPythonコマンドを実行する。元からの構築にはPython、NumPy、pandas、SciPy、Biopython、requests、Gitと認証済みのGitHub CLIを使用した。固定されたGitオブジェクトとActions成果物が手元にない場合はリモートから取得する。Actionsアーカイブの将来の保存期間に依存せずに配布版のDBを利用できる。

```sh
git fetch origin analysis/integrated-3d-sdm-observation-ledger-20261205
python prospective/batter_vertical_db/macro_v3/build.py cache
python prospective/batter_vertical_db/macro_v3/analyse.py cache/batter_vertical_db_v3.sqlite
python prospective/batter_vertical_db/macro_v3/exposure.py cache/batter_vertical_db_v3.sqlite
python prospective/batter_vertical_db/macro_v3/exposure_sensitivity.py cache/batter_vertical_db_v3.sqlite
python prospective/batter_vertical_db/macro_v3/verify.py cache/batter_vertical_db_v3.sqlite cache
```

`verify.py` はv2全テーブルの全行、分布のビット列から独立に計算した種対数、森林植生の親格子集計、4層の捕獲数、現地で比較可能な種対数、別計算による系統回帰係数を照合する。種対の公開CSVはアルファベット順の種名A、Bの差で、正値がAの上層優位を表す。全域の無作為化は戦略ラベルを科内または属内で交換したもので、年代付き系統を使う回帰は植生と翼・声の比較で実施した。

この解析の新しい肯定結果は、検算できた時点で対象数・効果量・感度分析の状況とともにPR #104へ同期する。追加検証で効果が弱まった場合は同じ結果に追記する。
