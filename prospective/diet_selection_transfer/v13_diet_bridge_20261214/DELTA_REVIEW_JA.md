# v13 差分確認：食性・資源データとの新しい結合はなし

確認日：2026-12-14 JST。対象は完成済み v13 の入力定義と結合キーの差分のみ。モデル・スコアの再実行、Git 変更、Library 書き込みは行っていない。

## 判定

**DSEL 5 種と v13 の 24 taxon keys の完全一致は 0。v12 からの新しい分類キーも 0。v13 の追加によって直ちに実行できる実測食性・餌資源との直接結合はない。**

v13 の食性入力は引き続き、既存の機能形質資料から得た種別の植物食割合である。凍結 manifest の食性出典は `archived functional trait source; no local resource measurement` と明示されている。応答も上下層の捕獲記録の配分であり、採食試料・現地の餌量・個体の飛行高度への変更はない。

この判定は v13 の固定入力・モデル設計に対するもの。原著のあらゆる補足的観察に餌情報が存在しないとまでは主張しない。

## v12 から変わった範囲

| 項目 | v12 | v13 |
|---|---:|---:|
| 捕獲ペア | 91 | 109 |
| taxon keys | 24 | 24 |
| 属 | 16 | 16 |
| 森林 | 9 | 13 |
| キャンペーン | 10 | 14 |
| パネル | 11 | 15 |
| 新規独立 holdout | 0 | 0 |

旧 91 個の pair ID がすべて v13 に残り、削除は 0、追加は次の 18 個であることを機械照合した。旧行の全フィールド不変は v13 の設計・確認記録が報告する事項であり、今回この差分監査で全 CSV の再照合はしていない。

| 追加森林 | 追加 pair 数 |
|---|---:|
| Dzibilchaltun | 3 |
| Guacharacal | 4 |
| Guaribas_SEMA3 | 8 |
| MorroSaoPedro | 3 |

変更は 4 モデルで使用していない GEDI の有無という採用条件の解除である。食性定義、形態 5 変数、捕獲数 N≥5、元の出典方針、パネル内の分類キー数条件は保持されている。森林追加を新しい種・新しい実測食性・未見の独立検証データと扱わない。

## 結合判定

| DSEL 種 | v12 完全一致 | v13 完全一致 |
|---|---:|---:|
| Epomophorus gambianus | 0 | 0 |
| Eptesicus fuscus | 0 | 0 |
| Myotis lucifugus | 0 | 0 |
| Plecotus austriacus | 0 | 0 |
| Plecotus auritus | 0 | 0 |

正確な 24 キーと種ごとの追加捕獲ペア数は `compact/v13_taxon_roster.csv`、追加 18 pair は `compact/v13_added_pair_keys.csv`、DSEL 側の出典を保持した照合結果は `compact/dsel_v13_exact_species_join.csv` に保存した。種名を同属の別種へ置換して一致を作っていない。

## 一次情報と確認範囲

- リポジトリ：`zuizui0223/batter`。
- v13 最終 readback commit：`b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07`。
- v13 開始前 commit：`a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf`。先に確認した v12 の最終 commit と一致する。
- `CONTRACT.json` SHA256：`1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd`。
- 凍結 `design_manifest.json` SHA256：`a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92`。42,732 bytes の gzip/base64 配布物をデータとして復号し、実際に一致を確認した。
- v13 入力名：`capture_jdf_diet_n5.csv`。固定 manifest に記載された SHA256 は `ab016a178b06cc3d41632c4f4ee6e5b109562c288751ae8cb6489c279a7db2c8`。今回この CSV 自体は取得していない。

Git から取得した CONTRACT・DESIGN・SOURCE_REVIEW・STATE・圧縮 manifest の全 5 ファイルについて、取得元 Git blob SHA1 とローカルバイトの一致を確認した。CONTRACT・設計文書・出典レビューの SHA256 も固定値と照合した。

新しい release manifest と package receipt は先頭部分を読み、公開済み版の commit と完了状態を特定した。これらは 144 適合の完了を報告しているが、今回その適合や ZIP 内容を再検証していない。491,027,008 bytes の ZIP は取得していない。保存したヘッダーは明示的に抜粋であり、完全 JSON や元ファイルのバイト検証結果として扱わない。

### 固定 commit の参照

- [CONTRACT.json](https://github.com/zuizui0223/batter/blob/b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07/prospective/bat_vertical_db/consolidation/v13/CONTRACT.json)
- [DESIGN_ja.md](https://github.com/zuizui0223/batter/blob/b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07/prospective/bat_vertical_db/consolidation/v13/DESIGN_ja.md)
- [SOURCE_REVIEW_ja.md](https://github.com/zuizui0223/batter/blob/b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07/prospective/bat_vertical_db/consolidation/v13/SOURCE_REVIEW_ja.md)
- [design_manifest.json.gz.b64](https://github.com/zuizui0223/batter/blob/b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07/prospective/bat_vertical_db/consolidation/v13/design_manifest.json.gz.b64)
- [STATE_ja.md](https://github.com/zuizui0223/batter/blob/b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07/prospective/bat_vertical_db/consolidation/v13/STATE_ja.md)

## 再現記録

実行した差分監査コードは `audit_v13_delta.py`、結果・入力ハッシュ・元のファイル ID は `v13_delta_receipt.json` に保存した。既存 v12 の 24 種一覧・91 pair 一覧と DSEL の出典確認済み 5 種一覧だけを再使用し、v12 モデルや元文献の全面再調査は行っていない。主たる食性データ探索をこの v13 更新確認によって変更する必要はない。
