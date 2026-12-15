# BatVerticalDB v16：転用範囲診断の再現手順

このパッケージには、v16 の凍結した診断定義・コード・検証記録・全出力・図・報告書と、入力元の v15 common ZIP を保存しています。**既に観察済みの開発データに対する回顧的診断**です。新しいモデル適合や独立した生態学的検証データの追加は行いません。

最初に `v16/readback/RESULTS_JA.md` を読むと、主診断、反例、順位の数値感度、解釈の制限を確認できます。診断定義は `v16/code/CONTRACT.json`、列仕様は `v16/code/OUTPUT_SCHEMA.json` にあります。

## 1. 展開と保存ファイルの検査

下記は Bash と Python が使える環境で、配布 ZIP のあるディレクトリから実行します。既存の同名ディレクトリがない作業場所を選んでください。

```bash
python -m zipfile -e BatVerticalDB_v16_transfer_diagnostics_20261215.zip release
cd release/BatVerticalDB_v16_transfer_diagnostics
sha256sum -c SHA256SUMS.txt
python -m zipfile -e source/BatVerticalDB_v15_trait_blocks_20261215_common.zip source/unpacked
```

`SHA256SUMS.txt` は全ペイロードと `MANIFEST.json` を検査します。チェックサムファイル自身の SHA と配布 ZIP 全体の SHA・バイト数・メンバー数は、ZIP とともに配布する外部の `PACKAGE_RECEIPT.json` に記録されています。作成時には ZIP の CRC と各メンバーの SHA を書き込み後に読み戻しています。

主な配置は次のとおりです。

| 相対パス | 内容 |
|---|---|
| `v16/code/` | producer、独立 verifier、図・報告書生成、パッケージ作成コード、凍結定義、事前検証記録 |
| `v16/readback/` | 全10 CSV、summary、producer receipt、独立検証記録、日本語報告書 |
| `v16/readback/figures/` | 2図それぞれの PNG・PDF と図の receipt |
| `source/BatVerticalDB_v15_trait_blocks_20261215_common.zip` | 改変していない v15 common 配布物 |
| `MANIFEST.json` | コミット、入出力の SHA、ファイル一覧、パッケージの範囲 |

v15 common ZIP の SHA256 は `9dd17b551a1a31427e718d7b01c4a1f6a190cf9388e90a08361c64febfdacbde`、サイズは `5446791` bytes です。v16 が使う元データ・design manifest・既存 prediction・既存検証 receipt はこの ZIP だけで揃います。v15 の posterior 分冊 ZIP や Stan 実行環境は v16 の再計算に使いません。

v16 の追加ペイロードにはキャッシュや実行ログを含めず、作業環境のローカル絶対パスと private なファイル識別子を拒否します。入力の同一性を保持するため、入れ子の v15 ZIP は過去の2件の実行ログを含めてそのまま保存しています。

## 2. Python 環境の準備

作成時の Python は 3.12.16 です。NumPy、pandas、SciPy、Matplotlib の版は同梱の `requirements.txt` に固定されています。パッケージのインストールにはインターネット接続または対応するローカル wheel が必要です。データ・診断計算・独立検証のためのネットワークアクセスは不要です。

```bash
python3.12 -m venv replay_env
replay_env/bin/python -m pip install -r v16/code/requirements.txt
v16_freeze_commit="$(replay_env/bin/python -c "import json; print(json.load(open('MANIFEST.json'))['freeze_commit'])")"
```

`MANIFEST.json` には今回の実行に対応する固定コードの `freeze_commit` と結果公開の `results_commit` を別々に記録しています。以下ではこの実行用コミットを再計算 receipt に引き継ぎます。科学的な診断定義を最初に固定したコミットと、固定後に必要になった数値表記の parser 補正は、同梱の `CONTRACT.json`・freeze 記録・補正 receipt に区別して保存しています。parser 補正によって診断定義や producer の計算は変更しません。

## 3. 診断 producer と独立 verifier を実行

以下のコマンドは配布された `v16/readback/` を保持し、新しい `replay_readback/` に出力します。producer と verifier は既存の出力を上書きしないため、再度実行するときは新しい出力ディレクトリ名を使います。

```bash
replay_env/bin/python v16/code/run_transfer_diagnostics.py \
  --input-dir source/unpacked/BatVerticalDB_v15_trait_blocks/inputs/v13 \
  --design-manifest source/unpacked/BatVerticalDB_v15_trait_blocks/inputs/v15/design_manifest.json \
  --v15-readback-dir source/unpacked/BatVerticalDB_v15_trait_blocks/readback \
  --contract v16/code/CONTRACT.json \
  --out-dir replay_readback \
  --freeze-commit "$v16_freeze_commit"

replay_env/bin/python v16/code/verify_transfer_diagnostics.py \
  --input-dir source/unpacked/BatVerticalDB_v15_trait_blocks/inputs/v13 \
  --design-manifest source/unpacked/BatVerticalDB_v15_trait_blocks/inputs/v15/design_manifest.json \
  --v15-readback-dir source/unpacked/BatVerticalDB_v15_trait_blocks/readback \
  --contract v16/code/CONTRACT.json \
  --readback-dir replay_readback \
  --freeze-commit "$v16_freeze_commit"
```

完了時の status は producer が `COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS`、独立 verifier が `PASS_INDEPENDENT_TRANSFER_DOMAIN_DIAGNOSTICS` です。独立 verifier は producer を import せず、標準ライブラリによる別実装で対象行・training purge・標準化・距離・重み・全出力セルを検査します。数値の絶対許容誤差は `1e-9`、固定した scaler の再構成は `1e-12` です。順位は検証済みの CSV の値で厳密な同順位を扱い、独立再計算した未丸め値の順位感度も記録します。

| CSV | 期待行数 |
|---|---:|
| `row_support.csv` | 255 |
| `cv_predictions.csv` | 3060 |
| `row_contrasts.csv` | 3825 |
| `forest_contrasts.csv` | 525 |
| `model_calibration.csv` | 36 |
| `forest_calibration.csv` | 420 |
| `forest_associations.csv` | 90 |
| `delete_one_forest_associations.csv` | 1050 |
| `group_contributions.csv` | 1680 |
| `score_discordance.csv` | 225 |

`summary.json` と producer receipt の `independent_v16_verification` は producer 実行時点の状態を残しています。そのファイルを後から変更せず、別ファイル `numerical_readback.json` の PASS と SHA の接続で独立検証完了を確認します。

## 4. 図と日本語報告書を再生成

独立 PASS がない場合、図・報告書の生成は停止します。

```bash
replay_env/bin/python v16/code/plot_transfer_diagnostics.py \
  --readback-dir replay_readback

replay_env/bin/python v16/code/build_result_report.py \
  --readback-dir replay_readback \
  --freeze-commit "$v16_freeze_commit"
```

報告書は `replay_readback/RESULTS_JA.md`、図は `replay_readback/figures/` に生成されます。全19 taxon keys とすべての delete-one-forest 結果を保持します。主診断は forest＋genus holdout における TD−D の log-score gain と6特徴の最近傍距離の森林平均相関です。3つの effort 仮定は同じデータの感度分析として扱い、有意性検定や新しい信頼区間は計算しません。

配布物の保存バイトは SHA で厳密に検査します。一方、再実行で作られる receipt の実行日時・runtime情報や図の生成環境は変わり得ます。再実行の検証は独立 verifier の全セル比較と明示された数値許容差で行い、生成日時を含む全ファイルのバイト一致を意味しません。

## 5. 結果一式をパッケージ化する場合

`build_repro_package.py` の CLI は次の形です。`--v16-dir` はコードを直下に置き、その下に `readback/` がある元リポジトリ形式のディレクトリを指します。`--out-dir` はまだ存在しないディレクトリを指定します。

```bash
python build_repro_package.py \
  --v16-dir V16_SOURCE_DIRECTORY \
  --source-archive SOURCE_DIRECTORY/BatVerticalDB_v15_trait_blocks_20261215_common.zip \
  --out-dir NEW_PACKAGE_DIRECTORY \
  --freeze-commit FULL_40_CHARACTER_FREEZE_COMMIT \
  --results-commit FULL_40_CHARACTER_RESULTS_COMMIT
```

builder は独立 PASS、凍結コード・contract・入力元9点の SHA、canonical な全11出力、図・報告書の完了と各 receipt のリンクを確認します。元 ZIP は改変せず入れ子で保存します。出力は `BatVerticalDB_v16_transfer_diagnostics_20261215.zip` と外部 `PACKAGE_RECEIPT.json` です。結果の内容を再選択・再適合する処理は含みません。
