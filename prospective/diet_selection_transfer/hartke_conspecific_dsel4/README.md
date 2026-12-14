# DSEL4の再現と記録

このディレクトリは、Hartke食性データの同種コロニー間移転を比較したDSEL4のプロトコル、実行コード、コンパクトな結果と独立レビューを記録する。判定は [DECISION.md](DECISION.md)、継続状態は [STATE.md](STATE.md) を参照。科学的計算と独立主解析レビューは完了している。

## 版の固定

- 採点前の新対比・configコミット：`0e9e45c0e23088cf298ab9b3046ce1706d1953fa`。
- 実行コードとコンパクト結果：このREADMEを含むコミットに固定。配布の最終識別子は外部マニフェストを参照。
- 実行コードSHA256：`070a0573a1ea52c613044d36a23b55d7dc072c87619d1a82a0b67d2961e740e6`。
- プロトコルSHA256：`65012dca8d5124c24e4e7582f3637458ca5c5e3178e11e851811fc5c24b4f1bf`。
- config SHA256：`89ea982d1d8fab29477a193b0aa984cd7c6f6605580bcd397383b74da28c89fa`。

プロトコルは新しい対比の採点前に固定したが、DSEL3結果を見た後の既存行列再利用である。独立な事前登録検証や独立フィールド反復とは扱わない。

## 実際に実行したコマンド

実行時の作業ディレクトリは `/workspace/scratch/01c8ab6ba3f4`。`environment.json` の `argv` に記録された引数は以下の通り。

```bash
python repo_stage/prospective/diet_selection_transfer/hartke_conspecific_dsel4/analyze_conspecific.py \
  --source paired_guano/admission \
  --output dsel4_results
```

既存結果を上書きせず再現する場合は、このREADMEを含むコミットのリポジトリルートで、配布データの入力ディレクトリと新規出力先を指定する。

```bash
python prospective/diet_selection_transfer/hartke_conspecific_dsel4/analyze_conspecific.py \
  --source DELIVERY/source \
  --output NEW_OUTPUT
```

`DELIVERY/source` と `NEW_OUTPUT` は実際のディレクトリに置き換える。`--config` と `--protocol` の既定値はスクリプトと同じディレクトリの `config.json` と `PROTOCOL.md`。1回の実行で固定済み8設定をすべて計算する。今回、報告作成のために解析を再実行してはいない。

## 必須入力と環境

入力ディレクトリには次の3ファイルが必要。実行開始時に、各入力がconfigに記録されたSHA256と一致することを検査する。

| 相対パス | SHA256 |
| --- | --- |
| extracted/guano_MT_comm_matrix.csv | df1c605019777cf57f5a874f9bf91351f294e880afa19bad9b22b670c1a6bad2 |
| extracted/community_matrix_metadata.csv | 64cbab28d93aefdfd9b4652c18c549c1d2da19fa09cd1ddc907b8ab90ea831d0 |
| taxonomy_crosswalk.tsv | b369a737a5ef70f0be7baba5f49eefec9a026848b8d9590918e5b76007469050 |

実行環境はPython 3.12.16、NumPy 2.3.5、pandas 3.1.2。リポジトリ内の環境・入力検証は `results/environment.json` と `results/source_receipt.json`、配布アーカイブでは `dsel4_results/environment.json` と `dsel4_results/source_receipt.json` にある。処理済み二値検出行列からの解析で、生シーケンスは再処理していない。元ZIP全体のMD5は未検証で、取得した選択メンバーのCRCと入力SHA256を確認した。

## 配布アーカイブの結果の読み方

| ファイル | 内容 |
| --- | --- |
| dsel4_results/result.json、summary_scores.tsv、comparisons.tsv | 支持数、全体平均、名前を固定した比較対象に対する絶対差・相対差 |
| dsel4_results/scores.tsv、colony_scores.tsv、species_scores.tsv | 対象条件、コロニー、種別の損失 |
| dsel4_results/context_support.tsv、sample_membership.tsv、coverage.tsv | 使用試料と正の検出数、除外前後の検出監査 |
| dsel4_results/folds.tsv、model_donors.tsv、fold_membership.tsv | 対象時点、訓練回、ドナー、重み、所属試料 |
| dsel4_results/predictions.tsv、context_profiles.tsv、fold_donor_centroids.tsv.gz | 観測組成、予測組成、履歴の重心 |

表内で省略したファイル名も同じ `dsel4_results/` 内にある。リポジトリの `results/` はコンパクトな要約を保持し、完全な予測・所属試料表は配布アーカイブに保持する。全出力は8設定×8対象×7予測=448損失、19,016カテゴリー予測行。主解析は335カテゴリー、20共通条件、185 EP、8対象、76対象EP。科辞書は出典全体から固定し、目単位・EP+SP・非餌除外・集計方法などは宣言済み感度設定として保持する。予測値は過去の食性だけに基づき、資源測定を利用・補完しない。

## 独立レビュー

`review/independent_primary_review.py` は主解析コードを読み込まずに固定3入力から主解析を再構成した。`review/compare_main_outputs.py` が主出力と照合し、[review/METHOD_REVIEW.md](review/METHOD_REVIEW.md) と `review/main_comparison_receipt.json` に記録する。

WI第6回の335カテゴリー×7予測、全56主解析損失、28コロニー平均、14種平均、7全体平均、全ドナー・訓練重み・対象/訓練試料を絶対許容誤差1e−12で照合しPASS。レシートの最大数値差は0。範囲は主解析で、7感度設定すべての独立再実装ではない。

独立レビューコードには元の作業領域の入出力パスが固定されている。再生には [review/README.md](review/README.md) の元の配置を別環境に復元する。将来パスを変更する場合は、その変更版を新しいコードとして識別し、実行済みコードの保存物に置き換えない。統計定義・カテゴリー・時点分割・除外規則は維持する。配布アーカイブの独立ベクトルとレシートは `dsel4_review/`、研究入力は `source/` にあり、解析・レビューの実行コードは固定コミットのリポジトリから取得する。

## 出典と解釈の制約

[Hartke et al. (2026)](https://doi.org/10.1002/ece3.73509)、[Zenodo 10.5281/zenodo.17831245](https://doi.org/10.5281/zenodo.17831245)。公開行列と論文の分類群数の差、メタデータの年記載、SPのプール数の差は [PROTOCOL.md](PROTOCOL.md) に保持している。個体識別された蝙蝠の食性や摂食量ではなく、ペレット試料の検出組成である。

SAME対OTHERの主H²は16.6767%改善・4/4コロニーだが、主TVと各試料を先に組成化する設定にはBEの逆転がある。SELF対SAMEの全体13.5464%改善はNPで逆転し、全4コロニー条件は全設定で不成立。最小平均H²のSPECIES_POOLを運用選定に使わない。結果の順位で新しい閾値・除外・設定を追加しない。
