# DSEL6: saved-loss decomposition

科学的処理は完了。DSEL5の保存済み予測・観測組成から、科別の絶対Hellinger誤差とMATCHED対POOL / SWAPPEDの寄与を計算した記述的な追跡である。主実装の全9設定確認と、独立実装による主解析の完全照合はPASS。新しい予測検証や生態的な原因の特定ではない。

## Result and interpretation

- *P. auritus* 対POOLの主配分ではForficulidae −0.023397395、Tettigoniidae −0.013893787が不利側の上位。悪化分Nに対する割合は20.91%、12.42%。重なり配分ではそれぞれ+0.007375128、+0.001819301に反転する。
- 対象観測0のPhalangiidaeは、主−0.008713285から重なり0へ変わる。これは非ゼロ同士の符号逆転と別である。
- 訓練未検出261カテゴリーの種均等の絶対H²寄与は0.030883991。3学習済み予測は同じ平滑化確率を持ち、両比較寄与は0。うち17カテゴリーは出典辞書にもなく、その区分は261の内数。
- 主解析の独立比較は105,600損失成分・52,800比較寄与と所属・重み・集計・順位・表示値を含み、最大絶対差は5.551115123125783e-17。独立PASSは主解析のみ。

詳細判定は[DECISION.md](DECISION.md)、現在地は[STATE.md](STATE.md)。定義は[PROTOCOL.md](PROTOCOL.md)、固定入力は[config.json](config.json)、一次論文の境界は[SOURCE_CONTEXT_JA.md](SOURCE_CONTEXT_JA.md)。実行コード・仕様・結果の版は、これらを含むコミットにより固定する。配布アーカイブの識別は外部マニフェストに記録する。

## Frozen sequence

DSEL5結果のコミットは `8b5d39e7b61980b9ffbced548cd8015c5bb239f9`。DSEL6仕様は科別集計前に `51c520abc19e7ca01365a724dcaeda8c46caa473` へ固定した。その後、進行担当の簡易プレビューを主実装担当へ共有した。主実装コードSHAは正式CLI実行前の記録であり、全員が科別結果を見る前にコードを固定したとは主張しない。報告値は正式主出力を用い、独立再構成との照合を完了した。

## Reproduction

実行環境：Python 3.12.16、NumPy 2.3.5、pandas 3.1.2。主実装は `analyze_decomposition.py`、SHA256 `b3a2c7c5e28c18552ce1659cd237ae0792d8946b23eccf95abaee262d1950315`。`--inputs` と `--output` は必須。同じディレクトリのPROTOCOL/configを読み、固定SHAを検証する。

実際の作業配置での呼出し：

```bash
python repo_stage/prospective/diet_selection_transfer/dsel6_loss_decomposition/analyze_decomposition.py \
  --inputs dsel5_results \
  --output dsel6_results
```

リポジトリのルートから、配布アーカイブを `DELIVERY` に展開した場合：

```bash
python prospective/diet_selection_transfer/dsel6_loss_decomposition/analyze_decomposition.py \
  --inputs DELIVERY/inputs/dsel5_results \
  --output NEW_OUTPUT
```

13入力は次のとおり。厳密なSHA256・バイト数はconfigに保持し、実装が全件検証する。

| 用途 | ファイル |
| --- | --- |
| 保存ベクトル | predictions.tsv、target_profiles.tsv.gz、source_profiles.tsv.gz |
| 支持・所属 | source_context_support.tsv、target_context_support.tsv |
| 辞書・保存スコア | category_dictionary.tsv、scores.tsv、species_scores.tsv、colony_scores.tsv、summary_scores.tsv、comparisons.tsv |
| 元の設定・結果 | config_executed.json、result.json |

配布アーカイブの `results/` にDSEL6全出力、`review/` に独立詳細、`figures/` にPNG/SVG、`provenance/` に来歴を収録する。独立再構成・比較の呼出しと、独立出力先へ実行スクリプトをコピーする手順は[review/README.md](review/README.md)を参照する。過去のMETHOD_REVIEW.mdは実行時の記録として保持する。再現では新しい出力先を指定する。

## Validation scope

主実装：全9設定、1,816確認項目、最大差7.771561172376096e-16、PASS。独立主解析比較：113確認項目、最大差5.551115123125783e-17、PASS。許容差はいずれも絶対1e-12。検査数は科学的検定数ではない。感度8設定は独立再実装していない。

結果は同じ総損失差の数学的な内訳であり、分類群の選好、資源不足、専門性、検出偏り、個体行動や飛翔高度の原因を特定しない。DSEL5の判定を再検定せず、追加適合・モデル選択・分類や試料の変更を行わない。
