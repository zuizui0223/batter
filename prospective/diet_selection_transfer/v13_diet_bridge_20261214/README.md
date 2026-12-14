# v13食性結合の差分監査

完成済みv13に追加された捕獲資料が、既存DSEL食性系列との新しい結合を可能にするかを確認した小さな監査記録である。主判定は [DELTA_REVIEW_JA.md](DELTA_REVIEW_JA.md)、入力・出力のハッシュと確認範囲は [v13_delta_receipt.json](v13_delta_receipt.json) を参照。

v12の91捕獲ペアはすべて残り、v13では4森林・18ペアが追加され、計109ペアとなる。24個の種キーは不変で、確認済みDSEL5種との完全一致は0。食性入力は種別の植物食形質、応答は上下層の捕獲配分であり、実測食性・資源・個体高度との直接結合は新たに成立しない。

## 保持した範囲

`audit_v13_delta.py`、日本語判定、レシート、`compact/` のキー一覧、`source/` の小さな凍結資料・出典記録を元バイトのまま保存した。`COPY_MANIFEST.json` にコピー元、サイズ、SHA256を記録している。

491,027,008bytesのZIPは取得・収録していない。v13の元CSVも今回の差分監査では取得していない。圧縮された凍結design manifestの復号とハッシュ、公開Gitの小さな5ファイル、既存v12の種・pair台帳を照合した。配布manifestとpackage receiptは先頭抜粋で、完全ファイルとしては検証していない。

## 再現と固定版

v13の参照コミットは `b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07`、v12は `a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf`。外部参照URLは日本語判定に記載した。このディレクトリの監査コードと結果は、このREADMEを含むコミットに固定される。

保存した監査コードは元の `v13_bridge_delta/` と同階層にある `v12_bridge/compact/v12_taxon_roster.csv`、`v12_bridge/compact/v12_pair_join_keys.csv`、`v12_bridge/dsel_species_roster.tsv` を読む。再実行する場合は元の配置または同じハッシュの入力への対応を再現する。統計モデルや予測スコアは実行せず、結合キーの差分だけを計算する。元CSV全フィールドや元のモデル適合を今回再検証したと解釈しない。
