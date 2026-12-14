# v11：M1→M2感度分析の実行前設計

モデルはまだ適合していない。8コホートすべてでv10の99行・29キー・9森林を数値上の共通母枠として維持し、対象行と学習尤度だけを制限する。カウント・努力量・形質・共分散は変更しない。

| コホート | 組/キー/森林 | F 適格fold/森林 | S 適格fold/森林 | G 適格fold/森林 |
| --- | --- | --- | --- | --- |
| capture_gedi_n10 | 67/26/9 | 11/9 | 9/7 | 9/7 |
| capture_gedi_vouchers2_n5 | 87/25/9 | 11/9 | 10/8 | 9/7 |
| capture_gedi_exact_spelling_n5 | 96/28/9 | 11/9 | 10/8 | 9/7 |
| capture_gedi_exact_no_collision_n5 | 95/27/9 | 11/9 | 10/8 | 9/7 |
| capture_gedi_no_gap_placement_n5 | 91/29/8 | 10/8 | 8/7 | 6/5 |
| capture_gedi_without_madre2012_n5 | 82/29/9 | 9/9 | 8/8 | 7/7 |
| capture_gedi_no_unverified_zero_n5 | 76/26/8 | 10/8 | 10/8 | 7/5 |
| capture_gedi_no_nominal_amana_n5 | 82/27/8 | 10/8 | 8/7 | 6/5 |

候補249パネルfoldのうち218適格・31不適格。完全一致する学習IDで統合すると191ジョブ：6ジョブ（M1/M2の12fit）はv10の保存済み予測を再利用し、185ジョブ（370fit）は新規計算。再利用は両モデルの既存NPZが必要な全テスト行を含む場合だけ。所有元を新規結果を見る前に固定した。

n10・vouchers2の66foldは、元のv09と学習・テストID、支援条件、除外理由、標準化値まで一致した（最大数値差0）。30foldではテストパネルの分類群が減ったため、元のstrict core foldより学習行が復活する。追加・削除IDを各foldに保存した。

## Amanaの扱い

capture_gedi_no_nominal_amana_n5はv09に名前付きロスターがなかった。v09のplanned nominal-source sensitivityを、v11適合前に固定ledgerのcapture Amana（nominal_net_number、3/10 nets）へ具体化した。82組・27キー・8森林。Madre Selva 2012のscheduled effortはこの除外に含めない。原典ledger SHA256: b64a07f918859a4dba96ad0229e2d0d007b6cb0e80c947c59dbc6a741835a4aa

## 固定した条件

訓練側は5森林・8キー・5属以上。評価パネルは2キー以上。分類群除外後の訓練パネルも2キー未満を落とす。訓練の一意な種・森林だけで標準化し、定数予測子を報告する。不適格foldは31件すべて残している。

元v10の成績から新規結果を選ぶ処理はない。本体はM1とM2だけ。閾値、事前分布、モデル形式を変更せず、独立した未観測データの追加は0件。
