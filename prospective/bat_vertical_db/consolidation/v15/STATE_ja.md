# BatVerticalDB v15 状態

更新：2026-12-15 JST。

1. 完了：科学設計・モデル・比較・独立検証を新推定前に固定。固定commit `bbffca70955b13fd0b794e0f0cc6a8da03dccd66`。
2. 完了：全216 fit（6 full＋210 CV）が診断通過。184件は初回通過、32件は事前固定の長い再試行を使用、全248試行を保存。実行は[run 49424735182](https://github.com/zuizui0223/batter/actions/runs/49424735182)、全30ジョブ成功。
3. 完了：別実装で全216 posterior、2184新規予測、2184固定参照、108新比較、27固定参照比較を照合。`PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES`。行別log score最大差 `4.1478e-13`、符号集計の不一致0、診断閾値・照合許容差の変更0。
4. 完了：[日本語結果報告](readback/RESULTS_JA.md)、全CSV、2図のPNG/PDFを生成・公開。結果commit `05f8fa412e764f276a57653f6fc2610bfcc03dad`。
5. 完了：再現用4 ZIPとmanifest・package receipt・checksumsの計7ファイルを保存し、保存後の全7件のbytes・SHA256も一致。全1,354 memberのCRC・SHA256を確認し、全ZIPは512,000,000 bytes未満。報告書・図5件も含め計12ファイルの保存完了。[公開配送記録](DELIVERY_RECEIPT.json)は `RELEASE_ARCHIVES_VERIFIED_AND_SAVED`。v15実行タスクの残りはない。

主目標：植物食調整後、翼形態・サイズ4指標とPF1指標の条件付き予測情報を検証する。旧D/TDは固定参照。3努力量条件は同じ観測の代替仮定であり独立反復ではない。

主要な結果：属保留の条件付きlog score改善は、W追加とPF追加の両方で3努力量条件すべての記述的95%区間が0を含む。翼形態・サイズを植物食に加えた副次MAEの改善は属保留4.80〜4.98 pp、種保留4.51〜4.67 ppで、全条件の区間が0より上。既存の全5形質TD−D改善は固定参照として保持する。相乗効果や翼／音響の機能的優劣までは主張しない。

独立数値照合receipt SHA256：`9429de23bd899a3bcc4fd7f66f6ee34c73ce67998c5729b8690550c356473795`。
