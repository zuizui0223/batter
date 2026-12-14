#!/usr/bin/env python3
"""Write the Japanese v13 scientific readback from independently checked tables."""
from pathlib import Path
import argparse
import csv
import hashlib
import json

HERE = Path(__file__).resolve().parent
MODES = {
    'leave_landscape': '森林保留',
    'leave_landscape_and_panel_species': '森林＋対象パネルの全種名キーを保留',
    'leave_landscape_and_panel_genera': '森林＋対象パネルの全属を保留',
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--readback-dir', type=Path, required=True)
    ap.add_argument('--result-dir', type=Path, required=True)
    args = ap.parse_args()
    r = args.readback_dir
    read = lambda name: json.loads((r / name).read_text())
    rows = lambda name: list(csv.DictReader((r / name).open()))
    summary = read('summary.json')
    independent = read('numerical_readback.json')
    merge = json.loads((args.result_dir / 'merge_receipt.json').read_text())
    figures = read('figures/figure_receipt.json')
    assert summary['status'] == 'COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV'
    assert independent['passed'] and independent['fits'] == 144
    assert independent['released_prediction_rows'] == 1456
    assert merge['status'] == 'COMPLETE_ALL144_DIAGNOSTICS_PASSED'
    assert len(figures['figures']) == 6
    comparisons = rows('model_comparison.csv')
    matched = rows('matched_model_changes.csv')
    groups = rows('target_group_comparisons.csv')
    local_groups = rows('target_group_per_landscape_comparisons.csv')
    diagnostics = rows('independent_fit_diagnostics.csv')
    genus = 'leave_landscape_and_panel_genera'
    target = next(x for x in comparisons if x['mode'] == genus and x['comparison'] == 'traits_beyond_diet')

    def interval(x, prefix, scale=1, places=3):
        values = [x.get(prefix + s) for s in ('_mean', '_descriptive_paired_bootstrap_lower_95', '_descriptive_paired_bootstrap_upper_95')]
        mean = f'{scale * float(values[0]):+.{places}f}'
        if not values[1] or not values[2]:
            return mean + '（単一森林のため区間なし）'
        return mean + f' [{scale * float(values[1]):+.{places}f}, {scale * float(values[2]):+.{places}f}]'

    mae_table = ['| 評価条件 | 評価組数／森林 | B 基準 | T 形質 | D 食性 | TD 形質＋食性 |',
                 '|---|---:|---:|---:|---:|---:|']
    for mode, label in MODES.items():
        d = summary['retrospective_cv'][mode]
        vals = [100 * d['model_scores'][m]['absolute_fraction_error'] for m in ('B', 'T', 'D', 'TD')]
        mae_table.append(f"| {label} | {d['expected_supported_test_rows']}組／{d['expected_supported_landscapes']}森林 | " + ' | '.join(f'{v:.2f}' for v in vals) + ' |')
    primary_table = ['| 評価条件 | 追加する情報 | 対数予測スコアの改善 [記述的95%区間] | MAE減少・pp [記述的95%区間] |',
                     '|---|---|---:|---:|']
    for x in comparisons:
        if x['role'] == 'primary':
            label = '食性を考慮した形質（D→TD）' if x['comparison'] == 'traits_beyond_diet' else '形質を考慮した食性（T→TD）'
            primary_table.append(f"| {MODES[x['mode']]} | {label} | {interval(x, 'logscore_gain')} | {interval(x, 'absolute_error_reduction', 100, 2)} |")
    all_table = ['| 評価条件 | 比較 | 役割 | 対数スコア改善 [95%区間] | MAE減少・pp [95%区間] |',
                 '|---|---|---|---:|---:|']
    for x in comparisons:
        all_table.append(f"| {MODES[x['mode']]} | {x['previous_model']}→{x['added_model']} | {x['role']} | {interval(x, 'logscore_gain')} | {interval(x, 'absolute_error_reduction', 100, 2)} |")
    matched_table = ['| 同じ旧評価対象 | 組数／森林 | v12のTD MAE | v13のTD MAE | v12−v13：正が改善・pp [95%区間] |',
                     '|---|---:|---:|---:|---:|']
    for x in matched:
        if x['model'] == 'TD':
            matched_table.append(f"| {MODES[x['mode']]} | {x['test_rows']}組／{x['landscapes']}森林 | {100*float(x['v12_mae']):.2f} | {100*float(x['v13_mae']):.2f} | {interval(x, 'absolute_error_reduction', 100, 2)} |")
    added_table = ['| 追加森林 | 追加組数 | 属保留：D→TDのMAE減少・pp | 対数スコア改善 |',
                   '|---|---:|---:|---:|']
    counts = {'Dzibilchaltun': 3, 'Guacharacal': 4, 'Guaribas_SEMA3': 8, 'MorroSaoPedro': 3}
    for x in local_groups:
        if x['target_group'] == 'added_forests' and x['mode'] == genus and x['comparison'] == 'traits_beyond_diet':
            added_table.append(f"| {x['landscape_id']} | {counts[x['landscape_id']]} | {100*float(x['absolute_fraction_error_reduction']):+.2f} | {float(x['logscore_gain']):+.3f} |")
    added = {(x['mode'], x['comparison']): x for x in groups if x['target_group'] == 'added_forests'}
    max_rhat = max(float(x['max_rhat']) for x in diagnostics)
    bulk = min(float(x['min_bulk_ess']) for x in diagnostics)
    tail = min(float(x['min_tail_ess']) for x in diagnostics)
    bfmi = min(float(x['min_bfmi']) for x in diagnostics)
    log_error = independent['numerical_comparison_max_abs_errors']['log_predictive_density']
    text = f'''# BatVerticalDB v13：4森林を加えた形質・食性検証

更新日：2026年12月14日（日本時間）。状態：**全144適合・全予測集計・独立数値照合まで完了**。

## 1. 今回の到達点

**食性を考慮しても、翼・音声の形質は未学習の属の上下捕獲配分を予測する情報を持つ。** 今回の拡張集合で最も明確なのはこの結果である。対象森林と、そのパネルに含まれる全属を他森林からも訓練除外した条件で、DからTDへの変更はMAEを34.46から28.09パーセントポイント（pp）へ下げた。減少量は{interval(target, 'absolute_error_reduction', 100, 2)} pp、主要指標の対数予測スコア改善も{interval(target, 'logscore_gain')}だった。

ただし、**旧対象への絶対精度が一律に向上した結果ではない。** 前回と同じ属保留45組ではTDのMAEが24.70から25.73 ppへ増えた。今回の進展は、評価範囲を広げて形質情報の残り方と森林間の違いを確かめたことであり、追加データによる精度向上とは区別する。

元の91組・9森林から、109組・13森林・15調査パネルへ拡張した。24種名キー・16属は同じで、新しい分類キーは0。ここで1組とは、種名キー×調査パネルの観測された上層・下層の捕獲数の組であり、個体や独立した森林の数ではない。

今回変えたのは、4モデルのどれにも使っていないGEDIの利用可能性を要求する採用条件である。N≥5、出典・分類・努力量・食性・形質の条件を保持し、旧91組の78列、計7,098フィールドは変更0だった。追加4森林の原表112計数セルでは不一致0。これらは既存DBに収録・露出した記録であり、**新規独立holdoutは0**である。設計と出典の詳細は `code/v13/DESIGN_ja.md`、`SOURCE_REVIEW_ja.md`、`PREFIT_READBACK.json` に収録した。

## 2. 拡張集合の4モデル比較

Bは努力量・森林・系統・種名キーの階層を持つ基準モデル、TはBに翼・音声の5形質、DはBに植物食割合、TDは両方を加えたモデルである。5形質は `log_FL, log_LD3_FL, log_LD5_FL, log_AR, log_PF`。食性は果実・花蜜・種子・その他植物食の合計割合で、局所の餌資源量ではない。

上層数Uを総捕獲数Nで条件付けたベータ二項モデルを用い、上／下の努力量比の対数をoffsetに入れた。種・属保留では対象森林の全記録に加え、対象パネルの全種名キーまたは全属を他森林からも除いた。形質と食性は訓練側の一意な種名キーだけで標準化した。45候補foldのうち、事前に固定した最低支持条件を満たす41foldを35訓練集合へまとめ、4モデルを全て新規適合した。AmanaとParacouの種・属モード計4foldは、固定済みの支持条件を満たさないため採点していない。

### 各モデルのMAE

数値は観測された上層捕獲割合と予測平均の差の絶対値で、単位はpp。行→調査パネル→森林の順に平均し、最後に森林を等重みとした。小さいほどよい。

{chr(10).join(mae_table)}

### 予定していた主要比較

対数予測スコアは事後混合ベータ二項分布が実際の上層数に与える対数確率（自然対数）。MAE減少とともに、正の値が追加情報の改善を表す。区間は森林を対応させた1万回の**記述的**bootstrapであり、独立の確認試験や母集団全体への保証ではない。

{chr(10).join(primary_table)}

属保留のD→TDは対数スコアで9/11森林、MAEで10/11森林が改善した。評価森林を1つずつ集計から外しても、平均MAE減少は5.55〜7.63 pp、平均対数スコア改善は0.136〜0.198だった。この操作は集計の偏りを調べるもので、訓練からその森林をさらに除く再適合や努力量の感度解析ではない。

種保留のD→TDは平均MAEを4.54 pp減らしたが、区間は−0.13〜8.33 ppで0を含む。森林保留の改善も小さく、区間が0を含む。したがって、属保留で得た明確な結果を全条件へ一括で広げない。T→TDは拡張集合全体の3条件とも、対数スコア・MAEの区間が0を含んだ。

補助比較も含め、予定した12比較は次のとおり。基準Bから食性Dへの森林保留での改善は、対数スコア+0.009、MAE約0.28 ppという小さな効果である。

{chr(10).join(all_table)}

出力根拠：`readback/summary.json`、`model_comparison.csv`、`per_landscape_scores.csv`、`per_landscape_comparisons.csv`。1,456予測行は4モデルと保留条件を繰り返して数えた行であり、1,456件の新規観測ではない。

## 3. 前回と同じ対象へ揃えた比較

旧版と新版の集約値を、そのまま差し引くと評価対象が変わった影響が混ざる。そのため、旧版でも支持された同じmode・調査パネル・組IDだけを固定して比較した。森林91組／9森林、種55組／7森林、属45組／6森林である。旧／新×4モデルの1,528行を対応付け、モデル自体の変化12件と、モデル間増分の変化12件を全て評価した。

{chr(10).join(matched_table)}

旧属保留45組で、TDのMAEは1.03 pp悪化した（悪化量の記述的区間0.08〜2.16 pp）。対数スコアの変化は+0.00046で区間が0を含む。したがって「追加学習によって旧対象への統合モデルの絶対精度が上がった」とは書けない。Dの旧対象MAEも種・属保留で約0.95 pp悪化している。

一方、同じ旧属対象でのD→TDのMAE改善は、v12の7.42 ppからv13の7.35 ppで、食性に対する形質の相対的な利得はほぼ残った。増分の変化自体は−0.08 pp（区間−0.67〜+0.79 pp）で、強くなったとは確定しない。同じ旧種対象ではD→TDの対数スコア増分の変化が+0.036（区間+0.002〜+0.083）だったが、これは追加学習に対する副解析である。

旧対象だけでのT→TDの平均MAE利得は、森林・種・属とも負だった。拡張集合での結果や追加4森林の結果と合わせ、食性の追加効果が評価する森林の構成によって変わることを明示する。

出力根拠：`matched_model_scores.csv`、`matched_model_changes.csv`、`matched_contrast_changes.csv`、`matched_per_landscape_changes.csv`、`paired_target_status.csv`。旧v12の事後標本は再適合せず、固定7成績ファイルと既存の独立照合receiptをhashで接続した。

## 4. 追加4森林と生態学的な読み方

追加4森林18組だけで見た属保留D→TDのMAE減少は{interval(added[(genus, 'traits_beyond_diet')], 'absolute_error_reduction', 100, 2)} pp、対数スコア改善は{interval(added[(genus, 'traits_beyond_diet')], 'logscore_gain')}だった。両区間は0を含み、森林ごとに方向が異なる。

{chr(10).join(added_table)}

Guacharacalでは形質追加によりMAEが6.13 pp増えた。3森林で改善したことと、この1森林で逆向きになったことを両方残す。追加4森林だけの対照的な結果として、T→TDのMAE減少は種保留+3.06 pp、属保留+4.61 ppで、それぞれの記述的区間は0を上回った。ただし、種・属条件の対数スコア区間は0を含む。森林保留では食性追加の対数スコアとMAEの両方が改善した。これも4森林の部分集合に対する記述である。

拡張で新たに属保留の支持条件を満たした既存BDFFP10組は、旧45組にも追加18組にも混ぜていない。BDFFPのD→TDはMAEを6.87 pp減らし、対数スコアを0.234改善した。単一森林のためbootstrap区間を付けていない。

今回支持される生態学的な読み方は、**粗い食性区分でまとめても、翼・音声の機能形質に分類群を越えて移る予測情報が残る**というものだ。特に属名まで未学習にした条件で残る点が中心になる。これに対し、食性の追加情報は森林の構成に依存し、全体の平均で明確な上乗せがないことから食性を無関係とは扱えない。ここでの食性は植物食という1軸であり、餌の高度分布、局所的な資源量、獲物サイズ、採餌方法を直接表現していない。

対象は**上下層で記録された捕獲配分**である。形質の効果には、実際の空間利用と捕獲されやすさの両方が含まれうる。飛行高度そのもの、検出補正された空間占有、因果的な運動機構は、この比較だけでは分離できない。

出典上の具体的な制約も残る。Guaribasの努力量比は凍結済み6/7を使い、印刷寸法から得られる1と5/7の代替値を保持した。MorroSaoPedroは再捕獲を含む捕獲イベントを用い、初回捕獲数へ入れ替えていない。Dzibilchaltunの再捕獲除外は未確認。Guacharacalの上層は5.4〜8.4 mで、一律に林冠と呼べない。歴史的な種名の概念、調査配置、少数森林、既露出という制約も出典監査に保持している。

一次資料と監査の参照：

- Dzibilchaltun：[Pech-Cancheらの原著](https://revista.ib.unam.mx/index.php/bio/article/view/683)。同じネット寸法・夜数・時間から努力量比1を確認。「72」はnet-hoursではなく設置回数である。
- Guacharacal：[Olayaら2019年の出版社PDF](https://secemu.org/wp-content/uploads/2022/05/Olaya_et_al_2019.pdf)。下層1246、上層890 net-hours、比5/7。再捕獲なしとの本文記述は注記として保持した。
- Guaribas：[Nunesの学位論文](https://repositorio.ufpb.br/jspui/bitstream/tede/4132/1/arquivototal.pdf)。今回は取得本文と既存v06の目視監査を接続しており、原表画像を新たに再取得できたとは扱っていない。
- MorroSaoPedro：[Piresら2013年の出版社ページ](https://periodicos.ufsc.br/index.php/biotemas/article/view/2175-7925.2013v26n4p121)。各層58,320 m²h、比1。捕獲イベントと初回捕獲の区別を保持した。

## 5. 数値検証・再現性・残る検証

144適合（全体4、CV140）は全て同じ固定基準を通過した。30適合で、初回の診断不合格を受けて事前に指定した長い推定へ1回だけ切り替えた。初回を含む診断履歴を保存し、成績による適合選択は行っていない。

| 独立診断 | 最悪値 |
|---|---:|
| 最大R-hat | {max_rhat:.6f} |
| 最小bulk ESS | {bulk:.2f} |
| 最小tail ESS | {tail:.2f} |
| 最小BFMI | {bfmi:.6f} |
| 最終採用適合の発散 | 0 |

別実装で全潜在変数から各適合の109行全ての予測子を再構成し、SciPyで1,456行の対数スコア・平均・誤差を再計算した。予測子の最大絶対差は{independent['max_abs_eta_reconstruction_error']:.3e}、対数スコアは{log_error:.3e}だった。native12比較、旧対象1,528行・24変化比較、追加対象集計の全19出力hashと統計量も一致した。

中央値で折り返した順位の丸めにより、再構成した予測R-hatと記録値には最大約1.49×10⁻⁵の差があった。非folded順位の変化は0で、保存配列と再構成配列の両方が元の診断閾値を通過した。閾値は変更していない。予測カウント区間は保存上下限・包含判定・集計を検査したが、その区間用の乱数drawを独立に再生成したわけではない。

実行中の2つの実装上の停止も保存した。最初のCIはSQLiteの物理bytes照合で全16分割が推定前に停止した。全29テーブル24,619行・全有効セルは一致し、差分は未使用領域と版ヘッダのみだった。固定済み11入力の厳密bytesを配布して再開した。最初の集計は、準備専用のfalse注記をruntimeに誤要求して成績0行で停止した。準備9字段とruntime6字段をそれぞれ厳密照合するよう修正し、数値基準を維持したまま全件の独立照合を通過した。詳細は `INPUT_DELIVERY_DIAGNOSIS.json`、`PREFLIGHT_STOP_RECEIPT.json`、`CODE_FIX_RECEIPT.json` と `results/execution/` にある。

科学設計の凍結commitは `c04516c21bed62f2ea337937d687f321dd8b0918`、成功したCV runは `49261670231`、実行commitは `7ec4acbdf3f599502cdca816209efe7fc3919ff5`。原入力、準備入力、コード、全144事後標本、試行履歴、全比較表、3図のPNG/PDF、独立照合receiptを再現用パッケージに含める。最終パッケージの全メンバーをCRC・SHA256で再読込する。

今回の主目標は完了した。次に区別して検証すべき点は、Guaribasの努力量代替に対する感度と、森林ごとに変わる形質・食性の追加効果である。Guacharacalでの逆方向の結果を含め、結果を見て現行の採否を変更することはしていない。新規独立データ、低捕獲数集合、再捕獲の統一、検出過程や資源の高さ分布は、今回のモデルが新たに解決した項目には含めない。
'''
    report = r / 'RESULTS_JA.md'
    report.write_text(text)
    state = '''# BatVerticalDB v13 現在地

更新：2026年12月14日（日本時間）。主目標：既存4森林18組を加えた109組・13森林で、食性・形質の予測情報を検証する。

## 完了

原入力・出典112セル・旧7098フィールド・45候補foldを固定。全体4＋CV140＝144適合が全て診断を通過（固定修復30、未解決0）。1,456予測行、旧／新対応1,528行、全予定比較、独立数値再構成、3図のPNG/PDFが完成した。

## 結果

属保留でD→TDはMAE34.46→28.09 pp、減少6.38 [2.68,9.79] pp、対数スコア改善0.162 [0.055,0.264]。一方、旧同一45組のTD MAEは24.70→25.73 ppで悪化。追加森林ごとの差もあり、Guacharacalでは形質追加が逆方向。全体の食性追加効果は未確定だが、追加4森林ではMAE改善がみられる。

## 残る検証

今回の主目標は完了。Guaribasの努力量代替、森林別の効果差、検出・再捕獲・資源高さの切り分けは別の感度・機構検証として残る。新規独立holdoutは0。現行採否・モデル・閾値は変更していない。
'''
    (HERE / 'STATE_ja.md').write_text(state)
    source_names = ['summary.json', 'model_comparison.csv', 'matched_model_changes.csv',
                    'matched_contrast_changes.csv', 'target_group_comparisons.csv',
                    'target_group_per_landscape_comparisons.csv', 'independent_fit_diagnostics.csv',
                    'numerical_readback.json', 'figures/figure_receipt.json']
    receipt = dict(status='REPORT_FROM_VERIFIED_COMPLETE_RESULTS', reporter_sha256=sha(Path(__file__)),
                   source_sha256={name: sha(r / name) for name in source_names},
                   report_sha256=sha(report), state_sha256=sha(HERE / 'STATE_ja.md'),
                   no_new_fit_or_score_computation=True)
    (r / 'REPORT_RECEIPT.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(dict(status=receipt['status'], report=str(report), bytes=report.stat().st_size)))


if __name__ == '__main__':
    main()
