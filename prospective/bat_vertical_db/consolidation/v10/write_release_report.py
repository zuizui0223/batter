#!/usr/bin/env python3
"""Render a Japanese readback from released statistics; never fit or alter a model."""
from __future__ import annotations
import argparse, csv, json, pathlib

MODE_NAMES = {
    'leave_landscape': '森林を丸ごと保留',
    'leave_landscape_and_panel_species': '森林＋テストパネルの全種キーを保留',
    'leave_landscape_and_panel_genera': '森林＋テストパネルの全属を保留',
}
MODEL_NAMES = {
    'M0': '努力量＋森林間の差',
    'M1': 'M0＋系統・種ごとの違い',
    'M2': 'M1＋翼・音声の5形質',
    'M3': 'M2＋GEDI葉群重心',
    'M4': 'M3＋第5指比×葉群重心',
}
PARAM_NAMES = {
    'beta[log_FL]': '前腕長（対数）',
    'beta[log_LD3_FL]': '第3指／前腕長（対数）',
    'beta[log_LD5_FL]': '第5指／前腕長（対数）',
    'beta[log_AR]': '翼アスペクト比（対数）',
    'beta[log_PF]': 'ピーク周波数（対数）',
    'gamma': '葉群重心',
    'delta': '第5指比×葉群重心',
}

def table(headers, rows):
    return '\n'.join(['| ' + ' | '.join(headers) + ' |', '| ' + ' | '.join(['---']*len(headers)) + ' |'] + ['| '+' | '.join(map(str,r))+' |' for r in rows])

def fmt(x, n=3):
    return f'{float(x):.{n}f}'

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--result-dir',type=pathlib.Path,required=True)
    ap.add_argument('--output',type=pathlib.Path,required=True)
    ap.add_argument('--interpretation',type=pathlib.Path)
    a=ap.parse_args(); p=a.result_dir
    s=json.loads((p/'summary.json').read_text())
    e=json.loads((p/'execution_receipt.json').read_text())
    params=list(csv.DictReader((p/'parameter_summary.csv').open()))
    cv=list(csv.DictReader((p/'row_predictions.csv').open()))
    lines=['# BatVerticalDB v10：捕獲カウントモデルと保留景観での比較',
           '', '更新日：2026年12月14日（日本時間）。対象は、v0.9で固定した99組・29分類キー・9森林の開発用コホート。', '',
           '**解析の位置づけ：既に結果を見たことのある公開観測を使う、回顧的な開発解析。新規に取得した独立検証データは0件。**', '',
           '## 1. 完了状況', '',
           f'採点状態：`{s["status"]}`。全データへの適合が完了したモデルは '+', '.join(s['full_fit']['diagnostic_passed_models'])+'。', '',
           'M0〜M4は同じ観測、同じ努力量補正、同じ事前分布系列で比較した。各保留条件で予定した全モデル・全適格foldの推定診断が通るまで、集約したモデル比較は公開しない。', '']
    status_rows=[]
    for mode,name in MODE_NAMES.items():
        q=s['retrospective_cv'][mode]
        status_rows.append([name, q['expected_supported_landscapes'],q['expected_supported_panel_folds'],'完了' if q['complete'] else '未完了：集約比較を保留'])
    lines.extend([table(['検証条件','森林数','パネルfold数','状態'],status_rows),''])
    n=e['counts']; d=e['worst_final_diagnostics']
    lines.extend([f'実行記録：予定{n["expected"]}fit中、完了{n["completed"]}、最終診断合格{n["passed"]}、最終診断不合格{n["failed"]}、未到着{n["missing"]}、整合性違反{n["invalid"]}。規定の再推定を使ったfitは{n["repaired"]}件（うち合格{n["successful_repairs"]}件）。', '',
                  f'完了fitの最終診断：最大R-hat {fmt(d["max_rhat"],4)}、最小bulk ESS {fmt(d["min_bulk_ess"],1)}、最小tail ESS {fmt(d["min_tail_ess"],1)}、最小BFMI {fmt(d["min_bfmi"])}、発散合計{d["total_divergences"]}、最大ツリー深度への到達{d["total_max_treedepth_hits"]}。', ''])
    if a.interpretation:
        lines.extend(['## 2. 結果の読み方','',a.interpretation.read_text().strip(),''])
    else:
        lines.extend(['## 2. 結果の読み方','','以下は出力値の読み戻し。生態学的な解釈は、保留予測の完了状況と不確実性を併せて判断する。',''])
    lines.extend(['## 3. 保留データでのモデル比較','',
        '主指標は、観測された上層捕獲数の**対数予測スコア**（大きいほど良い）。副指標は上層捕獲割合の平均絶対誤差（MAE；小さいほど良い）。MAE×100は割合の誤差を百分率点で表す。', '',
        '各行をパネル内で平均し、同一森林のパネルを平均した後、森林間を等重みで平均した。Madre Selvaの3パネルは独立した3森林として数えていない。異なる検証条件は評価する森林・分類群が異なるため、条件間のスコア水準を直接比較しない。',''])
    for mode,name in MODE_NAMES.items():
        q=s['retrospective_cv'][mode]
        lines.extend(['### '+name,''])
        if not q['complete']:
            lines.extend(['予定した全foldがそろっていないため、集約スコアと順位は保留。','']);continue
        ids={r['pair_id'] for r in cv if r['kind']=='cv' and r['model']=='M0' and r['mode']==mode}
        lines.extend([f'対象：{len(ids)}組、{len(q["landscapes"])}森林。',''])
        rows=[]
        for m,v in q['model_scores'].items():
            rows.append([m,MODEL_NAMES[m],fmt(v['log_predictive_density']),fmt(v['absolute_fraction_error']),fmt(v['absolute_fraction_error']*100,1)])
        lines.extend([table(['モデル','含まれる情報','対数予測スコア','MAE','誤差（百分率点）'],rows),''])
        rows=[]
        for c in q['comparisons']:
            d=c['logscore_gain'];z=c['absolute_fraction_error_reduction']
            rows.append([c['added_model']+'−'+c['previous_model'],fmt(d['mean'],4),f'{fmt(d["descriptive_paired_bootstrap_lower_95"],4)} ～ {fmt(d["descriptive_paired_bootstrap_upper_95"],4)}',f'{d["positive_landscapes"]}/{d["landscapes"]}',f'{fmt(d["delete_one_landscape_mean_min"],4)} ～ {fmt(d["delete_one_landscape_mean_max"],4)}',fmt(z['mean']*100,2)])
        lines.extend([table(['追加比較','平均スコア増分','記述的95%区間','改善した森林','1森林ずつ除いた平均増分','MAE減少（百分率点）'],rows),''])
    lines.extend(['増分が正なら追加モデルに有利。95%区間は森林を単位とする10,000回の対応付き再標本化による**記述的区間**で、少数森林・重複する訓練セット・既観測データという制約を伴う。独立な確認検定として扱わない。','',
        '## 4. 全データを使った形質係数','',
        '以下は全99組に適合した事後分布の中央値［95%等裾信用区間］。各形質は種キー単位、森林変数は森林単位で標準化した。係数の単位は、他の項を一定としたときの条件付き対数オッズ変化／1標準偏差。M4の主効果は交互作用の相手が標準化平均0の場合を表す。保留予測の成績とは別の結果である。',''])
    rows=[]
    lookup={(r['model'],r['parameter']):r for r in params}
    for key,name in PARAM_NAMES.items():
        row=[name]
        for m in ['M2','M4']:
            r=lookup.get((m,key))
            row.append('—' if r is None else f'{fmt(r["median"])} ［{fmt(r["lower_95"])}, {fmt(r["upper_95"])}］')
        rows.append(row)
    lines.extend([table(['項','M2','M4'],rows),'',
        '第5指比はアスペクト比と強く相関する（29キーでr=−0.804）。第3指比・第5指比の係数は、相関する形質を同時に含めた条件付きの対応として解釈する。各指の独立した因果効果、飛行コスト、あるいはAR/PFの生態的重要性の有無を確定するものではない。','',
        '## 5. 観測モデル・計算・検証の定義','',
        '上層カウントU、上下合計N=U+Lについて、U|Nをベータ二項分布で扱った。logit(p)にlog(E上層/E下層)をオフセットとして加え、標本努力量比を明示的に調整した。ゼロカウントに擬似カウントを加えていない。', '',
        'M1以降は系統共分散に従う種効果と独立な種効果を併用し、M2以降はlog(前腕長)、log(第3指/前腕長)、log(第5指/前腕長)、log(AR)、log(PF)をすべて含めた。M4は第5指比×葉群重心という1つの交互作用を追加した。','',
        '森林だけを保留する条件では、99組中92組の種キーが別の訓練森林にも記録されている。したがって主に既知の分類キーの森林間転移を評価する。厳格な種・属保留では、焦点となるテストパネルに含まれる全種キー／全属の記録を、すべての訓練森林から取り除く。その後、訓練パネルあたり2キー以上という固定済み条件を再適用し、単一キーしか残らないパネルを除く。森林だけを保留した結果を、そのまま未知種・未知属への予測性能として解釈しない。','',
        '各保留fitで、応答を使う尤度は訓練行だけに限定した。テスト応答・合計は実装上0に置き換えてマスクし、テスト結果を変えても学習尤度が変わらないことを検証した。標準化も訓練の種キー・森林だけから計算した。未知の森林・種の効果を0に固定せず、対応する事後予測分布で積分し、同じ保留森林の全行には同じ潜在森林効果を共有させた。','',
        '4チェーン、初回1,500 warmup＋1,000保存draw/chain。収束診断に失敗した場合だけ、事前に固定した1回の修復（2,500 warmup＋2,000保存draw/chain、target_accept=0.99）を実行した。モデル・事前分布は変えていない。R-hat<1.01、bulk/tail ESS≥400、発散0、BFMI≥0.3を要求し、失敗試行も記録した。','',
        '全5モデルのfull適合と、28種類の訓練セット×5モデルを区別して保存する。Madre Selvaの森林保留は3つのテストパネルが同じ訓練セットを共有するため、1fitから採点した。ローカル実行で完了した96件と、GitHub Actionsに移した未完了44件の担当を、CIの出力を見る前に固定した。乱数seed・計算関数・データ分割・診断条件は凍結版のままで、成績や診断を見て複数の結果から選択していない。','',
        'ローカルのM0・M1・M4プロセスでは外部からの強制終了（終了コード137）を観測した。原因は利用可能な記録だけでは確定できない。完了して保存されたfitを保持し、未完了fitだけを同じ規定で再開した。これらの実行中断と、収束診断不合格による規定の1回の修復を区別し、execution_events.jsonとfinal_owner_readback_receipt.jsonに記録する。','',
        '全データへの事後予測チェックは、上層ゼロ19組・上層のみ4組などの粗い特徴が再現可能かを確認する。この適合内チェックを予測精度や外部検証として扱わない。既知・未知の種キー／属を分けた保留診断はcv_seen_unseen_diagnostics.csvに収録する。両群は対象種と森林が異なるので、単純な群間優劣の比較には使わない。','',
        '## 6. 主張の範囲と残っている検証','',
        'この解析が予測するのは、各調査で定義された上下2層の**記録された捕獲配分**である。検出補正済みの利用確率、個体数、連続的な飛行高度、3次元の占有確率は推定していない。ベータ二項の過分散項も、未知の再捕獲や網の配置による偏りを特定・除去するものではない。','',
        'GEDI葉群重心は2019–2023年の約12km格子の粗い森林指標であり、調査年や網の直近の空間構造に一致していない。コホートでの葉群重心は約11.42–15.57mに限られる。森林係数や交互作用が不明確でも、一般に森林構造が無関係だとは結論しない。','',
        '分類単位は出典の29 taxon keyを維持した。名前の一致は種概念の確認と同義ではない。独立した未公開のholdoutではなく、過去に閲覧した公開観測の回顧的検証である。','',
        '厳格な種保留ではParacou、属保留ではAmanaとParacouが、固定済みの訓練側の数的条件を満たさないため対象外。条件は結果に応じて緩めていない。これらの未対応条件まで転移を保証しない。','',
        'v0.9で用意した標本数閾値・標本バウチャー数・分類名・出典品質・未確認ゼロなどの感度分析、別コホートの食性比較は、このM0〜M4本体の比較とは別工程である。未実施の感度分析を含めて頑健性が確認されたとは書かない。','',
        '## 7. 再現用ファイルと出典','',
        '- summary.json：全体と検証条件ごとの公開可否、集約スコア、対応したモデル差。',
        '- model_comparison.csv / per_landscape_scores.csv：モデル増分と各森林の値。',
        '- row_predictions.csv / cv_seen_unseen_diagnostics.csv：行単位の予測と既知／未知群の診断。',
        '- parameter_summary.csv / posterior_predictive_checks.json：適合内の係数と事後予測。',
        '- fit_diagnostics.csv / execution_receipt.json：全fit・全試行の診断とハッシュ照合。',
        '- final_owner_readback_receipt.json / execution_events.json：完了済み96件とCI44件の所有元、統合照合、実行中断の記録。',
        '- independent_readback.json / mcse_diagnostic.json：主要な森林保留スコアの独立再計算と、計算による不確実性の補助診断。',
        '- strict_ci_numerical_readback.json / strict_ci_independent_row_predictions.csv：種・属保留のCI計算2 fit・12行と最終スコアとの独立照合。',
        '- fits/：各fitのメタデータと事後標本。',
        '- inputs/：固定した99行、分割表、系統共分散、モデル仕様。',
        '- figures/：係数と、完了した保留条件の比較図（PNG/PDF）。','',
        'モデル実装： [凍結commit 1b42f45](https://github.com/zuizui0223/batter/commit/1b42f45b1b9b3abb39adfa1f899a22f2350eeff8)。実行分割： [commit 7478258](https://github.com/zuizui0223/batter/commit/7478258cc364a5c44f77208ff0e90b3014704080)。設計入力： [v0.9のActions run](https://github.com/zuizui0223/batter/actions/runs/49179304310)。最終読み戻しと採点・図作成コードの版はrelease_manifest.jsonに記録する。',''])
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text('\n'.join(lines)+'\n')
    print(a.output)

if __name__=='__main__':main()
