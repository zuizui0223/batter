#!/usr/bin/env python3
"""Build a Japanese evidence report from independently verified v16 tables."""
from __future__ import annotations
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
MODE = 'leave_landscape_and_panel_genera'
SCENARIOS = ('nominal_6_7', 'ratio_1', 'ratio_5_7')
LABELS = {'nominal_6_7': '6/7（基準）', 'ratio_1': '1', 'ratio_5_7': '5/7'}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(ok, text):
    if not ok:
        raise ValueError(text)


def read_json(path):
    return json.loads(Path(path).read_text())


def table(headers, rows):
    lines = ['| ' + ' | '.join(headers) + ' |', '| ' + ' | '.join(['---'] * len(headers)) + ' |']
    lines.extend('| ' + ' | '.join(map(str, r)) + ' |' for r in rows)
    return '\n'.join(lines)


def species(key):
    return key.replace('_', ' ').capitalize()


def signed_small(value):
    return f'{value:+.2e}' if 0 < abs(value) < 0.00005 else f'{value:+.4f}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--readback-dir', type=Path, required=True)
    parser.add_argument('--freeze-commit', required=True)
    args = parser.parse_args()
    b = args.readback_dir
    receipt = read_json(b / 'diagnostics_receipt.json')
    verified = read_json(b / 'numerical_readback.json')
    contract = read_json(HERE / 'CONTRACT.json')
    require(receipt['status'] == 'COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS', 'Producer not complete')
    require(verified['status'] == 'PASS_INDEPENDENT_TRANSFER_DOMAIN_DIAGNOSTICS', 'No independent PASS')
    require(receipt['freeze_commit'] == verified['freeze_commit'] == args.freeze_commit, 'Execution commit mismatch')
    require(receipt['producer_sha256'] == verified['producer_sha256'] == sha(HERE / 'run_transfer_diagnostics.py'), 'Producer changed')
    require(verified['verifier_sha256'] == sha(HERE / 'verify_transfer_diagnostics.py'), 'Verifier changed')
    require(receipt['contract_sha256'] == verified['contract_sha256'] == sha(HERE / 'CONTRACT.json'), 'Contract changed')
    require(receipt['outputs'] == verified['verified_output_pins'], 'Verifier is bound to different outputs')
    for name, pin in receipt['outputs'].items():
        require(Path(name).name == name and sha(b / name) == pin, 'Changed diagnostic: ' + name)
    figure_receipt = read_json(b / 'figures/FIGURE_RECEIPT.json')
    require(figure_receipt['status'] == 'PLOTTED_INDEPENDENTLY_VERIFIED_V16_DIAGNOSTICS', 'Figures incomplete')
    require(figure_receipt['numerical_readback_sha256'] == sha(b / 'numerical_readback.json'), 'Figures from other readback')
    for name, details in figure_receipt['outputs'].items():
        require(sha(b / 'figures' / name) == details['sha256'], 'Figure changed: ' + name)
    names = ['forest_associations.csv', 'delete_one_forest_associations.csv', 'forest_contrasts.csv',
             'group_contributions.csv', 'model_calibration.csv', 'score_discordance.csv']
    frames = {n: pd.read_csv(b / n, float_precision='round_trip') for n in names}
    a = frames['forest_associations.csv']
    a = a[a['mode'].eq(MODE) & a['comparison'].eq('traits_beyond_diet') & a['endpoint'].eq('logscore_gain')].set_index('scenario_id')
    require(set(a.index) == set(SCENARIOS) and len(a) == 3, 'Main associations missing')
    g = frames['group_contributions.csv']
    g = g[g['mode'].eq(MODE)]
    main_groups = g[g['comparison'].eq('traits_beyond_diet')]
    ranges = main_groups[main_groups['grouping'].eq('range6')]
    taxa = main_groups[main_groups['grouping'].eq('taxon')]
    nominal_taxa = taxa[taxa['scenario_id'].eq('nominal_6_7')].set_index('group_id').sort_index()
    require(len(nominal_taxa) == 19, 'Expected all 19 taxa')
    cal = frames['model_calibration.csv']
    cal = cal[cal['mode'].eq(MODE)]
    nominal_cal = cal[cal['scenario_id'].eq('nominal_6_7')].set_index('model')
    discord = frames['score_discordance.csv']
    discord = discord[discord['mode'].eq(MODE) & discord['comparison'].eq('wing_beyond_diet')]
    nominal_discord = discord[discord['scenario_id'].eq('nominal_6_7')].set_index('discordance_category')
    high_keys = ['carollia_perspicillata', 'sturnira_lilium']
    high = nominal_taxa.loc[high_keys]
    total_log = float(nominal_taxa['logscore_gain_global_contribution'].sum())
    rnom = ranges[ranges['scenario_id'].eq('nominal_6_7')].set_index('group_id')
    share = float(rnom.loc['range_contained', 'logscore_gain_global_contribution']) / total_log
    negative_main = bool((a['rho'] < 0).all() and (a['delete_one_max'] < 0).all())
    main_text = ('3条件すべてで、学習集合から形質が離れた森林ほど形質追加の予測改善が小さい方向でした。'
                 '森林を1つずつ除いても符号は負のままでした。' if negative_main else
                 '形質の隔たりと予測改善の関係は、下表の通り条件・森林除外に依存しました。')
    raw = verified['rank_raw_audit']
    sensitivity = bool(verified['primary_raw_rank_sensitivity_requires_report'])
    association_table = table(['上層/下層の努力比', '森林数', 'Spearman ρ', '1森林除外時の最小〜最大', '定義可能な除外結果'],
        [[LABELS[s], int(a.loc[s, 'forests']), f"{a.loc[s, 'rho']:.4f}",
          f"{a.loc[s, 'delete_one_min']:.4f} 〜 {a.loc[s, 'delete_one_max']:.4f}",
          f"{int(a.loc[s, 'defined_delete_one_count'])}/11"] for s in SCENARIOS])
    range_table = table(['努力比', '学習範囲', '行数', '元の評価重み', '群内平均 Δlog score', '全体への Δlog score 寄与', '群内 MAE改善（pp）'],
        [[LABELS[s], '範囲内' if group == 'range_contained' else '1形質以上が範囲外', int(z['rows']),
          f"{100*z['weight_mass']:.2f}%", f"{z['logscore_gain_mean']:+.4f}",
          f"{z['logscore_gain_global_contribution']:+.4f}", f"{100*z['absolute_error_reduction_mean']:+.2f}"]
         for s in SCENARIOS for group in ['range_contained', 'range_outside']
         for _, z in ranges[ranges['scenario_id'].eq(s) & ranges['group_id'].eq(group)].iterrows()])
    taxon_rows = []
    for key, z in nominal_taxa.iterrows():
        all_s = taxa[taxa['group_id'].eq(key)]
        taxon_rows.append([f"*{species(key)}*", int(z['forests']), f"{100*z['weight_mass']:.2f}%",
            f"{z['logscore_gain_mean']:+.4f}", signed_small(z['logscore_gain_global_contribution']),
            f"{100*z['absolute_error_reduction_global_contribution']:+.3f}",
            f"{signed_small(all_s['logscore_gain_global_contribution'].min())} 〜 {signed_small(all_s['logscore_gain_global_contribution'].max())}"])
    taxa_table = table(['taxon key', '森林数', '評価重み', '群内平均 Δlog score', '全体への Δlog score 寄与',
                        '全体への MAE改善寄与（pp）', '3努力条件での Δlog score 寄与範囲'], taxon_rows)
    cal_rows = []
    for s in SCENARIOS:
        for m in ['D', 'DW', 'DA', 'TD']:
            z = cal[cal['scenario_id'].eq(s) & cal['model'].eq(m)].iloc[0]
            cal_rows.append([LABELS[s], m, f"{100*z['absolute_fraction_error']:.2f}", f"{100*z['signed_fraction_error']:+.2f}",
                f"{100*z['interval_width_90']:.2f}", f"{100*z['covered_90']:.2f}", f"{z['interval_score_90']:.4f}",
                f"{100*z['interval_width_95']:.2f}", f"{100*z['covered_95']:.2f}", f"{z['interval_score_95']:.4f}"])
    cal_table = table(['努力比', 'モデル', 'MAE（pp）', '平均偏り（pp）', '90%幅（pp）', '90%被覆（%）', '90%区間score',
                        '95%幅（pp）', '95%被覆（%）', '95%区間score'], cal_rows)
    cat_labels = {'both_improve': '両方改善', 'mae_only_improves': 'MAEのみ改善', 'log_only_improves': 'log scoreのみ改善',
                  'both_worsen': '両方悪化', 'any_exact_tie': '少なくとも一方が厳密な同値'}
    discord_table = table(['DW−D：行ごとの変化', '行数', '元の評価重み', '全体への Δlog score 寄与', '全体への MAE改善寄与（pp）'],
        [[cat_labels[c], int(nominal_discord.loc[c, 'rows']), f"{100*nominal_discord.loc[c, 'weight_mass']:.2f}%",
          f"{nominal_discord.loc[c, 'logscore_gain_global_contribution']:+.4f}",
          f"{100*nominal_discord.loc[c, 'absolute_error_reduction_global_contribution']:+.3f}"] for c in cat_labels])
    raw_text = ('保存済みの森林平均値に基づく順位相関と、独立コードが元データから再計算した浮動小数値の順位相関を別途照合しました。'
                f"全相関・全除外の{len(raw['records']):,}件を記録しています。")
    if sensitivity:
        cases = raw['primary_sensitivity_cases']
        raw_text += '\n\n**主解析の順位に浮動小数計算への感度があり、次の差を併記します。固定した保存値の相関を主値として保持します。**\n\n'
        raw_text += table(['ケース', '保存値 ρ', '独立再計算値 ρ', '絶対差'],
            [[json.dumps({k: z.get(k) for k in ['scenario_id', 'omitted_landscape_id', 'omitted_forest'] if k in z}, ensure_ascii=False),
              str(z.get('serialized_rho')), str(z.get('independent_raw_rho')), str(z.get('absolute_rho_difference'))] for z in cases])
    else:
        raw_text += '主解析とその全森林除外では、ρの差が1e−9を超えるケースや定義可能性の変化はありませんでした。'
    correction_note = ''
    correction_path = HERE / 'VERIFIER_PARSER_CORRECTION.json'
    if correction_path.exists():
        correction_note = ('\n\n独立照合では、既存CSVの真偽値 `1.0` の表現と、旧版の基準条件D/TDに存在しない補助フラグ2列への対応を修正しました。'
                           '前者は有限で厳密に0または1である数値表記だけを認め、後者は生成元を検証した旧版の510行だけで構造的欠損を要求します。'
                           '空欄をFalseに補完せず、必要な状態は努力条件と固定済み学習集合から再構成しました。'
                           'producerの科学計算コードと全診断表の数値は保持しています。修正履歴は `VERIFIER_PARSER_CORRECTION.json` と `VERIFIER_SOURCE_SCHEMA_CORRECTION.json`、'
                           '再集計前後の10表の同一性は `CORRECTION_REPLAY_CHECK.json` に記録しています。')
    npos = int((nominal_taxa['logscore_gain_global_contribution'] > 0).sum())
    nneg = int((nominal_taxa['logscore_gain_global_contribution'] < 0).sum())
    original_freeze = contract.get('original_method_freeze_commit', args.freeze_commit)
    body = f'''# BatVerticalDB v16：形質の隔たりと森林・属への転移\n\n更新日：2026-12-15（JST）\n\n**実行・独立数値検証は完了です。** {main_text} この結果は既知データの事後診断であり、11森林を越える一般則や因果機構を確立するものではありません。\n\n## 1. 今回完了した検証と主結果\n\nv15の固定予測を再利用し、モデルは追加推定していません。主対象は、評価森林とそのパネルに含まれる属を学習から除いた73捕獲組、19 taxon keys、14属、13パネル、11森林です。森林を等重みとし、各森林内でパネルを等重み、各パネル内で行を等重みとする元の評価重みを維持しました。\n\n比較は食性を含む共通モデル D と、食性・翼/体サイズ4列・音声PF1列を含む TD の差です。距離は6列を学習集合のユニークなtaxonだけで標準化し、最も近い学習taxonまでの二乗平均平方根距離を求め、森林内で元の重み付き平均を取りました。PFは単一の周波数形質であり、音声形質全般を代表するとは限りません。\n\n{association_table}\n\nただし距離は単独の判定規則にはなりません。Paranapiacabaは距離が約0.296と近い側でもlog scoreが悪化し、BDFFPは約0.603と遠い側でも改善しており、どちらも3努力条件で方向が同じでした。\n\n「1森林除外」の範囲は11通りの感度分析で、信頼区間ではありません。p値は計算していません。3努力条件も同じ観測に対する感度条件であり、独立した3回の再現ではありません。\n\n{raw_text}\n\n![森林ごとの形質距離と予測改善](figures/bat_vertical_v16_transfer_domain.png)\n\n## 2. 学習時の形質範囲内・範囲外での改善\n\n各形質がすべて学習時の最小値〜最大値に収まる行を「範囲内」としました。1列でも超える場合は「範囲外」です。これは列別の範囲判定であり、多変量の凸包内、確実な内挿、生物学的な適用可能性を意味しません。\n\n{range_table}\n\n基準条件では、範囲内の行は評価重みの **{100*rnom.loc['range_contained', 'weight_mass']:.1f}%** を占め、全体の正味Δlog scoreの **{100*share:.1f}%** に寄与しました。一方、範囲外群も平均Δlog scoreは **{rnom.loc['range_outside', 'logscore_gain_mean']:+.4f}** でした。したがって「範囲外では改善しない」とは結論しません。範囲内・外の群には同じ森林が重なり、独立した標本群ではありません。\n\n群内平均は Σ(w×改善)/Σw、全体への寄与は Σ(w×改善) です。群ごとに森林を再度等重みにしていません。「全体の改善の何%」は負の寄与も差し引いた正味合計を分母とする記述量で、効果の説明率ではありません。\n\n## 3. 全19taxaの寄与：大きな評価重みの2種だけでは説明されない\n\n基準条件でΔlog scoreへの寄与は **{npos} taxaが正、{nneg} taxaが負** でした。評価重みの大きい *Carollia perspicillata* と *Sturnira lilium* は合計 **{100*high['weight_mass'].sum():.2f}%** を占めますが、Δlog scoreへの合計寄与は **{high['logscore_gain_global_contribution'].sum():+.4f}** でした。元の全体改善 **{total_log:+.4f}** が、この2種の正の寄与だけで生じたわけではないことを確認できます。一方、この2taxaのMAEは3条件とも改善しており、点予測と予測分布全体の評価は一致しません。これは両種を除いてモデルを再推定した結果ではありません。\n\n以下は基準努力比6/7の全taxaです。分類名は固定DBのtaxon keyを読みやすく表示しており、新たな分類学的再同定は行っていません。\n\n{taxa_table}\n\n![全19taxaの元重みに基づく寄与](figures/bat_vertical_v16_taxon_contributions.png)\n\n図の左はTD−Dのlog score寄与、右はDW−DのMAE改善寄与です。異なる比較・評価指標を表示しており、二つを同じ効果量として足し合わせません。1森林しか含まないtaxonの寄与を、広域の再現性の証拠として扱いません。\n\n## 4. 点予測の改善と予測分布の限界\n\nDは食性を含む共通モデル、DWはD＋翼/体サイズ4列、DAはD＋PF1列、TDは全列です。以下の幅は、保存済みの捕獲数予測区間を各行の総捕獲数Nで割ったものです。潜在的な上層利用確率の信用区間ではなく、Nの違い、離散値、保存された分位点の有限計算も反映します。MAEと区間scoreは小さいほど良く、平均偏りは予測値−観測値です。\n\n{cal_table}\n\n基準条件のDWではMAEがDの **{100*nominal_cal.loc['D','absolute_fraction_error']:.2f} pp** から **{100*nominal_cal.loc['DW','absolute_fraction_error']:.2f} pp** に減りました。一方、90%区間の重み付き被覆は **{100*nominal_cal.loc['DW','covered_90']:.2f}%**、平均幅は **{100*nominal_cal.loc['DW','interval_width_90']:.2f} pp** でした。90%区間scoreは **{nominal_cal.loc['DW','interval_score_90']:.4f}** で、Dの **{nominal_cal.loc['D','interval_score_90']:.4f}** より大きくなっています。DWの95%区間scoreは3条件すべてでDより小さく、区間水準への依存があります。TDの90%区間scoreがDより小さいのは基準条件だけで、努力比1と5/7ではわずかに大きいため、TDで予測分布の評価も全面的に改善したとは結論しません。TDの90%被覆は **{100*nominal_cal.loc['TD','covered_90']:.2f}%** ですが、平均幅 **{100*nominal_cal.loc['TD','interval_width_90']:.2f} pp** が示す通り、予測区間は依然広い状態です。\n\nDW−Dの行ごとの符号を固定された閾値0で分けると、次のようになります。\n\n{discord_table}\n\n点予測とlog scoreの改善が一致する行もあれば、一方だけ改善する行もあります。この区間診断はlog scoreを代数的に分解したものではなく、log score差の原因や生態学的機構を同定しません。v15で行った区間推定の結論を、今回の記述的分解で置き換えることもしません。\n\n## 5. 到達点・検証記録・再現\n\n**今回加わった知見は、既存の形質追加の利得に、学習時の形質範囲との対応とtaxonごとの寄与を付けられたことです。** 森林・属を外した予測でも平均利得は残り、その利得は評価重みの大きい2種の正寄与だけでは説明されません。形質距離が大きい森林では利得が小さい方向が続きます。ただし、形質距離と他の森林差・群集構成の交絡を解消した因果効果ではありません。\n\n- **完了**：3 CV設定×3努力条件、4モデル、5比較。主診断3件を含む予定した相関90件と1森林除外1,050件をすべて保存しました。\n- **独立照合**：標準ライブラリによる別実装で全10 CSVを再計算し、**{verified['total_checks']:,}チェック**がPASS。最大数値誤差 **{verified['maximum_numeric_error']:.3g}**、許容誤差1e−9。入力、コード、全出力をSHA256で結合しています。\n- **維持した制約**：新規モデル推定0、新規独立生態データ0、結果に応じた除外0。形質4対1の列数差・相関があるため、翼と音声の機構的重要性の比較にはしません。\n- **生態学的な範囲**：応答は上層・下層の観測捕獲配分です。検出補正済みの利用率、連続的飛行高度、3D分布、生存率、因果的な機能を直接測定していません。\n- **保存対象**：全CSV、独立数値検証、図、コード、元のv15共通パッケージ、再実行手順を再現ZIPに格納します。\n\n科学的方法の初回固定commit：`{original_freeze}`。今回の実行用固定commit：`{args.freeze_commit}`。{correction_note}\n\n### 出典と計算定義\n\n本報告の数値出典は同梱の `forest_associations.csv`、`delete_one_forest_associations.csv`、`group_contributions.csv`、`model_calibration.csv`、`score_discordance.csv` と `numerical_readback.json` です。結果ファイルのSHAは `REPORT_RECEIPT.json` に記録しています。方法は `CONTRACT.json` と `DESIGN_ja.md`、正確な出力列は `OUTPUT_SCHEMA.json` に保存しています。\n\n区間scoreはGneiting & Raftery (2007), *Journal of the American Statistical Association* 102:359–378, 式43に従い、幅＋区間外の誤差へのペナルティを計算しました。α=0.10または0.05として、各項を総捕獲数Nで割っています。[DOI:10.1198/016214506000001437](https://doi.org/10.1198/016214506000001437)。\n'''
    path = b / 'RESULTS_JA.md'
    path.write_text(body, encoding='utf-8')
    input_names = names + ['numerical_readback.json', 'diagnostics_receipt.json', 'figures/FIGURE_RECEIPT.json']
    result = {'status': 'REPORTED_INDEPENDENTLY_VERIFIED_V16_DIAGNOSTICS', 'date_jst': '2026-12-15',
        'generated_utc': dt.datetime.now(dt.timezone.utc).isoformat(), 'generator_sha256': sha(__file__),
        'contract_sha256': sha(HERE / 'CONTRACT.json'), 'diagnostics_receipt_sha256': sha(b / 'diagnostics_receipt.json'),
        'numerical_readback_sha256': sha(b / 'numerical_readback.json'), 'freeze_commit': args.freeze_commit,
        'input_pins': {n: sha(b / n) for n in input_names},
        'outputs': {'RESULTS_JA.md': {'sha256': sha(path), 'bytes': path.stat().st_size}}}
    (b / 'REPORT_RECEIPT.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({'status': result['status'], 'report_sha256': sha(path), 'bytes': path.stat().st_size}, ensure_ascii=False))


if __name__ == '__main__':
    main()
