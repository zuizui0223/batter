#!/usr/bin/env python3
"""Write a Japanese report from verified, complete v15 results only."""
from __future__ import annotations
import argparse
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
SCENARIOS=('nominal_6_7','ratio_1','ratio_5_7')
SCENARIO_LABEL={'nominal_6_7':'6/7（名目）','ratio_1':'1','ratio_5_7':'5/7'}
MODE_LABEL={'leave_landscape':'森林保留','leave_landscape_and_panel_species':'森林＋種保留',
            'leave_landscape_and_panel_genera':'森林＋属保留'}
GENUS='leave_landscape_and_panel_genera'
CONTRASTS=(('wing_beyond_acoustics_and_diet','TD−DA','植物食＋PFに対する翼形態・サイズの追加'),
           ('acoustics_beyond_wing_and_diet','TD−DW','植物食＋翼形態・サイズに対するPFの追加'),
           ('wing_beyond_diet','DW−D','植物食に対する翼形態・サイズの追加'),
           ('acoustics_beyond_diet','DA−D','植物食に対するPFの追加'))


def require(ok,message):
    if not ok: raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def read_csv(path):
    with Path(path).open(newline='') as stream: return list(csv.DictReader(stream))


def interval(row,prefix,scale=1,digits=3):
    values=[float(row[prefix+s])*scale for s in ['_mean','_descriptive_paired_bootstrap_lower_95','_descriptive_paired_bootstrap_upper_95']]
    return f'{values[0]:+.{digits}f} [{values[1]:+.{digits}f}, {values[2]:+.{digits}f}]'


def all_scenario_statement(records,prefix='logscore_gain'):
    lower=[float(r[prefix+'_descriptive_paired_bootstrap_lower_95']) for r in records]
    upper=[float(r[prefix+'_descriptive_paired_bootstrap_upper_95']) for r in records]
    means=[float(r[prefix+'_mean']) for r in records]
    if all(x>0 for x in lower):
        return '3努力量条件すべてで改善区間が0より上'
    if all(x<0 for x in upper):
        return '3努力量条件すべてで差の区間が0より下'
    if all(l<=0<=u for l,u in zip(lower,upper)):
        return '3努力量条件すべてで区間が0を含み、追加利得は確定しない'
    return '努力量条件によって区間と0の関係が変わるため、頑健な追加利得とは判定しない'


def checked_inputs(folder):
    score,independent,execution=(load(folder/n) for n in ['scoring_receipt.json','numerical_readback.json','execution_completeness.json'])
    require(independent['status']=='PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES'
            and independent['fits_verified']==216,'Independent numerical readback incomplete')
    require(execution['expected_fits']==execution['diagnostic_passed_fits']==216 and execution['performance_released'] is True,
            'Fit completeness gate failed')
    require(score['scorer_sha256']==sha(HERE/'summarize_trait_blocks.py') and
            independent['verifier_sha256']==sha(HERE/'verify_trait_blocks.py'),'Reader source changed')
    require(score['outputs']==independent['verified_score_outputs'],'Numerical evidence does not bind these outputs')
    for name,pin in score['outputs'].items():
        require(Path(name).name==name and sha(folder/name)==pin,'Verified bytes changed: '+name)
    contract=load(HERE/'CONTRACT.json')
    require(contract['source_code_sha256']==sha(HERE/'run_trait_blocks.py') and
            contract['design_manifest_sha256']==sha(HERE/'design_manifest.json'),'Frozen scientific code changed')
    require(contract['independent_prefit_review_receipt_sha256']==sha(HERE/'PREFIT_REVIEW.json'),'Prefit evidence changed')
    return score,independent,execution,contract


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--readback-dir',type=Path,required=True)
    ap.add_argument('--ci-run-id',required=True)
    ap.add_argument('--fit-source-commit',required=True)
    ap.add_argument('--scoring-freeze-commit',required=True)
    args=ap.parse_args(); folder=args.readback_dir
    for s in (args.fit_source_commit,args.scoring_freeze_commit):
        require(len(s)==40 and all(c in '0123456789abcdef' for c in s),'Invalid commit')
    score,independent,execution,contract=checked_inputs(folder)
    rows=read_csv(folder/'model_comparison.csv')
    models=read_csv(folder/'model_scores.csv')
    reference=read_csv(folder/'reference_model_comparison.csv')
    require(len(rows)==len(models)==108 and len(reference)==27,'Missing prespecified comparisons')
    idx={(r['scenario_id'],r['target_group'],r['mode'],r['comparison']):r for r in rows}
    require(len(idx)==108,'Duplicate comparison')
    nominal=[idx['nominal_6_7','all_forests',GENUS,name] for name,_,_ in CONTRASTS]
    get=lambda s,name,group='all_forests',mode=GENUS:idx[s,group,mode,name]
    reference_idx={(r['scenario_id'],r['target_group'],r['mode']):r for r in reference}
    require(len(reference_idx)==27,'Duplicate frozen reference comparison')
    conditional=[get(s,name) for name,_,_ in CONTRASTS[:2] for s in SCENARIOS]
    joint=[reference_idx[s,'all_forests',GENUS] for s in SCENARIOS]
    conditional_unresolved=all(float(r['logscore_gain_descriptive_paired_bootstrap_lower_95'])<=0<=
                               float(r['logscore_gain_descriptive_paired_bootstrap_upper_95']) for r in conditional)
    joint_positive=all(float(r['logscore_gain_descriptive_paired_bootstrap_lower_95'])>0 for r in joint)
    lead=('**全5形質をまとめた予測改善は固定参照として残るが、翼形態・サイズとPFそれぞれの条件付き追加利得は、主要指標では分離しきれなかった。**'
          if conditional_unresolved and joint_positive else
          '**翼形態・サイズとPFの条件付き追加利得を、事前固定した2比較と3努力量条件で評価した。**')
    wing_genus=[get(s,'wing_beyond_diet') for s in SCENARIOS]
    wing_species=[get(s,'wing_beyond_diet',mode='leave_landscape_and_panel_species') for s in SCENARIOS]
    def gain_range(records,prefix,scale=1,digits=2):
        values=[scale*float(r[prefix+'_mean']) for r in records]
        return f'{min(values):.{digits}f}〜{max(values):.{digits}f}'
    sections=['# BatVerticalDB v15：翼形態・サイズとPFの条件付き予測情報','',
        '更新：2026-12-15 JST。自前DBの固定109組・24 taxon keys・16属・13森林・15パネルを使用。','',
        lead,'',
        f'**新規216推定（6 full＋210 CV）がすべて診断を通過し、独立実装による予測値・集計の再計算も完了した。** 固定再試行は{execution["repaired_fits"]} fit、保存試行は{execution["retained_fit_attempts"]}件。','',
        '## 1. 主要な結果：属を保留した予測','',
        '主要指標はposterior-mixture log score。MAEは副次指標である。対象は11評価森林・73行。行をパネル内で平均し、パネルを森林内で平均した後、各森林に等しい重みを与えて比較した。差は両指標とも正が改善を表す。','',
        '| 事前に固定した問い | 比較 | 3努力量条件を通じた主要指標の判定 |','|---|---|---|']
    for name,short,label in CONTRASTS:
        sections.append(f'| {label} | {short} | {all_scenario_statement([get(s,name) for s in SCENARIOS])} |')
    sections += ['', '最初の2行が主要比較、後の2行は植物食のみを基準にした副次比較。これは相関する2ブロックの条件付き追加情報であり、総利得TD−Dを2つに加法分解した値ではない。','',
        '| 比較 | 努力量比 | log score改善［記述的95%区間］ | MAE減少（pp）［記述的95%区間］ | log score改善森林 |','|---|---|---:|---:|---:|']
    for name,short,_ in CONTRASTS:
        for s in SCENARIOS:
            r=get(s,name)
            sections.append(f'| {short} | {SCENARIO_LABEL[s]} | {interval(r,"logscore_gain")} | {interval(r,"absolute_error_reduction",100,2)} | {r["logscore_gain_positive_landscapes"]}/{r["landscapes"]} |')
    sections += ['', '![属保留での4比較](figures/bat_vertical_v15_trait_blocks_genus.png)','',
        '### 全5形質の改善との関係','',
        '以下は既存v13/v14から保持したTD−Dの固定参照であり、今回新たに得た独立検証結果ではない。','',
        '| 固定参照 | 努力量比 | log score改善［記述的95%区間］ | MAE減少（pp）［記述的95%区間］ |','|---|---|---:|---:|']
    for s,r in zip(SCENARIOS,joint):
        sections.append(f'| TD−D（全5形質を追加） | {SCENARIO_LABEL[s]} | {interval(r,"logscore_gain")} | {interval(r,"absolute_error_reduction",100,2)} |')
    sections += ['',
        '全5形質の比較で区間が0より上にあり、個別ブロックの比較で0を含むという違いだけから、相乗作用、機能的な補完性、共通情報の量を証明することはできない。今回の結果が区別できたのは、形質セット全体の予測情報と、各ブロックを追加したときの不確実性である。','',
        '### 副次指標MAEで残った結果','',
        f'翼形態・サイズを植物食モデルに加えたDW−Dでは、属保留のMAE減少は3努力量条件で{gain_range(wing_genus,"absolute_error_reduction",100)} pp、名目6/7で{interval(wing_genus[0],"absolute_error_reduction",100,2)} pp。種保留では{gain_range(wing_species,"absolute_error_reduction",100)} ppだった。',
        f'属保留のMAEの判定は「{all_scenario_statement(wing_genus,"absolute_error_reduction")}」、種保留も「{all_scenario_statement(wing_species,"absolute_error_reduction")}」。ただし、同じ比較の主要log scoreは両保留方法とも区間が0を含むため、副次指標の改善を主要な分布予測の成功へ読み替えない。','',
        'MAEは予測された捕獲割合の点予測が観測割合からどの程度離れるかを測る。log scoreは観測捕獲数に予測分布が与えた確率を評価するため、中心の近さに加えて分布の広がりも成績に関わる。両者の結論が一致しないことは、計算上の矛盾ではない。','',
        '## 2. 条件を変えたときの範囲','',
        '### 森林保留・種保留も含めた主要2比較','',
        '| 保留方法 | 比較 | 努力量比 | log score改善［記述的95%区間］ | MAE減少（pp）［記述的95%区間］ |','|---|---|---|---:|---:|']
    for mode,label in MODE_LABEL.items():
        for name,short,_ in CONTRASTS[:2]:
            for s in SCENARIOS:
                r=get(s,name,mode=mode)
                sections.append(f'| {label} | {short} | {SCENARIO_LABEL[s]} | {interval(r,"logscore_gain")} | {interval(r,"absolute_error_reduction",100,2)} |')
    sections += ['', '森林保留は109行・13森林、種／属保留は73行・11森林を評価する。保留方法間で対象集団が異なるため、単純な難易度ランキングとして扱わない。','',
        '### Guaribas以外の評価森林（属保留）','',
        '| 比較 | 努力量比 | 評価森林数 | log score改善［記述的95%区間］ | MAE減少（pp）［記述的95%区間］ |','|---|---|---:|---:|---:|']
    for name,short,_ in CONTRASTS[:2]:
        for s in SCENARIOS:
            r=get(s,name,group='other_forests')
            sections.append(f'| {short} | {SCENARIO_LABEL[s]} | {r["landscapes"]} | {interval(r,"logscore_gain")} | {interval(r,"absolute_error_reduction",100,2)} |')
    sections += ['', 'この集計は評価先からGuaribasを除く。学習側にはGuaribasが残り得るため、Guaribasをデータセット全体から完全に除外した解析ではない。Guaribas単独の結果も全CSVに残すが、1森林だけなので森林bootstrap区間は作らない。','',
        '![森林ごとの主要log score差](figures/bat_vertical_v15_trait_blocks_by_forest.png)','',
        '### 名目努力量での各モデルの絶対成績','',
        '| 保留方法 | モデル | 平均log score | MAE（%ポイント） |','|---|---|---:|---:|']
    for mode,label in MODE_LABEL.items():
        for model in ['D','DW','DA','TD']:
            selected=[r for r in models if r['scenario_id']=='nominal_6_7' and r['target_group']=='all_forests' and r['mode']==mode and r['model']==model]
            require(len(selected)==1,'Absolute model score missing')
            r=selected[0]
            sections.append(f'| {label} | {model} | {float(r["log_predictive_density"]):.4f} | {100*float(r["absolute_fraction_error"]):.2f} |')
    sections += ['', '3努力量条件すべての絶対成績はmodel_scores.csvに保存。既存TD−Dの全27集計はreference_model_comparison.csvに保持した。','',
        '## 3. 生態学的に読めることと、まだ決まらないこと','',
        'Wは前腕長FL、LD3/FL、LD5/FL、aspect ratioの4指標で、翼形態だけでなくサイズ情報も含む。PFは鳴き声のpeak frequencyの1指標であり、音響特性全体ではない。Dは植物食割合、DWはD＋W、DAはD＋PF、TDはD＋全5形質である。','',
        '主要比較が示すのは、植物食ともう一方のブロックを既に含む予測に、追加の説明変数を入れたときの保留データに対する改善である。WとPFが代替的な情報を共有すれば、それぞれをDへ加えた利得が残っても、TDへの条件付き追加利得は小さくなり得る。この場合も、物理的・行動的な役割が同じだと証明したことにはならない。','',
        'Wは4列、PFは1列であり、各係数のNormal(0,1)事前分布を維持している。係数の数とブロック全体の事前分散は等しくない。区間が0を含む結果から不要性や同等性を結論しない。予測利得を、飛行エネルギー・探知機構・局所資源・原因効果へ直接読み替えない。','',
        '## 4. 何を実行し、どこまで検証したか','',
        f'- 新たに推定したのはDW/DAの3努力量条件、216 fit。初回診断通過は{216-execution["repaired_fits"]}、事前固定の長い再試行を行ったのは{execution["repaired_fits"]}。未解決の診断失敗は0。',
        '- 各fitは4 chains・float64。初回1500 warmup/1000 draws、診断不合格時だけ2500/2000・target_accept0.99。rank Rhat<1.01、bulk/tail ESS≥400、divergence0、BFMI≥0.3を維持。',
        '- 元の109行、原入力11ファイル、45候補fold・41適格fold・35一意学習集合、K24、学習taxonのみのscalerを固定。DW4列／DA1列を新規推定し、旧posteriorの再利用や事後的な係数0置換はしない。',
        '- 独立事前レビューでは原SQLiteの形質・食性360値、全学習集合の標準化、保留行の捕獲数・合計数のマスク、216設定でのモデル式を照合。',
        '- 新しい行別予測2184件と固定D/TD参照2184件を使用。潜在変数からeta/pを別実装で再構成し、SciPyのPMF、ArviZ診断、全108比較、固定TD−D参照27比較を再計算した。',
        '- 正負・0の森林数は照合済みの保存差分から厳密に算出した。浮動小数の微小差で符号が変わる箇所は監査し、連続量の照合許容差1e−9は変更していない。','',
        'すべての記録は既に利用した開発データであり、独立な生態学的holdoutの追加は0。3努力量条件も同じ観測の代替仮定で、独立反復として平均・poolしない。95%区間は10000回の森林単位paired bootstrapによる記述的区間であり、少数森林、学習集合の重なり、多重比較、MCMCの反復run間変動を考慮した確証検定ではない。','',
        '目的変数は捕獲努力量で条件づけた上層／下層の観測捕獲配分。検出確率を補正した利用率、連続高度分布、3D占有を直接表すものではない。','',
        '## 5. 固定したコードと数値証拠','',
        f'- 実行：[GitHub Actions run {args.ci_run_id}](https://github.com/zuizui0223/batter/actions/runs/{args.ci_run_id})。',
        f'- 推定・比較コードの固定commit：[{args.fit_source_commit[:12]}](https://github.com/zuizui0223/batter/commit/{args.fit_source_commit})。',
        f'- 成績を開く前の集計・検証固定commit：[{args.scoring_freeze_commit[:12]}](https://github.com/zuizui0223/batter/commit/{args.scoring_freeze_commit})。',
        f'- 科学設計SHA256：`{contract["design_manifest_sha256"]}`。',
        f'- 独立数値照合receipt SHA256：`{sha(folder/"numerical_readback.json")}`。','',
        '完全な数値根拠はmodel_comparison.csv、model_scores.csv、per_landscape_comparisons.csv、reference_model_comparison.csv、execution_completeness.json、numerical_readback.json。再現用パッケージは原入力、全216の新posterior、試行履歴、固定参照の全必要出力、コードを収録する。旧D/TD posteriorは再推定・同梱せず、既存の独立検証receiptと固定行別予測で参照を証明する。','']
    output=folder/'RESULTS_JA.md';output.write_text('\n'.join(sections))
    figures={str(p.relative_to(folder)):sha(p) for p in sorted((folder/'figures').glob('*')) if p.suffix in ['.png','.pdf']}
    require(len(figures)==4,'Expected both verified figure pairs')
    receipt=dict(status='REPORT_CREATED_FROM_VERIFIED_V15_OUTPUTS',generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                 report_code_sha256=sha(__file__),report_sha256=sha(output),
                 input_pins={n:sha(folder/n) for n in [*score['outputs'],'scoring_receipt.json','numerical_readback.json']},
                 contract_sha256=sha(HERE/'CONTRACT.json'),ci_run_id=args.ci_run_id,
                 fit_source_commit=args.fit_source_commit,scoring_freeze_commit=args.scoring_freeze_commit,
                 figure_pins=figures,model_fitted=False)
    (folder/'REPORT_RECEIPT.json').write_text(json.dumps(receipt,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    print(json.dumps(dict(status=receipt['status'],report_sha256=receipt['report_sha256'],sections=5),ensure_ascii=False))


if __name__=='__main__':main()
