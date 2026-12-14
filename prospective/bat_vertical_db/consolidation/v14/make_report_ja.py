#!/usr/bin/env python3
"""Render a Japanese report only from completed, independently verified v14 tables.

This renderer performs no model fitting or new ecological estimation. Every
reported estimate and interval is read from a scheduled score table. Logical
all-scenario sign checks and numerical-verification extrema are descriptive.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
V13 = HERE.parent / "v13"
SCENARIOS = ("nominal_6_7", "ratio_1", "ratio_5_7")
ALTERNATIVES = SCENARIOS[1:]
SCENARIO_LABEL = {"nominal_6_7": "6/7（v13基準）", "ratio_1": "1", "ratio_5_7": "5/7"}
MODES = ("leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera")
MODE_LABEL = {MODES[0]: "森林保留", MODES[1]: "森林＋対象パネルの全種を保留", MODES[2]: "森林＋対象パネルの全属を保留"}
GROUPS = ("all_forests", "guaribas", "other_forests")
GROUP_LABEL = {"all_forests": "全森林", "guaribas": "Guaribas単独", "other_forests": "Guaribas以外"}
CONTRASTS = (
    ("traits_beyond_diet", "D→TD：食性を考慮した形質", "primary"),
    ("diet_beyond_traits", "T→TD：形質を考慮した食性", "primary"),
    ("traits_without_diet", "B→T：基準に形質を追加", "secondary"),
    ("diet_without_traits", "B→D：基準に食性を追加", "secondary"),
)
FIGURES = (
    "bat_vertical_v14_effort_primary_comparisons",
    "bat_vertical_v14_effort_genus_by_forest",
)
EXPECTED_OUTPUTS = (
    "row_predictions.csv", "reference_row_predictions.csv", "model_scores.csv", "model_comparison.csv",
    "per_landscape_scores.csv", "per_landscape_comparisons.csv", "scenario_model_changes.csv",
    "scenario_contrast_changes.csv", "scenario_per_landscape_changes.csv", "parameters.csv",
    "diagnostics.csv", "fold_status.csv", "posterior_predictive_checks.json", "execution_completeness.json", "summary.json",
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_json(path):
    return json.loads(Path(path).read_text())


def read_csv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def indexed(rows, fields):
    result = {tuple(row[name] for name in fields): row for row in rows}
    require(len(result) == len(rows), "Duplicate report-table identity: " + ",".join(fields))
    return result


def number(value):
    result = float(value)
    require(math.isfinite(result), "Report received a nonfinite numeric value")
    return result


def interval(row, prefix, factor=1.0, digits=3):
    mean = number(row[prefix + "mean"]) * factor
    lower = row[prefix + "descriptive_paired_bootstrap_lower_95"]
    upper = row[prefix + "descriptive_paired_bootstrap_upper_95"]
    if lower in ("", None) or upper in ("", None):
        require(lower in ("", None) and upper in ("", None) and int(row["landscapes"]) == 1,
                "A missing interval must describe one forest")
        return f"{mean:+.{digits}f}（1森林・区間なし）"
    return f"{mean:+.{digits}f} [{number(lower)*factor:+.{digits}f}, {number(upper)*factor:+.{digits}f}]"


def table(headers, rows):
    def cell(value):
        return str(value).replace("|", "\\|").replace("\n", " ")
    output = ["| " + " | ".join(map(cell, headers)) + " |", "| " + " | ".join("---" for _ in headers) + " |"]
    output.extend("| " + " | ".join(map(cell, row)) + " |" for row in rows)
    return "\n".join(output)


def load_verified(args):
    out = args.readback_dir
    contract = load_json(args.contract)
    summary = load_json(out / "summary.json")
    execution = load_json(out / "execution_completeness.json")
    scoring = load_json(out / "scoring_receipt.json")
    verified = load_json(out / "numerical_readback.json")
    prefit = load_json(HERE / "PREFIT_REVIEW.json")
    require(summary["status"] == scoring["status"] == "COMPLETE_GUARIBAS_EFFORT_SENSITIVITY"
            and summary["performance_released"] is True and scoring["performance_released"] is True,
            "Primary scoring is not complete")
    require(execution["status"] == "COMPLETE_ALL_288_DIAGNOSTICS_PASSED"
            and execution["expected_fits"] == execution["diagnostic_passed_fits"] == 288
            and execution["expected_full_fits"] == 8 and execution["expected_cv_fits"] == 280
            and execution["posterior_reuse"] is False, "The joint 288-fit release gate has not passed")
    require(verified["status"] == "PASS_ALL_288_FITS_AND_PAIRED_EFFORT_SCORES"
            and verified["fits_verified"] == 288 and verified["new_prediction_rows_verified"] == 2912
            and verified["baseline_prediction_rows_verified"] == 1456, "Independent numerical verification is incomplete")
    require(scoring["row_predictions"] == 2912 and scoring["reference_row_predictions"] == 1456,
            "Prediction row census differs")
    require(scoring["scorer_sha256"] == sha(HERE / "summarize_effort_sensitivity.py")
            and verified["verifier_sha256"] == sha(HERE / "verify_effort_sensitivity.py"),
            "Current scorer/verifier differs from the verified readback")
    require(verified["frozen_independent_v13_verifier_sha256"] == contract["v13_verifier_sha256"],
            "Frozen independent verifier pin differs")
    require(set(scoring["outputs"]) == set(EXPECTED_OUTPUTS)
            and scoring["outputs"] == verified["verified_score_outputs"], "Independent score-output verification differs")
    for name, digest in scoring["outputs"].items():
        require(sha(out / name) == digest, "Verified score output changed: " + name)
    for name, digest in verified["independent_outputs"].items():
        require(sha(out / name) == digest, "Independent numerical output changed: " + name)
    require(scoring["producer_pins"] == verified["producer_pins"] == execution["expected_producer_pins"],
            "Producer provenance differs across score and verification receipts")
    for pins in verified["producer_pins"].values():
        require(pins["contract_sha256"] == sha(args.contract)
                and pins["source_code_sha256"] == contract["source_code_sha256"]
                and pins["design_manifest_sha256"] == contract["design_manifest_sha256"], "Frozen fit/design provenance differs")
    require(contract["v13_readback_pins"] == scoring["v13_readback_pins"] == verified["baseline_reference_pins"],
            "Baseline reference pins differ")
    for name, digest in contract["v13_readback_pins"].items():
        require(sha(args.v13_readback_dir / name) == digest, "Frozen nominal output changed: " + name)
    require(sha(HERE / "PREFIT_REVIEW.json") == contract["independent_prefit_review_receipt_sha256"]
            and prefit["status"] == "PASS_PREFIT_STRUCTURE_AND_LIKELIHOOD"
            and prefit["source_rows"] == 109 and prefit["changed_source_fields"] == 0,
            "Independent unchanged-source audit differs")
    require(summary["roster_pairs"] == 109 and summary["roster_taxon_keys"] == 24
            and summary["roster_forests"] == 13 and summary["new_independent_ecological_holdouts"] == 0,
            "Reported cohort differs from the frozen design")
    require(summary["scenarios"]["scenario_ids"] == list(ALTERNATIVES)
            and summary["scenarios"]["archived_source_rows_modified"] is False
            and len(summary["scenarios"]["changed_pair_ids"]) == 8,
            "The source-effort intervention changed")
    fit_receipts = verified["fit_receipts"]
    require(len(fit_receipts) == 288 and len({(r["scenario_id"], r["fit_key"]) for r in fit_receipts}) == 288,
            "Independent fit receipt identities differ")
    require(execution["repaired_fits"] == sum(r["attempts"] == 2 for r in fit_receipts)
            and execution["retained_fit_attempts"] == sum(r["attempts"] for r in fit_receipts), "Attempt census differs")
    models = indexed(read_csv(out / "model_scores.csv"), ("scenario_id", "target_group", "mode", "model"))
    comparisons = indexed(read_csv(out / "model_comparison.csv"), ("scenario_id", "target_group", "mode", "comparison"))
    changes = indexed(read_csv(out / "scenario_model_changes.csv"), ("scenario_id", "target_group", "mode", "model"))
    contrast_changes = indexed(read_csv(out / "scenario_contrast_changes.csv"), ("scenario_id", "target_group", "mode", "comparison"))
    local_changes = indexed(read_csv(out / "scenario_per_landscape_changes.csv"),
                            ("scenario_id", "target_group", "mode", "change_kind", "model", "comparison", "landscape_id"))
    require(len(models) == len(comparisons) == 108 and len(changes) == len(contrast_changes) == 72,
            "Planned table roster is incomplete")
    count_census_path = out / "audit/aggregate_mismatch_census.json"
    require(sha(count_census_path) == "098a90f803a2498edb9e85cab611c348acc045960895c5ec297640966b42fd5a",
            "The preserved original verifier-failure census changed")
    count_census = load_json(count_census_path)
    require(count_census["status"] == "DIAGNOSTIC_ONLY_NO_RELEASE"
            and count_census["all_non_count_aggregate_checks_passed"] is True
            and count_census["count_field_mismatches"] == len(count_census["strict_count_mismatches"]),
            "Original verifier-failure evidence is incomplete")
    return dict(contract=contract, summary=summary, execution=execution, scoring=scoring, verified=verified,
                prefit=prefit, models=models, comparisons=comparisons, changes=changes,
                contrast_changes=contrast_changes, local_changes=local_changes, count_census=count_census)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--readback-dir", type=Path, default=HERE / "readback")
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--v13-readback-dir", type=Path, default=V13 / "readback")
    parser.add_argument("--ci-run-id", type=str, default="49314969163")
    parser.add_argument("--fit-source-commit", type=str)
    parser.add_argument("--scoring-freeze-commit", type=str)
    args = parser.parse_args()
    require(args.ci_run_id.isdigit(), "Invalid CI run identifier")
    for commit in (args.fit_source_commit, args.scoring_freeze_commit):
        require(commit is None or len(commit) == 40 and all(c in "0123456789abcdef" for c in commit), "Invalid provenance commit")
    data = load_verified(args)
    summary, execution, verified = data["summary"], data["execution"], data["verified"]
    models, comparisons = data["models"], data["comparisons"]
    genus = MODES[2]
    focal = [comparisons[s, "all_forests", genus, "traits_beyond_diet"] for s in SCENARIOS]
    signs = {}
    for label, prefix in (("MAE", "absolute_error_reduction_"), ("対数予測スコア", "logscore_gain_")):
        signs[label] = dict(positive_point_estimates=sum(number(r[prefix + "mean"]) > 0 for r in focal),
            positive_lower_bounds=sum(number(r[prefix + "descriptive_paired_bootstrap_lower_95"]) > 0 for r in focal))
    if all(v["positive_lower_bounds"] == 3 for v in signs.values()):
        conclusion = "**属を丸ごと学習から外した条件で、食性を考慮した形質の追加利得は、3つの努力量解釈すべてで残った。MAE減少と対数予測スコア改善の両方で、記述的95%区間の下限が0を上回った。**"
    elif all(v["positive_point_estimates"] == 3 for v in signs.values()):
        conclusion = "**属を丸ごと学習から外した条件で、食性を考慮した形質の追加利得の点推定は、3つの努力量解釈すべてで正だった。ただし、記述的95%区間の下限まで両指標・全解釈で正になる条件は満たさなかった。**"
    else:
        conclusion = "**属を丸ごと学習から外した条件で、食性を考慮した形質の追加利得は、両指標・3つの努力量解釈すべてで点推定が正になる条件を満たさなかった。努力量の解釈による方向と不確実性の違いを分けて示す。**"
    sections = ["# BatVerticalDB v14：Guaribas努力量比の感度検証", "", "## 1. 今回の到達点", "", conclusion, "",
        "設計日：2026年12月14日（日本時間）。状態：**代替2シナリオの全288適合、全予定比較、独立した数値再構成まで完了**。", "",
        "同じ109組・24種名キー・16属・13森林・15調査パネルを用い、Guaribas_SEMA3の上層／下層努力量比を、v13の6/7から原資料に記録された代替解釈1と5/7へそれぞれ変更した。元の捕獲数・形質・食性・種名・努力量の記録は変更0。変えたのは各代替値でGuaribas8組の数値offsetだけで、残る101組のoffsetも不変である。", "",
        "代替値ごとに全体4＋CV140＝144適合を新規に実行した。基準v13は固定済みの予測出力を使い、新しい適合として数えていない。新規独立の生態データ・holdoutは0。1組は種名キー×調査パネルの上下捕獲数の組であり、個体数や独立森林数ではない。", "",
        "## 2. 形質・食性の予測情報はどう変わったか", "",
        "Bは努力量・森林・系統・種名キーの階層を持つ基準モデル、TはBに翼・音声の5形質、DはBに植物食割合、TDは両方を加えたモデルである。種・属保留では対象森林に加え、対象パネルの全種名キーまたは全属を他森林からも学習除外した。", "",
        "### 主な追跡対象：属保留でのD→TD", "",
        "下表のMAEは観測された上層捕獲割合の予測誤差で、単位はパーセントポイント（pp）。減少量と対数予測スコアの改善は正が良好。区間は対応する森林を1万回再抽出した**記述的95%区間**であり、独立の確認試験や因果的効果の区間ではない。", ""]
    rows = []
    for scenario in SCENARIOS:
        d = models[scenario, "all_forests", genus, "D"]
        td = models[scenario, "all_forests", genus, "TD"]
        c = comparisons[scenario, "all_forests", genus, "traits_beyond_diet"]
        rows.append([SCENARIO_LABEL[scenario], f"{number(d['absolute_fraction_error'])*100:.2f}",
            f"{number(td['absolute_fraction_error'])*100:.2f}", interval(c, "absolute_error_reduction_", 100, 2), interval(c, "logscore_gain_")])
    sections += [table(["Guaribas努力量比", "DのMAE・pp", "TDのMAE・pp", "D→TDのMAE減少・pp [95%区間]", "対数予測スコア改善 [95%区間]"], rows), "",
        table(["属保留D→TDの確認項目", "点推定が正の努力量解釈", "区間下限が0を上回る努力量解釈"],
              [[name, f"{s['positive_point_estimates']}/3", f"{s['positive_lower_bounds']}/3"] for name, s in signs.items()]), "",
        "上の判定は丸め前の値に基づく。「点推定の方向が維持された」と「区間下限まで正のまま残った」は別の判定である。三つの努力量比は独立した再現データではなく、同じ資料に対する三つの解釈である。", "",
        "### 全森林での全予定比較", "",
        "森林保留・種保留の結果、食性の上乗せT→TD、補助比較B→TとB→Dも含め、各努力量解釈の12比較をすべて残す。", ""]
    rows = []
    for mode in MODES:
        for name, label, role in CONTRASTS:
            for scenario in SCENARIOS:
                c = comparisons[scenario, "all_forests", mode, name]
                require(c["role"] == role, "Scheduled contrast role changed")
                rows.append([MODE_LABEL[mode], label, "主要" if role == "primary" else "補助", SCENARIO_LABEL[scenario],
                    interval(c, "absolute_error_reduction_", 100, 2), interval(c, "logscore_gain_")])
    sections += [table(["保留条件", "比較", "位置付け", "努力量比", "MAE減少・pp [95%区間]", "対数スコア改善 [95%区間]"], rows), "",
        "行→調査パネル→森林の順に平均し、最後に森林を等重みとした。予測に寄与する食性は植物食割合の1軸であり、局所の餌資源量・餌の高度分布・獲物サイズを直接表していない。T→TDの全体平均の上乗せが明確でない場合も、食性そのものを無関係とは解釈しない。", "",
        "出力根拠：`model_scores.csv`、`model_comparison.csv`、`per_landscape_scores.csv`、`per_landscape_comparisons.csv`。", "",
        "## 3. 同じ評価対象での変化と森林による違い", "",
        "v13と代替値のmode・調査パネル・組IDを厳密に対応付けた。森林保留109組／13森林、種・属保留各73組／11森林は、三つの努力量解釈で同じである。Guaribasを除いた集計は評価側の集合を区切るもので、Guaribasを訓練から除く追加の再適合ではない。", "",
        "### TDモデル自体の絶対予測精度の変化", "",
        "下表はv13のTDと代替値のTDを比較する。変化量が正なら代替値で絶対精度が改善したことを表す。形質を加える相対的な利得の変化とは区別する。Guaribas単独は1森林のためbootstrap区間を付けない。", ""]
    rows = []
    for mode in MODES:
        for group in GROUPS:
            for scenario in ALTERNATIVES:
                old = models[SCENARIOS[0], group, mode, "TD"]
                new = models[scenario, group, mode, "TD"]
                c = data["changes"][scenario, group, mode, "TD"]
                rows.append([MODE_LABEL[mode], GROUP_LABEL[group], SCENARIO_LABEL[scenario],
                    f"{number(old['absolute_fraction_error'])*100:.2f}→{number(new['absolute_fraction_error'])*100:.2f}",
                    interval(c, "absolute_error_reduction_", 100, 2), interval(c, "logscore_gain_")])
    sections += [table(["保留条件", "評価森林", "努力量比", "TDのMAE：v13→代替・pp", "MAE減少・pp [95%区間]", "対数スコア変化 [95%区間]"], rows), "",
        "### 属保留での追加利得そのものの変化", "",
        "こちらは（代替値でのモデル間増分）−（v13でのモデル間増分）である。正なら追加利得が大きくなったことを意味し、TD自体の絶対精度改善を意味するとは限らない。", ""]
    rows = []
    for group in GROUPS:
        for name, label, _ in CONTRASTS[:2]:
            for scenario in ALTERNATIVES:
                c = data["contrast_changes"][scenario, group, genus, name]
                rows.append([GROUP_LABEL[group], label, SCENARIO_LABEL[scenario],
                    interval(c, "absolute_error_reduction_", 100, 2), interval(c, "logscore_gain_")])
    sections += [table(["評価森林", "追加利得", "努力量比", "MAE減少量の変化・pp [95%区間]", "対数スコア増分の変化 [95%区間]"], rows), "",
        "Guaribasを含む31訓練集合では、努力量変更が学習尤度を変える。Guaribasを評価する3集合では学習標的は同じで、評価側のoffsetが変わる。この区別を各予測行の`training_contains_guaribas`と`test_offset_changed`に残した。その他森林の比較には、Guaribasから学習することによる感度とMCMCの数値変動が含まれうる。", "",
        "### 数値上の対照：RioDoceの属保留", "",
        "この訓練集合にはGuaribasがなく、評価対象のoffsetも変わらない。実行前検査では同じ潜在変数で対数密度・勾配が厳密に一致した。新規MCMCの結果には実行環境や診断修復による数値差がありうるため、下表の成績差が厳密に0であることだけを合否条件にはしていない。", ""]
    rows = []
    for scenario in ALTERNATIVES:
        for model in ("B", "T", "D", "TD"):
            c = data["local_changes"][scenario, "all_forests", genus, "model", model, "", "RioDoce"]
            rows.append([SCENARIO_LABEL[scenario], model,
                f"{number(c['absolute_fraction_error_reduction'])*100:+.8g}", f"{number(c['logscore_gain']):+.8g}"])
    sections += [table(["努力量比", "モデル", "MAE減少・pp", "対数予測スコア変化"], rows), "",
        "森林bootstrapは保存された各推定の成績を再抽出しており、別々のMCMC実行に伴う不確実性を区間に追加していない。RioDoceの対照でも生じた数値差を踏まえ、小さなシナリオ差とその区間は条件付きの感度推定として扱う。努力量変更の厳密な因果効果や、実行間の不確実性まで含めた区間とは解釈しない。", "",
        "全保留条件・全評価群のモデル変化72件、モデル間増分の変化72件、森林別の変化は、`scenario_model_changes.csv`、`scenario_contrast_changes.csv`、`scenario_per_landscape_changes.csv`に収録した。三つの評価群は互いに重なる記述であり、独立した追試数として足し合わせない。", "",
        "## 4. 生態学的に言えることと残る境界", "",
        "この感度検証が確かめるのは、記録された上下層捕獲配分に対する形質・食性の予測情報が、1森林に残る努力量比の解釈の幅にどれほど依存するかである。全解釈で利得が残る比較については、この特定の出典不確実性に対して結論の方向が維持されたと記述できる。効果量の変化幅は別に示し、点推定や区間が変わる比較も保持する。", "",
        "**努力量比の真値は、この予測成績では確定しない。** 基準6/7と代替1・5/7をすべて報告し、精度のよい値への選び直しや成績に基づく重み付けは行っていない。元の原資料・DBの努力量記録も置換していない。", "",
        "対象は実際に記録された捕獲配分であり、実際の空間利用と捕獲されやすさの両方が含まれうる。検出補正された占有、連続的な飛行高度、翼と音声の個別の因果効果、餌資源の高さ分布を分離した結果ではない。再捕獲を含む資料と除く資料の違い、歴史的な種名の概念、森林数と地域範囲の制限も今回のoffset変更では解消していない。", "",
        "## 5. 検証状態・再現ファイル・来歴", ""]
    fits = verified["fit_receipts"]
    rhat = max(max(r["diagnostics"]["max_rhat"], r["diagnostics"]["predictive_max_rhat"]) for r in fits)
    bulk = min(min(r["diagnostics"]["min_bulk_ess"], r["diagnostics"]["predictive_min_bulk_ess"]) for r in fits)
    tail = min(min(r["diagnostics"]["min_tail_ess"], r["diagnostics"]["predictive_min_tail_ess"]) for r in fits)
    bfmi = min(min(r["diagnostics"]["bfmi_by_chain"]) for r in fits)
    divergences = sum(r["diagnostics"]["divergences"] for r in fits)
    eta_error = max(r["eta_max_abs_error"] for r in fits)
    p_error = max(r["p_max_abs_error"] for r in fits)
    aggregate_error = max(verified["aggregation_verification"]["max_abs_errors"].values())
    sections += [f"代替2シナリオの全288適合（全体8＋CV280）が固定診断を通過した。{execution['repaired_fits']}適合で初回の診断不合格を受け、事前指定の長い推定へ1回だけ切り替えた。初回を含む{execution['retained_fit_attempts']}試行の診断・実行履歴を保持し、成績を見て適合を選んでいない。両シナリオの全体8適合が通過してからCVを開始し、全288適合が揃うまで集約成績を公開していない。", "",
        table(["独立検証項目", "確認値"], [
            ["適合数", "288"], ["新しい予測行", "2,912（全体適合の診断行を含む）"],
            ["固定v13の比較行", "1,456（新規観測ではない）"],
            ["独立再計算の最大R-hat", f"{rhat:.6f}"], ["最小bulk ESS", f"{bulk:.2f}"],
            ["最小tail ESS", f"{tail:.2f}"], ["最小BFMI", f"{bfmi:.6f}"],
            ["最終採用適合の発散", str(divergences)], ["予測子再構成の最大絶対差", f"{eta_error:.3e}"],
            ["予測確率の最大絶対差", f"{p_error:.3e}"],
            ["SciPy対数予測スコアの最大絶対差", f"{verified['row_max_abs_errors']['log_predictive_density']:.3e}"],
            ["集計・区間再計算の最大絶対差", f"{aggregate_error:.3e}"],
        ]), "",
        "予測子・確率・対数予測スコア・予測平均・誤差を保存潜在変数から別実装で再構成し、森林重みと区間も照合した。予測カウント区間は保存上下限・包含判定・集計を検査したが、その区間用の乱数drawは独立に再生成していない。全体適合の事後予測診断も保存・hash照合しているが、その模擬標本を独立に作り直したわけではない。", "",
        f"最初の独立検証は符号件数の照合で停止した。全件診断で、RioDoceの保存差0の対照を別実装で再計算した際の丸め差が、重なる評価群の符号件数{data['count_census']['count_field_mismatches']}欄に影響すると確認した。連続値と区間の許容差を維持し、照合済みの保存森林差から件数を厳密に確認するよう検証器だけを訂正して、全件を再照合した。モデル・主集計・保存予測・bootstrap区間は変更していない。元の失敗ログ・検証器・全件censusは`audit/`、経緯は`../NUMERICAL_READBACK_ERRATUM.md`に保持した。", "",
        "基準v13の事後標本は再推定せず、固定出力と既存の独立照合receiptを8ファイルのhashで接続した。数値実装の独立照合と、新規生態データによる独立再現は区別する。", "",
        f"推定の実行：[run {args.ci_run_id}](https://github.com/zuizui0223/batter/actions/runs/{args.ci_run_id})。科学設計SHA256：`{data['contract']['design_manifest_sha256']}`。", "",
        f"モデルadapter SHA256：`{data['contract']['source_code_sha256']}`。数値照合receipt SHA256：`{sha(args.readback_dir/'numerical_readback.json')}`。", ""]
    if args.fit_source_commit:
        sections += [f"推定コードcommit：`{args.fit_source_commit}`。", ""]
    if args.scoring_freeze_commit:
        sections += [f"成績を開く前の主集計・当初の独立検証凍結commit：`{args.scoring_freeze_commit}`。訂正後の独立検証器SHA256：`{verified['verifier_sha256']}`。", ""]
    sections += ["主結果図は`figures/bat_vertical_v14_effort_primary_comparisons.png/pdf`、森林別の属保留D→TDは`figures/bat_vertical_v14_effort_genus_by_forest.png/pdf`に対応する。完成状態と元表のhashは`figures/figure_receipt.json`で確認する。", "",
        "完全な数値根拠は本報告が参照した全CSV・JSONと`numerical_readback.json`。原入力、別管理のoffset、全288事後標本、試行履歴、固定コードを再現用パッケージに保持する。現行DBの採否・原記録をこの感度結果に合わせて変更していない。", ""]
    output = "\n".join(sections)
    destination = args.readback_dir / "RESULTS_JA.md"
    destination.write_text(output)
    input_pins = {name: sha(args.readback_dir / name) for name in (*EXPECTED_OUTPUTS, "scoring_receipt.json", "numerical_readback.json")}
    figure_pins = {}
    for stem in FIGURES:
        for extension in ("png", "pdf"):
            path = args.readback_dir / "figures" / (stem + "." + extension)
            if path.is_file():
                figure_pins[str(path.relative_to(args.readback_dir))] = sha(path)
    receipt = dict(status="COMPLETE_FROM_ALL_288_FITS_AND_INDEPENDENTLY_VERIFIED_TABLES",
        generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(), report_code_sha256=sha(__file__),
        report_sha256=sha(destination), input_pins=input_pins, baseline_pins=data["contract"]["v13_readback_pins"],
        contract_sha256=sha(args.contract), independent_prefit_receipt_sha256=sha(HERE / "PREFIT_REVIEW.json"),
        ci_run_id=args.ci_run_id, fit_source_commit=args.fit_source_commit, scoring_freeze_commit=args.scoring_freeze_commit,
        main_sections=5, focus="genus TD-D across all three source-effort interpretations", all_scenario_sign_checks=signs,
        primary_all_forest_comparisons_shown=18, secondary_all_forest_comparisons_shown=18,
        paired_TD_model_changes_shown=18, genus_primary_contrast_changes_shown=12, RioDoce_control_changes_shown=8,
        numerical_verification_extrema=dict(max_rhat=rhat,min_bulk_ess=bulk,min_tail_ess=tail,min_bfmi=bfmi,
            final_divergences=divergences,eta_error=eta_error,probability_error=p_error,aggregation_error=aggregate_error),
        numerical_verifier_correction=dict(original_verifier_sha256=data["count_census"]["original_verifier_sha256"],
            corrected_verifier_sha256=verified["verifier_sha256"],
            preserved_census_sha256=sha(args.readback_dir/"audit/aggregate_mismatch_census.json"),
            original_count_field_mismatches=data["count_census"]["count_field_mismatches"],
            erratum_sha256=sha(HERE/"NUMERICAL_READBACK_ERRATUM.md")),
        figures_present_when_rendered=figure_pins, model_fitting_performed=False, new_ecological_estimates_computed=False,
        note="Only scheduled table values, logical sign checks, and verification extrema are rendered; no source scenario is selected by score")
    (args.readback_dir / "REPORT_RECEIPT.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print(json.dumps(dict(status=receipt["status"],report=str(destination),report_bytes=destination.stat().st_size,
                         report_sha256=receipt["report_sha256"],main_sections=5),ensure_ascii=False),flush=True)


if __name__ == "__main__":
    main()
