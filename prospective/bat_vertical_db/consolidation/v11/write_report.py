#!/usr/bin/env python3
"""Write a Japanese v11 report from verified scoring outputs; never fit or score.

All eight planned cohorts and all three modes remain visible, including blocked
or unsupported conditions. Missing/unverified statistics are never filled from
another cohort. The original v10 comparison is context, while matched v10 scores
use the exact evaluation roster declared by the sensitivity scorer.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import pathlib
import sys
from zoneinfo import ZoneInfo

HERE = pathlib.Path(__file__).resolve().parent
COHORT_LABELS = {
    "capture_gedi_n10": "捕獲総数10以上",
    "capture_gedi_vouchers2_n5": "指長資料の標本数2以上",
    "capture_gedi_exact_spelling_n5": "受容名との綴り一致",
    "capture_gedi_exact_no_collision_n5": "綴り一致＋歴史名候補の競合を除外",
    "capture_gedi_no_gap_placement_n5": "配置リスク標識を除外（RioDoce）",
    "capture_gedi_without_madre2012_n5": "Madre Selva 2012を除外",
    "capture_gedi_no_unverified_zero_n5": "未確認アーカイブゼロを除外",
    "capture_gedi_no_nominal_amana_n5": "Amanaの名目努力量を除外",
}
MODE_LABELS = {
    "leave_landscape": "景観を除外",
    "leave_landscape_and_panel_species": "景観＋焦点パネルの種を除外",
    "leave_landscape_and_panel_genera": "景観＋焦点パネルの属を除外",
}
SCORE_FILES = (
    "sensitivity_summary.json", "sensitivity_model_comparison.csv",
    "sensitivity_per_landscape_scores.csv", "sensitivity_panel_scores.csv",
    "sensitivity_row_predictions.csv", "sensitivity_fold_status.csv",
    "sensitivity_seen_unseen_diagnostics.csv", "matched_v10_comparison.csv",
    "matched_v10_per_landscape_scores.csv", "matched_v10_row_predictions.csv",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def cell(value):
    return str(value).replace("|", " / ").replace("\r", " ").replace("\n", " ")


def table(headers, rows):
    output = ["| " + " | ".join(map(cell, headers)) + " |",
              "| " + " | ".join("---" for _ in headers) + " |"]
    output.extend("| " + " | ".join(map(cell, row)) + " |" for row in rows)
    return "\n".join(output)


def number(value, signed=False, digits=4):
    if value is None or value == "":
        return "—"
    x = float(value)
    require(math.isfinite(x), "nonfinite report statistic")
    return format(x, ("+" if signed else "") + "." + str(digits) + "f")


def interval(stats, prefix):
    lo, hi = stats.get(prefix + "_min"), stats.get(prefix + "_max")
    if prefix == "descriptive_paired_bootstrap":
        lo, hi = stats.get(prefix + "_lower_95"), stats.get(prefix + "_upper_95")
    if lo is None or hi is None:
        return "—"
    return number(lo, True) + " ～ " + number(hi, True)


def check_flat_statistics(row, detail, label):
    for prefix, statistics in detail.items():
        for key, expected in statistics.items():
            actual = row.get(prefix + "_" + key)
            if expected is None:
                require(actual in (None, ""), label + ": missing-value mismatch")
            else:
                require(actual not in (None, "") and math.isclose(float(actual), float(expected),
                        rel_tol=1e-11, abs_tol=1e-12), label + ": table/summary statistic mismatch")


def read_bundle(result_dir, design):
    """Return unscored status on incomplete/corrupt inputs, never stale numbers."""
    hashes, errors, summary, tables, receipt = {}, [], {}, {}, {}
    sp = result_dir / "sensitivity_summary.json"
    try:
        require(sp.is_file(), "sensitivity_summary.json が未作成です")
        summary = read_json(sp)
        hashes[sp.name] = sha(sp)
        rp = result_dir / "sensitivity_scoring_receipt.json"
        require(rp.is_file(), "集計のSHA-256照合記録がありません")
        receipt = read_json(rp)
        hashes[rp.name] = sha(rp)
        require(summary.get("design_manifest_sha256") == design["sha256"]
                and receipt.get("design_manifest_sha256") == design["sha256"],
                "集計結果と設計マニフェストのハッシュが一致しません")
        require(all(isinstance(summary.get(k), bool) for k in
                    ("primary_complete", "matched_complete", "all_requested_complete")),
                "主比較・対応比較・全体の完了フラグがありません")
        require(summary["all_requested_complete"] ==
                (summary["primary_complete"] and summary["matched_complete"]),
                "全体の完了判定が主比較・対応比較と一致しません")
        for name in SCORE_FILES:
            path = result_dir / name
            require(path.is_file(), "集計ファイルがありません: " + name)
            actual = sha(path)
            require(receipt.get("output_sha256", {}).get(name) == actual,
                    "集計ファイルのSHA-256が一致しません: " + name)
            hashes[name] = actual
            if path.suffix == ".csv":
                tables[name] = read_csv(path)
        scopes = {(r["cohort"], r["mode"]): r for r in summary.get("comparisons", [])}
        expected = {(c["name"], mode) for c in design["data"]["cohorts"] for mode in MODE_LABELS}
        require(len(scopes) == len(summary.get("comparisons", [])) and set(scopes) == expected,
                "集計に全8条件×3方式の状態が記録されていません")
        primary = tables["sensitivity_model_comparison.csv"]
        pmap = {(r["cohort"], r["mode"]): r for r in primary}
        require(len(pmap) == len(primary), "主比較表に重複があります")
        matched = tables["matched_v10_comparison.csv"]
        mmap = {(r["cohort"], r["mode"], r["comparison_scope"]): r for r in matched}
        require(len(mmap) == len(matched), "対応比較表に重複があります")
        for key, scope in scopes.items():
            require((key in pmap) == bool(scope["complete"]), "未完了の主比較値が公開されています")
            if scope["complete"]:
                check_flat_statistics(pmap[key], scope["comparison"], "/".join(key))
            ms = scope["matched_v10_comparison"]
            for version, field in (("v10_restricted", "v10_restricted_increment"),
                                    ("v11_matched", "v11_matched_increment"),
                                    ("v11_minus_v10_increment", "change_in_M2_minus_M1_increment")):
                mk = (*key, version)
                require((mk in mmap) == bool(ms["complete"]), "未完了の対応比較値が公開されています")
                if ms["complete"]:
                    check_flat_statistics(mmap[mk], ms[field], "/".join(mk))
        return dict(verified=True, summary=summary, tables=tables, scopes=scopes,
                    hashes=hashes, errors=[], receipt=receipt)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        errors.append(str(exc))
        if summary.get("error"):
            errors.append(str(summary["error"]))
        return dict(verified=False, summary=summary, tables={}, scopes={}, hashes=hashes,
                    errors=errors, receipt=receipt)


def read_baseline(v10_dir, design):
    hashes, rows = {}, {}
    try:
        for name, expected in design["data"]["v10_reference_pins"].items():
            require(sha(v10_dir / name) == expected, "v10の固定照合記録が変わっています: " + name)
        summary = read_json(v10_dir / "summary.json")
        comparison = read_csv(v10_dir / "model_comparison.csv")
        predictions = read_csv(v10_dir / "row_predictions.csv")
        for name in ("summary.json", "model_comparison.csv", "row_predictions.csv"):
            hashes[name] = sha(v10_dir / name)
        for mode in MODE_LABELS:
            s = summary["retrospective_cv"][mode]
            require(s["complete"] is True, "v10の参照方式が未完了です: " + mode)
            cc = [r for r in comparison if r["mode"] == mode
                  and r["previous_model"] == "M1" and r["added_model"] == "M2"]
            require(len(cc) == 1, "v10のM1→M2参照が一意に決まりません")
            detail = [r for r in s["comparisons"] if r["previous_model"] == "M1" and r["added_model"] == "M2"]
            require(len(detail) == 1, "v10 summaryのM1→M2参照が一意に決まりません")
            stats = dict(logscore_gain=detail[0]["logscore_gain"],
                         absolute_error_reduction=detail[0]["absolute_fraction_error_reduction"])
            check_flat_statistics(cc[0], stats, "v10:" + mode)
            ids_by_model = []
            for model in ("M1", "M2"):
                rr = [r for r in predictions if r["kind"] == "cv" and r["mode"] == mode and r["model"] == model]
                require(rr and len(rr) == len({r["pair_id"] for r in rr}), "v10評価行の重複・欠損")
                require({r["fold_id"] for r in rr} == set(s["expected_supported_fold_ids"]),
                        "v10予測行と固定foldが一致しません")
                ids_by_model.append({r["pair_id"] for r in rr})
            require(ids_by_model[0] == ids_by_model[1], "v10 M1/M2の評価行が一致しません")
            rows[mode] = dict(stats=stats, landscapes=int(cc[0]["landscapes"]),
                              panels=int(cc[0]["canonical_panel_folds"]), pairs=len(ids_by_model[0]))
        return dict(verified=True, rows=rows, hashes=hashes, errors=[])
    except (ValueError, KeyError, TypeError, OSError) as exc:
        return dict(verified=False, rows={}, hashes=hashes, errors=[str(exc)])


def scope_coverage(design, cohort, mode, common=False):
    folds = [f for f in design["data"]["folds"] if f["cohort"] == cohort and f["mode"] == mode
             and f["support_eligible"] and (not common or f["core_fold_support_eligible"])]
    return dict(landscapes=len({f["held_landscape"] for f in folds}), panels=len(folds),
                pairs=sum(len(f["test_pair_ids"]) for f in folds), folds=folds)


def coverage_text(c):
    return str(c["landscapes"]) + "景観・" + str(c["panels"]) + "パネル・" + str(c["pairs"]) + "行"


def status_text(scope, verified):
    if not verified or scope is None:
        return "集計未確認"
    if scope["complete"]:
        return "完了"
    if not scope["expected_supported_fold_ids"]:
        return "支持不足"
    n = len(scope.get("missing_failed_or_invalid_assignments", []))
    if n:
        return "未完了（" + str(n) + "モデル×fold割当）"
    return "統合整合性の確認待ち"


def execution_readback(result_dir, summary):
    """Count actual completed attempts from the merged immutable fit receipts."""
    path = result_dir / "merge_receipt.json"
    gate = summary.get("merge_integrity", {})
    if not gate.get("complete"):
        return dict(verified=False, rows=[], error="統合整合性が未完了のため試行回数を確定していません")
    try:
        require(path.is_file() and sha(path) == gate.get("receipt_sha256"),
                "merge receiptのハッシュが集計時の記録と一致しません")
        receipt = read_json(path)
        rows = []
        for owner, field in (("NEW", "completed_fits"), ("REUSE", "reused_fits")):
            records = receipt[field]
            require(len(records) == len({r["fit_key"] for r in records}), "試行回数のfit記録が重複しています")
            require(all(type(r.get("attempts")) is int and r["attempts"] in (1, 2)
                        and type(r.get("diagnostics_passed")) is bool for r in records),
                    "試行回数または診断通過の記録が不正です")
            rows.append(dict(owner=owner, completed=len(records),
                passed=sum(r["diagnostics_passed"] for r in records),
                failed=sum(not r["diagnostics_passed"] for r in records),
                second_attempts=sum(r["attempts"] == 2 for r in records),
                successful_repairs=sum(r["attempts"] == 2 and r["diagnostics_passed"] for r in records),
                second_attempt_failed=sum(r["attempts"] == 2 and not r["diagnostics_passed"] for r in records)))
        return dict(verified=True, rows=rows, receipt_sha256=sha(path), error=None)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        return dict(verified=False, rows=[], error=str(exc))


def write_report(args):
    manifest = read_json(args.design_dir / "design_manifest.json")
    contract = read_json(HERE / "CONTRACT.json")
    design = dict(data=manifest, sha256=sha(args.design_dir / "design_manifest.json"))
    require(design["sha256"] == contract["design_manifest_sha256"], "固定した設計マニフェストと一致しません")
    names = [c["name"] for c in manifest["cohorts"]]
    require(set(names) == set(COHORT_LABELS) and len(names) == 8, "予定した8コホートと一致しません")
    bundle = read_bundle(args.result_dir, design)
    audit_link_dir = args.source_audit_link.rsplit("/", 1)[0] if "/" in args.source_audit_link else "."
    baseline = read_baseline(args.v10_result_dir, design)
    verified, summary, scopes = bundle["verified"], bundle["summary"], bundle["scopes"]
    execution = execution_readback(args.result_dir, summary) if verified else dict(
        verified=False, rows=[], error="集計出力の照合が未完了です")
    all_done = verified and summary["all_requested_complete"]
    primary_done = sum(s["complete"] for s in scopes.values())
    matched_required = sum(bool(s["matched_v10_comparison"]["planned_counterpart_fold_ids"]) for s in scopes.values())
    matched_done = sum(s["matched_v10_comparison"]["complete"] for s in scopes.values())
    state = "全ての支持された比較が完了" if all_done else "未完了の比較を保持した状態"
    if not verified:
        state = "集計入力の照合が未完了：性能値は掲載保留"
    lines = ["# BatVerticalDB v11：形質追加効果の感度解析", "",
             "作成日時：" + dt.datetime.now(ZoneInfo("Asia/Tokyo")).strftime("%Y-%m-%d %H:%M JST"), "",
             "## 1. 現在地と結果の読み方", "", "**" + state + "。**", ""]
    if verified:
        lines += [f"主比較は24条件中{primary_done}条件、同じ評価行でのv10対応比較は"
                  f"{matched_required}条件中{matched_done}条件が完了しました。各条件の未完了・支持不足は以下の表に残しています。", ""]
        for mode, label in MODE_LABELS.items():
            completed = [s for s in scopes.values() if s["mode"] == mode and s["complete"]]
            if completed:
                values = [s["comparison"]["logscore_gain"]["mean"] for s in completed]
                positive = sum(v > 0 for v in values)
                lines += [f"- **{label}**：8条件中{len(completed)}条件が完了。"
                          f"平均対数予測密度増分が正なのは完了条件の{positive}/{len(completed)}。"
                          f"増分範囲は{number(min(values), True)}～{number(max(values), True)}。"]
            else:
                lines += [f"- **{label}**：比較結果は未集計です。"]
        lines += ["", "これらの条件は同じ元データを重複して使う感度解析です。条件数を独立な再現回数とは数えません。", ""]
    else:
        lines += ["照合エラー：", ""] + ["- " + e for e in bundle["errors"]] + [""]
    lines += ["M1は努力量のオフセット、景観効果、系統効果、種ごとの効果を含みます。"
              "M2はそこに固定した5形質（前腕長、第三指/前腕長、第五指/前腕長、翼縦横比、ピーク周波数の各対数）を追加します。"
              "このv11ではM1→M2だけを検証し、モデル式・事前分布・サンプリング設定はv10から引き継ぎます。", "",
              "主要指標は、観測された総捕獲数に条件付けたベータ二項予測分布の対数予測密度です。"
              "表の増分はM2−M1で、正値が予測改善を示します。絶対比率誤差の減少は誤差(M1)−誤差(M2)で、こちらも正値が改善です。"
              "誤差0.01は、上層捕獲比率で1パーセントポイントに相当します。", ""]
    if baseline["verified"]:
        g = baseline["rows"]["leave_landscape_and_panel_genera"]
        lines += ["v10主解析の属除外CVでは、M1→M2の平均増分は **" +
                  number(g["stats"]["logscore_gain"]["mean"], True) + "**（" + coverage_text(g) +
                  "）でした。これは元の支持範囲の値です。感度条件ごとの評価行が変わるため、"
                  "§4ではv10をその条件と同じ評価行に限定し直した値を使います。"
                  "[v10元の比較表](" + args.v10_reference_link.rstrip("/") + "/model_comparison.csv)", ""]
    else:
        lines += ["v10元の基準値は照合できなかったため掲載を保留しました：" + "; ".join(baseline["errors"]), ""]

    lines += ["## 2. 固定した8条件と評価対象", "",
              "元の主解析は99行・29アーカイブ分類キー・9景観です。1行は同じ景観・調査キャンペーン・条件・分類キーの下層/上層ペアです。"
              "各パネルには適格な分類キーを2つ以上必要とします。", ""]
    rows = []
    for c in manifest["cohorts"]:
        n = c["counts"]
        provenance = "v09で固定した行集合" if c["provenance_class"] == "exact_frozen_v09_roster" else "v09予定の除外をv11前に具体化"
        rows.append([COHORT_LABELS[c["name"]], n["pairs"], n["keys"], n["landscapes"], n["panels"], provenance])
    lines += [table(["感度条件", "行", "分類キー", "景観", "パネル", "定義の由来"], rows), "",
              "Amanaの名目努力量除外は、v09が参照した固定ソース台帳の `nominal_net_number` 分類によります。"
              "上層3枚/下層10枚の網の本数比が根拠で、実曝露時間の校正とは区別します。"
              "Madre Selva 2012の予定面積時間（scheduled effort）とは別条件です。"
              "[ソース・分類監査](" + args.source_audit_link + ") / "
              "[固定ソース台帳](" + audit_link_dir + "/FIELD_SOURCE_LEDGER_v1.0.2.csv) / "
              "[台帳の照合記録](" + audit_link_dir + "/source_ledger_receipt.json)", "",
              "綴り一致条件はTonatia saurophilaの3行を除外し、競合除外を加えるとParacouのArtibeus jamaicensisの1行も除外します。"
              "受容名への文字列一致だけで、過去の標本の種概念が認証されたとは扱いません。"
              "未確認ゼロ除外は観測応答の分布も変える診断であり、資料で確認されたゼロを含む主解析を置き換えません。", "",
              "CVは次の3方式を別々に評価します。全方式で焦点景観の全キャンペーンを訓練から除きます。", "",
              "1. **景観を除外**：訓練に残る同じ種の情報を使える予測。", 
              "2. **景観＋焦点パネルの種を除外**：焦点パネルにある全種を他景観の訓練からも除く。",
              "3. **景観＋焦点パネルの属を除外**：焦点パネルにある全属を他景観の訓練からも除く。", "",
              "除外後にも訓練パネル内2キー以上を適用し、訓練5景観・8キー・5属以上を要求します。"
              "形質と景観変数の標準化は訓練データの固有キー・固有景観だけから計算します。", ""]

    lines += ["## 3. 全24条件のM1→M2比較", "",
              "集計は行平均→パネル平均→景観平均で、最終的に各景観を等しく重み付けします。"
              "各行のM1とM2は同じ評価対象です。95%区間は景観を対にした10,000回の記述的bootstrap、"
              "「景観1つ除外」は各景観を1つずつ除いた平均増分の範囲です。少数の既知景観による記述で、独立検証の区間ではありません。", ""]
    for mode, label in MODE_LABELS.items():
        lines += ["### " + label, ""]
        rows = []
        for name in names:
            s = scopes.get((name, mode))
            cover = scope_coverage(design, name, mode)
            row = [COHORT_LABELS[name], coverage_text(cover), status_text(s, verified)]
            if verified and s and s["complete"]:
                stats = s["comparison"]["logscore_gain"]
                row += [number(stats["mean"], True), interval(stats, "descriptive_paired_bootstrap"),
                        str(stats["positive_landscapes"]) + "/" + str(stats["landscapes"]),
                        interval(stats, "delete_one_landscape_mean"),
                        number(s["comparison"]["absolute_error_reduction"]["mean"], True)]
            else:
                row += ["—"] * 5
            rows.append(row)
        lines += [table(["条件", "予定する支持範囲", "状態", "対数予測密度増分", "記述的95%区間",
                         "改善景観", "景観1つ除外の範囲", "絶対比率誤差の減少"], rows), ""]
    lines += ["[主比較の全数値](sensitivity_model_comparison.csv) / "
              "[景観別スコア](sensitivity_per_landscape_scores.csv) / "
              "[評価行ごとの予測](sensitivity_row_predictions.csv)", ""]

    lines += ["## 4. 同じ評価行に限定したv10との対応比較", "",
              "ここでは、各感度解析の支持foldのうち元のv10にも支持された対応foldがあるものを使い、"
              "両方を同じ評価行・同じパネル・同じ景観にそろえます。対応foldがない部分は、表の除外範囲として明示します。"
              "v11主比較全体とこの対応範囲の値は、範囲が違えば一致しません。", "",
              "「増分の差」は [v11のM2−M1]−[同じ評価行に限定したv10のM2−M1] です。"
              "これは再推定、データ除外、訓練の標準化、訓練対象の変化を含みます。"
              "特に種・属除外では焦点パネルが縮むことで以前除いていた訓練行が復帰し得るため、"
              "ソース品質や分類品質だけの因果効果とは解釈できません。", ""]
    for mode, label in MODE_LABELS.items():
        lines += ["### " + label + "：対応範囲", ""]
        rows = []
        for name in names:
            all_coverage = scope_coverage(design, name, mode)
            common = scope_coverage(design, name, mode, common=True)
            restored = sum(bool(f["train_pair_ids_added_vs_core_fold"]) for f in common["folds"])
            excluded = all_coverage["panels"] - common["panels"]
            excluded_rows = all_coverage["pairs"] - common["pairs"]
            s = scopes.get((name, mode))
            ms = s.get("matched_v10_comparison", {}) if s else {}
            state = "完了" if verified and ms.get("complete") else "対応範囲なし" if not common["panels"] else "未完了"
            row = [COHORT_LABELS[name], coverage_text(common),
                   f"{excluded}パネル・{excluded_rows}行", f"{restored}/{common['panels']}パネル", state]
            if verified and ms.get("complete"):
                old = ms["v10_restricted_increment"]["logscore_gain"]
                new = ms["v11_matched_increment"]["logscore_gain"]
                change = ms["change_in_M2_minus_M1_increment"]["logscore_gain"]
                row += [number(old["mean"], True), number(new["mean"], True), number(change["mean"], True),
                        interval(change, "descriptive_paired_bootstrap")]
            else:
                row += ["—"] * 4
            rows.append(row)
        lines += [table(["条件", "同一評価範囲", "対応なしで除外", "訓練行が復帰するfold", "状態",
                         "v10限定増分", "v11対応増分", "増分の差", "差の記述的95%区間"], rows), ""]
    lines += ["[対応比較の全数値](matched_v10_comparison.csv) / "
              "[対応する景観別比較](matched_v10_per_landscape_scores.csv) / "
              "[同一評価行の照合](matched_v10_row_predictions.csv)", ""]

    lines += ["## 5. 未完了・失敗・支持不足と適用範囲", ""]
    if verified:
        batch_records = [r for r in summary.get("fit_records", []) if r.get("owner") in {"NEW", "REUSE"}]
        counts = collections.Counter((r["owner"], r["score_state"]) for r in batch_records)
        lines += [table(["計算の割当", "有効・診断通過", "診断未通過", "未作成/未完了", "整合性違反"],
            [[owner, counts[owner, "valid"], counts[owner, "diagnostics_not_passed"],
              counts[owner, "missing"] + counts[owner, "not_completed"], counts[owner, "invalid"]]
             for owner in ("NEW", "REUSE")]), "",
             "NEWは新たに割り当てたfit、REUSEは訓練行と必要な予測行が一致する固定済みv10 fitの利用です。"
             "同じfitが複数条件を担当するため、fit数とモデル×fold割当数は一致しません。", ""]
        if execution["verified"]:
            lines += ["### 完了した試行と最終診断", "",
                      table(["割当", "完了fit", "最終通過", "最終未通過", "固定した2回目を実施",
                             "2回目で通過", "2回目も未通過"],
                            [[r[k] for k in ("owner", "completed", "passed", "failed", "second_attempts",
                                            "successful_repairs", "second_attempt_failed")]
                             for r in execution["rows"]]), "",
                      "2回目は事前に固定した唯一の診断修復で、初回に診断を通過しなかったfitの件数を保持しています。"
                      "REUSE欄の試行は元のv10で行った計算であり、v11で再実行した回数には数えません。", ""]
            reference = {r["fit_key"]: r for r in summary.get("fit_records", [])
                         if r.get("owner") == "V10_REFERENCE"}
            new_count = next(r["completed"] for r in execution["rows"] if r["owner"] == "NEW")
            reused_count = next(r["completed"] for r in execution["rows"] if r["owner"] == "REUSE")
            lines += [f"集計で照合したv10参照は{len(reference)}個の固有CV fitです。REUSEの{reused_count} fitはその内数です。"
                      f"NEWの{new_count} fitと参照を重複なく数えると{new_count + len(reference)} fitになります。", ""]
            diagnostics = [r["diagnostics"] for r in batch_records
                           if r.get("score_state") in {"valid", "diagnostics_not_passed"}
                           and isinstance(r.get("diagnostics"), dict)]
            metric_rows = []
            for label, field, operation in (
                ("最大R-hat（潜在・係数）", "max_rhat", max),
                ("最大R-hat（予測logit）", "predictive_max_rhat", max),
                ("最小bulk ESS（潜在・係数）", "min_bulk_ess", min),
                ("最小tail ESS（潜在・係数）", "min_tail_ess", min),
                ("最小bulk ESS（予測logit）", "predictive_min_bulk_ess", min),
                ("最小tail ESS（予測logit）", "predictive_min_tail_ess", min)):
                values = [float(d[field]) for d in diagnostics if d.get(field) is not None
                          and math.isfinite(float(d[field]))]
                metric_rows.append([label, number(operation(values), digits=4) if values else "記録なし"])
            bfmi = [float(v) for d in diagnostics for v in d.get("bfmi_by_chain", []) if math.isfinite(float(v))]
            divergence_values = [d["divergences"] for d in diagnostics if "divergences" in d]
            metric_rows += [["最小BFMI（全鎖）", number(min(bfmi)) if bfmi else "記録なし"],
                            ["最終試行の発散数合計", sum(divergence_values) if divergence_values else "記録なし"]]
            lines += ["v11に割り当てたNEW＋REUSE fitの最終診断記録：", "",
                      table(["診断", "記録された値"], metric_rows), ""]
        else:
            lines += ["試行・修復回数は未確定です：" + execution["error"], ""]
        failed = [r for r in batch_records if r["score_state"] != "valid"]
        if failed:
            lines += ["### 未完了または未通過のfit", "",
                      table(["fit", "割当", "状態", "理由"],
                            [[r.get("fit_key", ""), r["owner"], r["score_state"],
                              r.get("error") or "; ".join((r.get("diagnostics") or {}).get("failure_reasons", [])) or "必要な完了結果がありません"]
                             for r in failed]), ""]
        else:
            lines += ["主感度解析に割り当てたfitに、欠損・最終診断失敗・整合性違反は記録されていません。", ""]
        merge = summary.get("merge_integrity", {})
        if not merge.get("complete"):
            lines += ["統合の整合性が未完了です：" + "; ".join(merge.get("errors", [])), ""]
        blocked = []
        for s in scopes.values():
            for r in s["matched_v10_comparison"].get("blocked", []):
                blocked.append([COHORT_LABELS[s["cohort"]], MODE_LABELS[s["mode"]], r["model"], r["fold_id"], r["reason"]])
        if blocked:
            lines += ["### 未完了のv10対応照合", "",
                      table(["条件", "方式", "モデル", "fold", "理由"], blocked), ""]
    else:
        lines += ["集計入力の整合性が確認できていないため、fitの成功数・失敗数も確定値として掲載していません。", ""]
    unsupported = [f for f in manifest["folds"] if not f["support_eligible"]]
    lines += ["### 固定した支持条件を満たさないfold", "",
              f"候補{len(manifest['folds'])} foldのうち{len(unsupported)} foldは支持不足です。"
              "支持不足はサンプリング失敗とは区別し、必要な景観・キー・属の最低数を下げて回収していません。", ""]
    lines += [table(["条件", "方式", "景観", "パネル", "支持不足の理由"],
                    [[COHORT_LABELS[f["cohort"]], MODE_LABELS[f["mode"]], f["held_landscape"],
                      f["test_panel"], f["failure_reasons"]] for f in unsupported]), ""]
    lines += ["### 解釈の範囲", "",
              "- 記録された上層/下層捕獲の条件付き予測を扱います。個体数、検出補正後の空間利用、連続的飛翔高度、因果効果を直接推定したものではありません。",
              "- 全て既に参照したデータを使う開発段階の解析です。新しい独立holdoutはありません。24条件から良好な条件だけを選ぶ評価はしません。",
              "- first-capture-knownの18行は主解析99行と重ならず、2景観しかなく、GEDIもありません。今回の比較は支持不足です。n1、Pinkaitiを追加する拡張、食性の代替は今回の実行対象外です。",
              "- 未確認ゼロ除外は応答分布と景観・分類キーの範囲を変えます。Madre Selva 2012除外は同景観の古いキャンペーンを残します。配置リスク除外は記録済みの標識の除外で、残る全資料の配置が無偏りだと認証するものではありません。",
              "- 訓練に既知/未知の種・属を分けた診断には各群独自の被覆があります。群同士を同じ対象の比較とは扱いません。"
              "[既知/未知の診断表](sensitivity_seen_unseen_diagnostics.csv)", "",
              "### 再現用ファイルと照合", "",
              "[機械可読summary](sensitivity_summary.json) / [集計の照合記録](sensitivity_scoring_receipt.json) / "
              "[全foldの状態](sensitivity_fold_status.csv) / [固定設計](" + args.design_link + ")", "",
              "固定設計SHA-256：`" + design["sha256"] + "`。"]
    if verified:
        lines += ["", "集計コードSHA-256：`" + summary["scorer_sha256"] + "`。"
                  "数値集計は固定したv10集計関数を使い、結果全体の完了には主比較と予定したv10対応比較の両方を要求します。"]
    plot_files, plot_errors, plot_receipt_sha = [], [], None
    figure_dir = args.result_dir / "figures"
    figure_receipt_path = figure_dir / "sensitivity_figure_receipt.json"
    if verified and figure_receipt_path.is_file():
        try:
            figure_receipt = read_json(figure_receipt_path)
            require(figure_receipt.get("sensitivity_summary_sha256") == bundle["hashes"]["sensitivity_summary.json"],
                    "図が参照したsummaryと現在のsummaryが一致しません")
            for mode in MODE_LABELS:
                for extension in ("png", "pdf"):
                    filename = "bat_vertical_v11_sensitivity_" + mode + "." + extension
                    fp = figure_dir / filename
                    require(fp.is_file() and figure_receipt.get("output_sha256", {}).get(filename) == sha(fp),
                            "図のファイル照合が未完了です: " + filename)
                    plot_files.append(fp)
            plot_receipt_sha = sha(figure_receipt_path)
        except (ValueError, KeyError, TypeError, OSError) as exc:
            plot_files = []
            plot_errors.append(str(exc))
    if plot_files:
        lines += ["", "### 図", ""]
        for mode, label in MODE_LABELS.items():
            stem = "bat_vertical_v11_sensitivity_" + mode
            lines += ["![" + label + "：8感度条件の比較](figures/" + stem + ".png)", "",
                      "[" + label + "のPDF](figures/" + stem + ".pdf)", ""]
    elif plot_errors:
        lines += ["", "図の照合が未完了のため掲載を保留しました：" + "; ".join(plot_errors), ""]
    output = args.output or args.result_dir / "RESULTS_JA.md"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    receipt = dict(status="REPORT_WRITTEN_FROM_VERIFIED_OUTPUTS" if verified else "STATUS_REPORT_WITH_UNVERIFIED_STATISTICS_SUPPRESSED",
        generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(), report_file=output.name,
        report_sha256=sha(output), report_writer_sha256=sha(pathlib.Path(__file__).resolve()),
        design_manifest_sha256=design["sha256"], scoring_input_sha256=bundle["hashes"],
        v10_context_input_sha256=baseline["hashes"], statistics_verified=verified,
        primary_complete=bool(verified and summary["primary_complete"]),
        matched_complete=bool(verified and summary["matched_complete"]), all_requested_complete=bool(all_done),
        input_errors=bundle["errors"], v10_context_errors=baseline["errors"],
        execution_readback=execution,
        real_model_fitted_or_scored_by_report_writer=False,
        plotted_files={p.name: sha(p) for p in plot_files},
        figure_receipt_sha256=plot_receipt_sha, figure_errors=plot_errors)
    (output.parent / "report_receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: receipt[k] for k in ("status", "report_file", "statistics_verified", "all_requested_complete")}, ensure_ascii=False))
    return 0 if verified and baseline["verified"] and execution["verified"] and all_done and not plot_errors else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=pathlib.Path, required=True)
    parser.add_argument("--v10-result-dir", type=pathlib.Path, required=True)
    parser.add_argument("--design-dir", type=pathlib.Path,
                        help="Defaults to the v11_design sibling of --result-dir")
    parser.add_argument("--output", type=pathlib.Path)
    parser.add_argument("--v10-reference-link", default="../v10_reference",
                        help="Portable Markdown directory link; does not change the v10 input directory")
    parser.add_argument("--source-audit-link", default="../code/v11/source_taxonomy_notes.md",
                        help="Portable Markdown link to the source/taxonomy audit in the release")
    parser.add_argument("--design-link", default="../v11_design/design_manifest.json",
                        help="Portable Markdown link to the fixed design; does not change --design-dir")
    args = parser.parse_args()
    if args.design_dir is None:
        args.design_dir = args.result_dir.parent / "v11_design"
    try:
        return write_report(args)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(json.dumps(dict(status="REPORT_BLOCKED", error=str(exc)), ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
