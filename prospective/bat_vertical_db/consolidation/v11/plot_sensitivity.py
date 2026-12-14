#!/usr/bin/env python3
"""Plot released BatVerticalDB v11 sensitivity statistics without rescoring.

All eight fixed cohort rows remain visible. Only complete scorer comparisons
receive numerical marks; missing or incomplete conditions are labelled. An
optional v10 reference is a separate row with its own, different coverage.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator


COHORTS = (
    ("capture_gedi_n10", "Total captures ≥ 10"),
    ("capture_gedi_vouchers2_n5", "Digit vouchers ≥ 2"),
    ("capture_gedi_exact_spelling_n5", "Exact accepted spelling"),
    ("capture_gedi_exact_no_collision_n5", "Exact spelling; no name collisions"),
    ("capture_gedi_no_gap_placement_n5", "Exclude gap-placement records"),
    ("capture_gedi_without_madre2012_n5", "Exclude Madre Selva 2012"),
    ("capture_gedi_no_unverified_zero_n5", "Exclude unverified zero records*"),
    ("capture_gedi_no_nominal_amana_n5", "Exclude nominal-effort Amana"),
)
MODE_LABELS = {
    "leave_landscape_and_panel_genera": "Whole landscape and all focal-panel genera held out",
    "leave_landscape_and_panel_species": "Whole landscape and all focal-panel taxon keys held out",
    "leave_landscape": "Whole landscape held out",
}
BLUE, GRAY = "#0072B2", "#666666"
METRICS = ("logscore_gain", "absolute_error_reduction")


def require(condition, message):
    if not bool(condition):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def register_input(receipt, path):
    receipt["inputs"].append(dict(path=str(path.resolve()), exists=path.is_file(),
                                  sha256=sha(path) if path.is_file() else None))


def stats(record, metric, forests):
    x = record[metric]
    values = [float(x[k]) for k in ("mean", "descriptive_paired_bootstrap_lower_95",
                                     "descriptive_paired_bootstrap_upper_95")]
    require(all(math.isfinite(v) for v in values) and values[1] <= values[2], "Invalid interval: " + metric)
    require(int(x["landscapes"]) == forests and int(x["bootstrap_replicates"]) == 10000,
            "Interval denominator or bootstrap count differs")
    return dict(mean=values[0], lower=values[1], upper=values[2])


def load_sensitivity(result_dir, receipt):
    path = result_dir / "sensitivity_summary.json"
    register_input(receipt, path)
    if not path.is_file():
        return dict(status="MISSING_SENSITIVITY_SUMMARY", comparisons=[]), {}
    summary = read_json(path)
    if summary.get("status") == "BLOCKED_INPUT_OR_DESIGN_INTEGRITY":
        return summary, {}
    require(summary.get("schema_version") == "BatVerticalDB_v11_sensitivity_summary_v1", "Unexpected sensitivity schema")
    require(summary.get("models") == ["M1", "M2"], "Figure requires the frozen M1/M2 comparison")
    known = {k for k, _ in COHORTS}
    comparison = summary.get("comparisons", [])
    require(isinstance(comparison, list), "Comparisons must be a list")
    lookup = {}
    for row in comparison:
        key = (row["cohort"], row["mode"])
        require(key[0] in known and key[1] in MODE_LABELS and key not in lookup,
                "Unknown or duplicate sensitivity comparison")
        require(type(row["complete"]) is bool, "Comparison completion flag is not boolean")
        lookup[key] = row
    if any(row["complete"] for row in comparison):
        require(summary.get("merge_integrity", {}).get("complete") is True, "Released scores lack merge integrity")
        scorer_receipt_path = result_dir / "sensitivity_scoring_receipt.json"
        register_input(receipt, scorer_receipt_path)
        require(scorer_receipt_path.is_file(), "Released summary requires its scoring receipt")
        scorer_receipt = read_json(scorer_receipt_path)
        require(scorer_receipt["output_sha256"][path.name] == sha(path), "Scorer receipt does not match summary bytes")
        require(scorer_receipt["design_manifest_sha256"] == summary["design_manifest_sha256"], "Scorer design pins differ")
    return summary, lookup


def sensitivity_row(cohort, label, mode, lookup):
    source = lookup.get((cohort, mode))
    row = dict(cohort=cohort, label=label, reference=False, complete=False,
               status="MISSING_CONDITION", label_status="Not available", forests=None, pairs=None,
               unsupported_panel_folds=None)
    if source is None:
        return row
    row.update(status=source["status"],
               unsupported_panel_folds=len(source.get("unsupported_fold_ids", [])))
    if source["complete"] is not True:
        row["label_status"] = ("No supported folds" if source["status"] == "UNSUPPORTED_NO_FOLDS" else "Incomplete")
        row["missing_failed_assignments"] = len(source.get("missing_failed_or_invalid_assignments", []))
        return row
    require(source["status"] == "COMPLETE_SUPPORTED_COMPARISON", "Unknown released comparison state")
    forests, pairs, panels = int(source["landscapes"]), int(source["test_rows"]), int(source["canonical_panel_folds"])
    require(0 < forests <= panels and panels * 2 <= pairs, "Invalid released comparison coverage")
    require(panels == len(source["expected_supported_fold_ids"]), "Released panel denominator differs")
    row.update(complete=True, label_status="Complete", forests=forests, pairs=pairs, panels=panels,
               logscore_gain=stats(source["comparison"], "logscore_gain", forests),
               absolute_error_reduction=stats(source["comparison"], "absolute_error_reduction", forests))
    return row


def load_reference(v10_dir, receipt):
    if v10_dir is None:
        return None, []
    path = v10_dir / "summary.json"
    register_input(receipt, path)
    table = v10_dir / "per_landscape_scores.csv"
    register_input(receipt, table)
    return (read_json(path) if path.is_file() else None,
            read_csv(table) if table.is_file() else [])


def reference_row(mode, summary, table):
    row = dict(cohort="v10_core_reference", label="v10 core cohort †", reference=True,
               complete=False, status="MISSING_V10_REFERENCE", label_status="Reference unavailable",
               forests=None, pairs=None, unsupported_panel_folds=None)
    if summary is None:
        return row
    source = summary.get("retrospective_cv", {}).get(mode)
    if not source or source.get("complete") is not True or source.get("aggregate_scores_released") is not True:
        row.update(status="INCOMPLETE_V10_REFERENCE", label_status="Reference incomplete")
        return row
    require(source["status"] == "COMPLETE_SUPPORTED_RETROSPECTIVE_CV", "Unknown v10 release state")
    forests = set(source["landscapes"])
    selected = [r for r in table if r["mode"] == mode and r["model"] in ("M1", "M2")]
    require(len(selected) == 2 * len(forests), "v10 reference coverage table is missing or duplicated")
    lookup = {(r["model"], r["landscape_id"]): r for r in selected}
    require(set(lookup) == {(m, f) for m in ("M1", "M2") for f in forests}, "v10 reference forest rosters differ")
    for forest in forests:
        a, b = lookup["M1", forest], lookup["M2", forest]
        require(a["status"] == b["status"] == "complete_supported_mode", "Unreleased v10 reference table")
        require((a["pairs"], a["panels"]) == (b["pairs"], b["panels"]), "v10 reference model coverage differs")
    # Summing existing coverage counts is only a label; no score/weight is recomputed.
    pairs = sum(int(lookup["M1", f]["pairs"]) for f in forests)
    comp = [c for c in source["comparisons"] if c["previous_model"] == "M1" and c["added_model"] == "M2"]
    require(len(comp) == 1, "Missing v10 M2-minus-M1 comparison")
    row.update(complete=True, status="COMPLETE_V10_REFERENCE_OWN_COVERAGE", label_status="Complete reference",
               forests=len(forests), pairs=pairs, panels=int(source["expected_supported_panel_folds"]),
               unsupported_panel_folds=len(source.get("frozen_unsupported_folds", [])),
               logscore_gain=stats(comp[0], "logscore_gain", len(forests)),
               absolute_error_reduction=stats({"absolute_error_reduction": comp[0]["absolute_fraction_error_reduction"]},
                                              "absolute_error_reduction", len(forests)))
    return row


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 10,
        "axes.titlesize": 11, "xtick.labelsize": 9, "ytick.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
        "axes.edgecolor": "#555555", "axes.linewidth": .7, "text.color": "#222222",
        "axes.labelcolor": "#222222", "xtick.color": "#333333", "ytick.color": "#333333",
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.facecolor": "white", "figure.facecolor": "white",
    })


def limits(rows, metric, multiplier):
    values = [0.0]
    for row in rows:
        if row["complete"]:
            values.extend(multiplier * row[metric][key] for key in ("mean", "lower", "upper"))
    lo, hi = min(values), max(values)
    if lo == hi:
        lo, hi = (-.1, .1) if multiplier == 1 else (-5., 5.)
    pad = max((hi - lo) * .15, .01 if multiplier == 1 else .3)
    return lo - pad, hi + pad


def render(mode, rows, summary, out, receipt):
    n_complete = sum(r["complete"] for r in rows if not r["reference"])
    overall = summary.get("status", "MISSING_SENSITIVITY_SUMMARY")
    fig, axes = plt.subplots(1, 2, figsize=(14., 7.8), sharey=True)
    fig.subplots_adjust(left=.285, right=.875, bottom=.320, top=.795, wspace=.19)
    title = "Five-trait prediction across sensitivity cohorts"
    fig.suptitle(title, x=.055, y=.967, ha="left", fontsize=15, fontweight="bold")
    fig.text(.055, .914, MODE_LABELS[mode], fontsize=11.5)
    completion = f"{n_complete}/8 sensitivity conditions complete"
    if n_complete < 8:
        completion += " — no estimate shown for incomplete rows"
    elif summary.get("matched_complete") is False:
        completion += " | Matched-v10 readback incomplete"
    fig.text(.055, .866, "Recorded capture proportions | Retrospective development | " + completion, fontsize=9.7)
    labels = [r["label"] for r in rows]
    for ax, metric, factor, heading, xlabel in zip(
            axes, METRICS, (1, 100),
            ("A  Predictive log score gain", "B  Absolute prediction error reduction"),
            ("Log predictive density: M2 − M1\n(nats per paired observation)",
             "MAE(M1) − MAE(M2)\n(percentage points)")):
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e6e6e6", linewidth=.6)
        ax.axvline(0., color="#555555", linestyle=(0, (3, 3)), linewidth=.9, zorder=1)
        ax.set_xlim(*limits(rows, metric, factor))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_ylim(len(rows) - .45, -.65)
        ax.set_yticks(range(len(rows)))
        ax.tick_params(axis="y", length=0, pad=11)
        ax.set_title(heading, loc="left", pad=14, fontweight="bold")
        ax.set_xlabel(xlabel, labelpad=9)
        for i, row in enumerate(rows):
            if i % 2:
                ax.axhspan(i - .46, i + .46, color="#f5f7f9", zorder=0)
            if row["reference"]:
                ax.axhspan(i - .46, i + .46, color="#eeeeee", zorder=0)
                ax.axhline(i + .56, color="#aaaaaa", linewidth=.7, zorder=1)
            if row["complete"]:
                value = row[metric]
                mean, lo, hi = (factor * value[k] for k in ("mean", "lower", "upper"))
                color = GRAY if row["reference"] else BLUE
                ax.hlines(i, lo, hi, color=color, linewidth=2.1, zorder=3)
                ax.vlines([lo, hi], i - .08, i + .08, color=color, linewidth=1.2, zorder=3)
                ax.scatter(mean, i, marker="D" if row["reference"] else "o", s=45,
                           color=color, edgecolors="white", linewidth=.6, zorder=4)
            else:
                ax.text(.5, i, row["label_status"], transform=ax.get_yaxis_transform(),
                        ha="center", va="center", color="#777777", fontsize=9,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=.85, pad=1.))
    axes[0].set_yticklabels(labels)
    axes[1].tick_params(axis="y", labelleft=False)
    fig.text(.893, .824, "Forests / pairs", ha="left", fontsize=9.4, fontweight="bold")
    fig.text(.893, .802, "scored coverage", ha="left", fontsize=8.3, color="#666666")
    for i, row in enumerate(rows):
        coverage = f"{row['forests']} / {row['pairs']}" if row["complete"] else "not released"
        axes[1].text(1.065, i, coverage, transform=axes[1].get_yaxis_transform(), ha="left", va="center",
                     fontsize=9.3, color="#333333" if row["complete"] else "#777777", clip_on=False)
    handles = [Line2D([0], [0], marker="o", color=BLUE, linewidth=1.8, markersize=5,
                      label="Equal-forest mean with descriptive 95% interval")]
    if any(r["reference"] for r in rows):
        handles.append(Line2D([0], [0], marker="D", color=GRAY, linewidth=1.8, markersize=5,
                              label="v10 reference; its own coverage"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.055, .205), frameon=False,
               fontsize=9, ncol=2, handlelength=2., columnspacing=2., borderaxespad=0.)
    fig.text(.055, .151, "Intervals: 10,000 paired-forest bootstrap draws. Scores average rows within panels, panels within forests, then forests.",
             fontsize=8.8, ha="left")
    fig.text(.055, .108, "Positive values favor M2. Previously exposed observations and overlapping sensitivity cohorts do not provide independent replications.",
             fontsize=8.8, ha="left")
    last = "* Excluding unverified zeros changes the response distribution."
    if any(r["reference"] for r in rows):
        last += "  † Reference coverage differs; direct changes require the matched-evaluation tables."
    else:
        last += "  Counts show scored forests / paired observations; unavailable conditions remain visible."
    fig.text(.055, .065, last, fontsize=8.6, ha="left", color="#555555")
    stem = "bat_vertical_v11_sensitivity_" + mode
    files = []
    for extension in ("png", "pdf"):
        path = out / (stem + "." + extension)
        options = dict(dpi=320) if extension == "png" else dict(metadata={
            "Title": title + ": " + MODE_LABELS[mode], "Subject": "Retrospective BatVerticalDB v11 sensitivity comparison",
            "Creator": "plot_sensitivity.py", "CreationDate": None, "ModDate": None})
        fig.savefig(path, **options)
        files.append(dict(path=str(path.resolve()), bytes=path.stat().st_size, sha256=sha(path)))
    plt.close(fig)
    receipt["figures"].append(dict(mode=mode, primary_display=(mode == "leave_landscape_and_panel_genera"),
        stem=stem, sensitivity_conditions=8, complete_sensitivity_conditions=n_complete,
        plot_status="COMPLETE_SENSITIVITY_COMPARISONS" if n_complete == 8 else
                    "PARTIAL_COMPARISONS_EXPLICITLY_LABELLED" if n_complete else "STATUS_ONLY_NO_RELEASED_SENSITIVITIES",
        scorer_overall_status=overall, matched_readback_complete=summary.get("matched_complete"),
        displayed_rows=rows, missing_or_incomplete_cohorts=[r["cohort"] for r in rows if not r["reference"] and not r["complete"]],
        files=files))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--result-dir", type=Path, required=True)
    ap.add_argument("--v10-result-dir", type=Path)
    ap.add_argument("--output-dir", type=Path)
    ap.add_argument("--mode", choices=["all", *MODE_LABELS], default="all")
    a = ap.parse_args()
    out = (a.output_dir or a.result_dir / "figures").resolve()
    out.mkdir(parents=True, exist_ok=True)
    receipt = dict(schema_version="BatVerticalDB_v11_figure_receipt_v1", code_sha256=sha(Path(__file__).resolve()),
                   model_fitted=False, scores_recomputed=False, weights_recomputed=False,
                   inputs=[], figures=[], fixed_cohort_order=[k for k, _ in COHORTS],
                   reference_interpretation="Optional v10 core row has its own coverage, not a matched sensitivity contrast.",
                   artifact_rule="Only files listed in this receipt describe the current invocation.")
    summary, lookup = load_sensitivity(a.result_dir, receipt)
    reference, reference_table = load_reference(a.v10_result_dir, receipt)
    summary_path = a.result_dir / "sensitivity_summary.json"
    receipt["sensitivity_summary_sha256"] = sha(summary_path) if summary_path.is_file() else None
    style()
    modes = list(MODE_LABELS) if a.mode == "all" else [a.mode]
    for mode in modes:
        rows = [sensitivity_row(k, label, mode, lookup) for k, label in COHORTS]
        if a.v10_result_dir is not None:
            rows.insert(0, reference_row(mode, reference, reference_table))
        render(mode, rows, summary, out, receipt)
    receipt["status"] = ("COMPLETE_REQUESTED_SENSITIVITY_FIGURES" if all(f["complete_sensitivity_conditions"] == 8 for f in receipt["figures"])
                         else "INCOMPLETE_CONDITIONS_EXPLICITLY_LABELLED")
    receipt["output_sha256"] = {Path(item["path"]).name: item["sha256"]
                                 for figure in receipt["figures"] for item in figure["files"]}
    path = out / "sensitivity_figure_receipt.json"
    path.write_text(json.dumps(receipt, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps(dict(status=receipt["status"], modes=modes, output_dir=str(out), receipt=str(path))))


if __name__ == "__main__":
    main()
