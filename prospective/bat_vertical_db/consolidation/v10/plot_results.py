#!/usr/bin/env python3
"""Render BatVerticalDB v10 scorer outputs; never fit or score a model.

CV figures require a complete supported mode for all M0--M4 models. A separate
full-fit coefficient figure is explicitly descriptive and requires all five full
fits to pass the scorer's gate. PNG/PDF files and a provenance receipt are written
under --output-dir (default: RESULT_DIR/figures).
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
import numpy as np


MODELS = ("M0", "M1", "M2", "M3", "M4")
COLORS = dict(zip(MODELS, ("#777777", "#56B4E9", "#0072B2", "#009E73", "#D55E00")))
MODE_LABELS = {
    "leave_landscape": "Held-out landscapes",
    "leave_landscape_and_panel_species": "Held-out landscapes and focal-panel taxa",
    "leave_landscape_and_panel_genera": "Held-out landscapes and focal-panel genera",
}
STEPS = ("Species", "Traits", "Forest", "Interaction")
TRAIT_LABELS = (
    ("beta[log_FL]", "Forearm length, log"),
    ("beta[log_LD3_FL]", "Digit 3 / forearm, log"),
    ("beta[log_LD5_FL]", "Digit 5 / forearm, log"),
    ("beta[log_AR]", "Wing aspect ratio, log"),
    ("beta[log_PF]", "Peak frequency, log"),
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def number(row: dict, key: str) -> float:
    value = float(row[key])
    require(math.isfinite(value), f"Nonfinite {key}")
    return value


def style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.labelsize": 9.5, "axes.titlesize": 11,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#555555", "axes.linewidth": 0.7,
        "xtick.color": "#333333", "ytick.color": "#333333",
        "text.color": "#222222", "axes.labelcolor": "#222222",
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })


def footer(fig, first: str, second: str, third: str) -> None:
    fig.text(.075, .105, first, ha="left", va="bottom", fontsize=8.2)
    fig.text(.075, .067, second, ha="left", va="bottom", fontsize=8.2)
    fig.text(.075, .029, third, ha="left", va="bottom", fontsize=8.0, color="#555555")


def save(fig, out: Path, stem: str, title: str, receipt: dict) -> None:
    files = []
    for suffix in ("png", "pdf"):
        path = out / f"{stem}.{suffix}"
        kwargs = {"dpi": 320} if suffix == "png" else {
            "metadata": {"Title": title, "Subject": "BatVerticalDB v10 developmental analysis",
                         "Creator": "plot_results.py", "CreationDate": None, "ModDate": None}}
        fig.savefig(path, **kwargs)
        files.append({"file": str(path), "bytes": path.stat().st_size, "sha256": digest(path)})
    plt.close(fig)
    receipt["figures"].append({"stem": stem, "title": title, "files": files})


def cv_figure(mode: str, info: dict, scores: list[dict], out: Path, receipt: dict) -> None:
    require(info.get("complete") is True and info.get("aggregate_scores_released") is True,
            "Cannot plot incomplete CV as a completed comparison")
    require(info.get("status") == "COMPLETE_SUPPORTED_RETROSPECTIVE_CV", "Unknown CV release state")
    forests = sorted(info["landscapes"])
    require(len(forests) == info["expected_supported_landscapes"] and len(forests) > 0,
            "Landscape count differs from complete-mode manifest")
    selected = [r for r in scores if r["mode"] == mode]
    lookup = {(r["model"], r["landscape_id"]): r for r in selected}
    require(len(lookup) == len(selected) == 5 * len(forests), "Missing or duplicate model/landscape scores")
    require(set(lookup) == {(m, f) for m in MODELS for f in forests}, "Inconsistent common landscape roster")
    require(all(r["status"] == "complete_supported_mode" for r in selected), "Unreleased score row")
    for f in forests:
        counts = {(lookup[(m, f)]["pairs"], lookup[(m, f)]["panels"]) for m in MODELS}
        require(len(counts) == 1, "Models have different scored observations")
    comparisons = {(x["previous_model"], x["added_model"]): x for x in info["comparisons"]}
    require(len(comparisons) == 4, "Expected four adjacent-model comparisons")

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 5.7),
                                     gridspec_kw={"width_ratios": [1.0, 1.12]})
    fig.subplots_adjust(left=.075, right=.975, bottom=.255, top=.80, wspace=.42)
    title = f"Recorded-capture prediction: {MODE_LABELS[mode].lower()}"
    fig.suptitle(title, x=.075, y=.965, ha="left", fontsize=14, fontweight="bold")
    supported_panels = int(info["expected_supported_panel_folds"])
    fig.text(.075, .905, f"Retrospective comparison | {len(forests)} landscapes, "
             f"{supported_panels} supported panels | Identical rows and folds for M0–M4", fontsize=10)

    errors = np.array([[number(lookup[(m, f)], "absolute_fraction_error") for f in forests] for m in MODELS])
    require(bool(((errors >= 0) & (errors <= 1)).all()), "Invalid fraction error")
    mean_errors = errors.mean(axis=1)
    for i, m in enumerate(MODELS):
        declared = float(info["model_scores"][m]["absolute_fraction_error"])
        require(np.isclose(mean_errors[i], declared, atol=1e-11, rtol=1e-11), "MAE aggregation differs from scorer")
    jitter = np.linspace(-.16, .16, len(forests)) if len(forests) > 1 else np.array([0.])
    left.set_axisbelow(True)
    left.grid(axis="y", color="#e6e6e6", linewidth=.6)
    left.plot(range(5), mean_errors * 100, color="#444444", linewidth=1.1, zorder=2)
    top = max(float(errors.max()) * 100 * 1.15, 2.)
    for i, m in enumerate(MODELS):
        left.scatter(i + jitter, errors[i] * 100, s=28, color=COLORS[m], alpha=.48,
                     edgecolors="white", linewidths=.3, zorder=3)
        left.scatter(i, mean_errors[i] * 100, s=69, marker="D", color=COLORS[m],
                     edgecolors="#222222", linewidths=.6, zorder=4)
        left.annotate(f"{mean_errors[i] * 100:.1f}", (i, mean_errors[i] * 100),
                      xytext=(0, 10), textcoords="offset points", ha="center", fontsize=9,
                      bbox={"facecolor": "white", "edgecolor": "none", "alpha": .85, "pad": .7})
    left.set_title("A  Absolute prediction error", loc="left", pad=12, fontweight="bold")
    left.set_xticks(range(5), ("M0\nBaseline", "M1\nSpecies", "M2\nTraits", "M3\nForest", "M4\nInteraction"))
    left.set_xlim(-.48, 4.48)
    left.set_ylim(0, top)
    left.set_ylabel("Mean absolute error (percentage points)")

    right.axvline(0, color="#555555", linestyle=(0, (3, 3)), linewidth=.9, zorder=1)
    right.set_axisbelow(True)
    right.grid(axis="x", color="#e6e6e6", linewidth=.6)
    for i, (previous, added) in enumerate(zip(MODELS[:-1], MODELS[1:])):
        comp = comparisons[(previous, added)]
        values = np.array([number(lookup[(added, f)], "log_predictive_density")
                           - number(lookup[(previous, f)], "log_predictive_density") for f in forests])
        stats = comp["logscore_gain"]
        mean = float(stats["mean"])
        lo, hi = (float(stats[k]) for k in ("descriptive_paired_bootstrap_lower_95", "descriptive_paired_bootstrap_upper_95"))
        require(bool(np.isfinite([mean, lo, hi]).all()) and lo <= hi, "Invalid descriptive interval")
        require(np.isclose(values.mean(), mean, atol=1e-11, rtol=1e-11), "Log-score differences disagree with scorer")
        require(int(stats["landscapes"]) == len(forests), "Different landscape denominator in interval")
        right.scatter(values, i + jitter, color=COLORS[added], s=29, alpha=.52,
                      edgecolors="white", linewidths=.3, zorder=3)
        right.hlines(i, lo, hi, color=COLORS[added], linewidth=2.0, zorder=4)
        right.vlines([lo, hi], i - .055, i + .055, color=COLORS[added], linewidth=1.2, zorder=4)
        right.scatter(mean, i, marker="D", color=COLORS[added], s=64,
                      edgecolors="#222222", linewidths=.6, zorder=5)
    right.set_title("B  Incremental predictive log score", loc="left", pad=12, fontweight="bold")
    right.set_yticks(range(4), [f"{s}  ({b} − {a})" for s, a, b in zip(STEPS, MODELS[:-1], MODELS[1:])])
    right.set_ylim(3.48, -.48)
    right.set_xlabel("Change in log predictive density\n(nats per paired observation; positive favors addition)")
    right.margins(x=.12)
    unsupported = len(info.get("frozen_unsupported_folds", []))
    footer(fig,
           "Circles: individual landscapes. Diamonds: equally weighted landscape means. Panel B bars: descriptive 95% paired-landscape bootstrap intervals.",
           "Scores average rows within panels, panels within landscapes, then landscapes. Recorded upper fractions are conditional on total captures and effort.",
           f"Previously exposed observations; no new independent validation. Frozen unsupported panel folds: {unsupported}. Coarse forest context is not a causal height estimate.")
    save(fig, out, f"bat_vertical_v10_cv_{mode}", title, receipt)


def coefficient_figure(summary: dict, rows: list[dict], out: Path, receipt: dict) -> None:
    require(summary["full_fit"]["complete"] is True, "Full-fit figure requires the complete full-model gate")
    selected = [r for r in rows if r["model"] in {"M2", "M3", "M4"}]
    lookup = {(r["model"], r["parameter"]): r for r in selected}
    require(len(lookup) == len(selected), "Duplicate posterior parameter summaries")

    def interval(ax, model: str, term: str, y: float) -> None:
        require((model, term) in lookup, "Missing coefficient " + model + ":" + term)
        row = lookup[(model, term)]
        require(row["diagnostics_passed"] == "1", "Coefficient diagnostics not passed")
        med, lo, hi = (number(row, k) for k in ("median", "lower_95", "upper_95"))
        require(lo <= med <= hi, "Invalid posterior interval ordering")
        ax.hlines(y, lo, hi, color=COLORS[model], linewidth=1.6, zorder=3)
        ax.vlines([lo, hi], y - .04, y + .04, color=COLORS[model], linewidth=1., zorder=3)
        ax.scatter(med, y, s=42, color=COLORS[model], edgecolor="white", linewidth=.5, zorder=4)

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 6.2),
                                     gridspec_kw={"width_ratios": [1.05, 1.0]})
    # Preserve the physical plotting height while reserving a separate legend
    # row above the three footer lines.
    fig.subplots_adjust(left=.19, right=.975, bottom=.31, top=.815, wspace=.80)
    title = "Recorded-capture model: full-data posterior coefficients"
    fig.suptitle(title, x=.075, y=.965, ha="left", fontsize=14, fontweight="bold")
    fig.text(.075, .905, f"Descriptive fit | {summary['roster_pairs']} paired observations, "
             f"{summary['roster_taxon_keys']} archive taxon keys, {summary['roster_landscapes']} landscapes", fontsize=10)
    for ax in (left, right):
        ax.axvline(0, color="#666666", linestyle=(0, (3, 3)), linewidth=.9)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e6e6e6", linewidth=.6)
        ax.set_xlabel("Conditional log-odds coefficient")
        ax.margins(x=.12)
    for i, (term, label) in enumerate(TRAIT_LABELS):
        interval(left, "M2", term, i - .13)
        interval(left, "M4", term, i + .13)
    left.set_yticks(range(5), [x[1] for x in TRAIT_LABELS])
    left.set_ylim(4.5, -.55)
    left.set_title("A  Trait coefficients", loc="left", pad=12, fontweight="bold")
    fig.legend(handles=[Line2D([0], [0], color=COLORS[m], marker="o", markersize=4.5,
                                linewidth=1.4, label=f"{m}: {label}")
                         for m, label in (("M2", "traits"), ("M4", "traits + forest + interaction"))],
                loc="upper left", bbox_to_anchor=(.075, .214), ncol=2, frameon=False,
                fontsize=8, handlelength=1.5, columnspacing=1.1, borderaxespad=0.)
    for i, (model, term) in enumerate((("M3", "gamma"), ("M4", "gamma"), ("M4", "delta"))):
        interval(right, model, term, i)
    right.set_yticks(range(3), ("Foliage centroid\n(M3)", "Foliage centroid\n(M4)", "Digit 5 / forearm\n× foliage centroid (M4)"))
    right.set_ylim(2.5, -.55)
    right.set_title("B  Forest and interaction terms", loc="left", pad=12, fontweight="bold")
    footer(fig,
           "Points: posterior medians. Bars: 95% equal-tailed credible intervals. Predictors are standardized over unique taxa or landscapes.",
           "Trait ratios are log transformed. The interaction uses standardized log(digit 5 / forearm) × standardized foliage centroid.",
           "Full-data posterior description; this figure does not show held-out performance, independent validation, or causal effects.")
    save(fig, out, "bat_vertical_v10_full_fit_coefficients", title, receipt)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--mode", choices=("all", *MODE_LABELS), default="all")
    args = parser.parse_args()
    result = args.result_dir.resolve()
    out = args.output_dir.resolve() if args.output_dir else result / "figures"
    summary_path = result / "summary.json"
    require(summary_path.is_file(), "Run summarize.py before plotting")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    require(tuple(summary["models"]) == MODELS, "Unexpected model comparison roster")
    score_path, parameter_path = result / "per_landscape_scores.csv", result / "parameter_summary.csv"
    require(score_path.is_file() and parameter_path.is_file(), "Scorer tables are missing")
    scores, parameters = read_csv(score_path), read_csv(parameter_path)
    out.mkdir(parents=True, exist_ok=True)
    style()
    receipt = {"source_summary_status": summary["status"], "source_generated_utc": summary.get("generated_utc"),
               "source_sha256": {str(p.name): digest(p) for p in (summary_path, score_path, parameter_path)},
               "plot_code_sha256": digest(Path(__file__)), "figures": [], "skipped": [],
               "models_fitted": False, "scores_recomputed": False,
               "figure_policy": "Only complete supported CV modes; full-fit coefficients explicitly descriptive. Use only figures listed in this receipt."}
    if summary.get("full_fit", {}).get("complete") is True:
        coefficient_figure(summary, parameters, out, receipt)
    else:
        receipt["skipped"].append({"figure": "full_fit_coefficients", "reason": "full_model_gate_incomplete"})
    modes = MODE_LABELS if args.mode == "all" else (args.mode,)
    for mode in modes:
        info = summary.get("retrospective_cv", {}).get(mode, {})
        if info.get("complete") is not True or info.get("aggregate_scores_released") is not True:
            receipt["skipped"].append({"figure": mode, "reason": "incomplete_cv_no_aggregate_figure",
                                       "common_panel_folds": len(info.get("common_diagnostic_passed_fold_ids", [])),
                                       "expected_panel_folds": info.get("expected_supported_panel_folds")})
            continue
        cv_figure(mode, info, scores, out, receipt)
    receipt["status"] = "FIGURES_RENDERED_FROM_RELEASED_COMPONENTS" if receipt["figures"] else "NO_RELEASED_COMPONENTS_TO_PLOT"
    receipt_path = out / "figure_receipt.json"
    receipt_path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": receipt["status"], "figures": [x["stem"] for x in receipt["figures"]],
                      "skipped": receipt["skipped"], "receipt": str(receipt_path)}, allow_nan=False))


if __name__ == "__main__":
    main()
