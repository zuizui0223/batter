"""Render saved acoustic-transfer results; no data fitting or optimization.

Run this script from any directory. Source hashes and each plotted confidence
interval are checked before PDF, SVG, PNG and an auditable plotting table are
written beside the script. The earlier capture estimate is rescaled, not refit.
"""
from hashlib import sha256
from pathlib import Path
import json
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
SOURCES = {
    "acoustic_validation/outputs/coefficients.csv": "469bb6c67094a4e936e58378bbaca8af73f6664ee24e18553312fa5884b26286",
    "acoustic_validation/outputs/observed_fits.json": "78c5dbc7e430156a7ddea18d35f5698421ad8800dce532018b5c5717b5408792",
    "acoustic_validation/source_lock.json": "4f922f39db417f4032d4833b99ba6f134ebff0a7a45c01ef52f2665ae430c5a1",
    "capture_reproduction/outputs/observed_fits.json": "1ff1762126eb5efc82507344e920fdb80687fdb24c4fb884746ea90450b26c27",
    "capture_reproduction/inputs/source_lock.json": "36ae0da91c661edba628ce2deb50396ce1b81242eaf520e34b1b871640298f5d",
    "acoustic_validation/outputs/permutation_summary.csv": "9b4a7a6c3bc53ab0d2761a0d71e357258945016c01ecd99510c6fc059474d711",
}
TERM = "log_PF_x_U"
XLIM = (-3.4, 1.4)


def checked_sources():
    for name, expected in SOURCES.items():
        actual = sha256((BASE / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Source changed: {name}; {actual}")


def frame():
    checked_sources()
    coefficients = pd.read_csv(BASE / "acoustic_validation/outputs/coefficients.csv")
    acoustic = json.loads((BASE / "acoustic_validation/outputs/observed_fits.json").read_text())
    lock = json.loads((BASE / "acoustic_validation/source_lock.json").read_text())
    capture = json.loads((BASE / "capture_reproduction/outputs/observed_fits.json").read_text())
    capture_scale = json.loads((BASE / "capture_reproduction/inputs/source_lock.json").read_text())
    factor = lock["capture_comparison"]["capture_beta_to_acoustic_unit_factor"]
    independent_factor = (lock["standardization"]["PF"]["sd_log"] / capture_scale["standardization"]["PF"]["sd_log"]
                          * lock["standardization"]["U"]["sd"] / capture_scale["standardization"]["profile"]["sd"])
    assert abs(factor - independent_factor) < 1e-14
    prior = capture["primary"]["coefficients"][TERM]
    rows = [dict(panel="A", order=0, analysis="capture_reference_rescaled", label="Capture reference · rescaled",
                 role="Existing capture reference; no new fit", forests=11, species=39, observations=136,
                 estimate=prior["estimate"]*factor, se=prior["se"]*factor,
                 ci95_lower=prior["ci95_lower"]*factor, ci95_upper=prior["ci95_upper"]*factor,
                 wald_p=prior["wald_p"], display_color="#707782", marker="D", hollow=True,
                 original_beta=prior["estimate"], scaling_factor=factor,
                 region_omitted="", source="capture_reproduction/outputs/observed_fits.json")]
    specs = [
        ("A", 1, "primary", "Acoustic primary", "Primary transfer test", "#1F2937", "o", False, ""),
        ("A", 2, "region_adjusted", "Region-adjusted", "Prespecified regional adjustment", "#007C83", "o", False, ""),
        ("A", 3, "uncapped_region_adjusted", "Region-adjusted · no count cap", "Prespecified count sensitivity", "#4E9498", "o", False, ""),
        ("A", 4, "new_forests_only_region_adjusted", "Three unshared forests¹", "Prespecified restricted subset; region-adjusted", "#75628F", "s", True, ""),
        ("B", 0, "omit_forest_Aargau_region_adjusted", "Omit Aargau", "Prespecified forest omission", "#5965A7", "o", False, "Europe"),
        ("B", 1, "omit_forest_Bavarian_region_adjusted", "Omit Bavarian", "Prespecified forest omission", "#5965A7", "o", False, "Europe"),
        ("B", 2, "omit_forest_Amana_region_adjusted", "Omit Amana", "Prespecified forest omission", "#BC792B", "o", False, "Neotropics"),
        ("B", 3, "omit_forest_BDFFP_region_adjusted", "Omit BDFFP", "Prespecified forest omission", "#BC792B", "o", False, "Neotropics"),
        ("B", 4, "omit_forest_Nouragues_region_adjusted", "Omit Nouragues", "Prespecified forest omission", "#BC792B", "o", False, "Neotropics"),
    ]
    for panel, order, analysis, label, role, color, marker, hollow, omitted in specs:
        c = coefficients.loc[(coefficients.analysis == analysis) & (coefficients.term == TERM)]
        assert len(c) == 1
        c = c.iloc[0]
        fit = acoustic[analysis]
        assert c.converged and fit["converged"] and fit["fit"]["converged"]
        for field in ("estimate", "se", "wald_p", "ci95_lower", "ci95_upper"):
            assert abs(c[field] - fit["fit"]["coefficients"][TERM][field]) < 1e-12
        rows.append(dict(panel=panel, order=order, analysis=analysis, label=label, role=role,
            forests=fit["design"]["forests"], species=fit["design"]["species"], observations=fit["design"]["rows"],
            **{field:float(c[field]) for field in ("estimate", "se", "ci95_lower", "ci95_upper", "wald_p")},
            display_color=color, marker=marker, hollow=hollow, original_beta=float(c.estimate), scaling_factor=1,
            region_omitted=omitted, source="acoustic_validation/outputs/coefficients.csv"))
    out = pd.DataFrame(rows)
    assert len(out) == 10 and out.analysis.nunique() == 10
    assert (out.ci95_lower <= out.estimate).all() and (out.estimate <= out.ci95_upper).all()
    assert out.ci95_lower.min() > XLIM[0] and out.ci95_upper.max() < XLIM[1]
    assert len(out[(out.panel == "B") & (out.estimate > 0)]) == 2
    return out, lock, factor


def number(value):
    return f"{value:.3f}".replace("-", "−")


def plot(data):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "acoustic-transfer-frozen-v1",
        "axes.unicode_minus": True, "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(10, 9.3), facecolor="white")
    gs = fig.add_gridspec(2, 3, width_ratios=(2.9, 4.4, 2.7),
                         left=.035, right=.975, top=.825, bottom=.18, hspace=.55, wspace=.025)
    fig.text(.035, .966, "Observed cross-method transfer not confirmed", fontsize=18, weight="bold", color="#172330")
    fig.text(.035, .925, "Call-frequency × upper-foliage allocation effects", fontsize=12, color="#526170")
    fig.text(.975, .925, "Points: coefficients   Bars: conditional 95% intervals", ha="right", fontsize=9.2, color="#526170")
    axes = {}
    for i, panel in enumerate(("A", "B")):
        label_ax = fig.add_subplot(gs[i, 0]); ax = fig.add_subplot(gs[i, 1]); stat_ax = fig.add_subplot(gs[i, 2])
        axes[panel] = (label_ax, ax, stat_ax)
        selected = data.loc[data.panel == panel].sort_values("order")
        for other in (label_ax, ax, stat_ax):
            other.set_ylim(-.57, 4.53)
        for other in (label_ax, stat_ax):
            other.set_xlim(0, 1); other.set_axis_off()
        ax.set_xlim(*XLIM); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_color("#9DA6AE")
        ax.set_xticks([-3, -2, -1, 0, 1]); ax.tick_params(axis="x", colors="#526170", labelsize=9)
        ax.grid(axis="x", color="#E8EBEF", linewidth=.8, zorder=0)
        ax.axvline(0, color="#67737E", linestyle=(0, (4, 3)), linewidth=1.2, zorder=1)
        stat_ax.text(1, 4.59, "Coefficient [95% interval]", ha="right", va="bottom", fontsize=9.0, color="#526170")
        for row in selected.itertuples():
            y = 4 - row.order
            label_ax.text(0, y+.075, row.label, fontsize=10.1, weight="bold" if row.analysis == "primary" else "normal", va="center", color="#172330")
            count_text = f"{row.forests} forests · {row.species} species"
            if panel == "B":
                count_text += "  |  " + row.region_omitted
            elif row.analysis == "new_forests_only_region_adjusted":
                count_text += "  |  region-adjusted"
            label_ax.text(0, y-.225, count_text, fontsize=8.25, va="center", color="#667584")
            ax.errorbar(row.estimate, y, xerr=[[row.estimate-row.ci95_lower], [row.ci95_upper-row.estimate]],
                fmt=row.marker, color=row.display_color, markerfacecolor="white" if row.hollow else row.display_color,
                markersize=7 if panel == "A" else 6.5, markeredgewidth=1.45, linewidth=1.65,
                capsize=3.2, capthick=1.1, zorder=4)
            stat_ax.text(1, y, f"{number(row.estimate)} [{number(row.ci95_lower)}, {number(row.ci95_upper)}]",
                         ha="right", va="center", fontsize=9.1, color="#263441")
        if panel == "A":
            for other in (label_ax, ax, stat_ax):
                other.axhline(3.49, color="#D9DFE5", linewidth=.7)
                other.axhline(.49, color="#D9DFE5", linewidth=.7)
        else:
            ax.set_xlabel("Interaction coefficient in fixed acoustic SD units", fontsize=10.2, labelpad=10, color="#263441")
        heading = ("A  Capture reference and acoustic estimates" if panel == "A" else
                   "B  One-forest omissions · region-adjusted model")
        fig.text(.035, ax.get_position().y1+.044, heading, fontsize=12.2, weight="bold", color="#172330")
    fig.text(.035, .100, "¹ Prespecified subset: Aargau, Bavarian and Nouragues; no forests shared with the capture cohort.",
             fontsize=9.1, color="#526170")
    fig.text(.035, .076, "The restricted interaction is identified by the two European forests; Nouragues adds no within-region gradient.",
             fontsize=9.1, color="#526170")
    fig.text(.035, .052, "All acoustic estimates retain the same 21-species / 5-forest scaling. The capture reference is rescaled, not refitted.",
             fontsize=9.1, color="#526170")
    fig.text(.035, .028, "Blue: European forest omitted. Ochre: Neotropical forest omitted. Positive and imprecise estimates are retained.",
             fontsize=9.1, color="#526170")
    fig.canvas.draw()
    for extension in ("pdf", "svg", "png"):
        target = HERE / f"acoustic_transfer.{extension}"
        if extension == "pdf":
            fig.savefig(target, metadata={"Creator": "Matplotlib; saved-result rendering only", "CreationDate": None, "ModDate": None})
        elif extension == "svg":
            fig.savefig(target, metadata={"Date": None, "Creator": "Matplotlib; saved-result rendering only"})
            target.write_text("\n".join(line.rstrip() for line in target.read_text().splitlines())+"\n")
        else:
            fig.savefig(target, dpi=300, metadata={"Software": "Matplotlib; saved-result rendering only"})
    plt.close(fig)


def main():
    data, lock, factor = frame()
    data.to_csv(HERE / "plotting_data.csv", index=False, float_format="%.17g", lineterminator="\n")
    plot(data)
    audit = {"status": "PASS_SAVED_ESTIMATES_ONLY", "models_fitted": 0, "plotted_estimates": len(data),
        "source_sha256": SOURCES, "capture_rescaling_factor": factor, "x_axis_limits": list(XLIM),
        "all_intervals_inside_plot": True, "positive_omission_estimates_retained": 2,
        "acoustic_scaling": lock["standardization"], "python": platform.python_version(),
        "numpy": np.__version__, "pandas": pd.__version__, "matplotlib": matplotlib.__version__,
        "png_dpi": 300, "figure_inches": [10, 9.3], "expected_png_pixels": [3000, 2790],
        "capture_note": "Existing 39-species/11-forest estimate and interval multiplied by acoustic/capture PF and U SD ratios; no refit or new test.",
        "subset_note": "Prespecified3-forest subset is not a replacement for the primary5-forest result. The two European forests identify the restricted interaction; the only Neotropical forest,Nouragues,adds no within-region vegetation gradient.",
        "ci_note": "Conditional normal-Wald intervals; estimated variance components treated as fixed."}
    (HERE / "figure_audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2)+"\n")
    files = {p.name: {"sha256": sha256(p.read_bytes()).hexdigest(), "bytes": p.stat().st_size}
             for p in sorted(HERE.iterdir()) if p.is_file() and p.name != "manifest.json"}
    (HERE / "manifest.json").write_text(json.dumps({"files": files, "source_sha256": SOURCES}, indent=2)+"\n")
    print(json.dumps({"status": audit["status"], "estimates": len(data), "capture_factor": factor,
                      "pdf": str(HERE / "acoustic_transfer.pdf"), "png": str(HERE / "acoustic_transfer.png")}))


if __name__ == "__main__":
    main()
