"""Draw the saved call-frequency × relative-foliage association; no model fits.

Sources are the results frozen at f97d8e070eb8cf01b38bd92fba2f77bc80f0d124.
Run this file from any working directory. The plotting CSV preserves every
estimate and conditional interval in the two panels, including nonsignificant
results. exp(beta) is an interaction ratio of odds ratios, not a probability.
"""
from hashlib import sha256
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from matplotlib.transforms import blended_transform_factory
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "capture_reproduction"
PINNED_SOURCES = {
    "outputs/coefficients.csv": "6d7af8052bf845e4077b699ba89b4a925d0b13bf09ced47abf0f75b60b2aa501",
    "outputs/permutation_summary.csv": "49c4f90bdccb20bc4b56e8c839e9e91a4eec88b498137fcdd50bd72a9148e857",
    "inputs/source_lock.json": "36ae0da91c661edba628ce2deb50396ce1b81242eaf520e34b1b871640298f5d",
}
SOURCE_COMMIT = "f97d8e070eb8cf01b38bd92fba2f77bc80f0d124"
TERM = "log_PF_x_U"
NAVY = "#153D59"
CHARCOAL = "#30353A"


def load_plotting_data():
    for relative, expected in PINNED_SOURCES.items():
        actual = sha256((SOURCE / relative).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Pinned input changed: {relative}: {actual}")
    coefficients = pd.read_csv(SOURCE / "outputs/coefficients.csv")
    selected = coefficients.loc[coefficients.term.eq(TERM)].set_index("analysis")
    if selected.index.duplicated().any():
        raise ValueError("The source contains duplicate analysis identifiers")
    lock = json.loads((SOURCE / "inputs/source_lock.json").read_text())
    permutation = pd.read_csv(SOURCE / "outputs/permutation_summary.csv")
    primary_permutation = permutation.loc[
        permutation.term.eq(TERM) & permutation.statistic.eq("abs_wald_z")
    ]
    assert len(primary_permutation) == 1
    assert primary_permutation.iloc[0].failed == 0
    assert primary_permutation.iloc[0].permutations == 4999

    main = [
        ("primary", f"Main analysis ({lock['n_species']} species)"),
        ("uncapped", f"Uncapped counts ({lock['n_species']} species)"),
        ("phyllostomidae", f"Phyllostomidae ({lock['subsets']['phyllostomidae']['species']} species)"),
        ("fruit_majority", f"Fruit-majority subset ({lock['subsets']['fruit_majority']['species']} species)"),
    ]
    forest_labels = {
        "Amana": "Amana", "BDFFP": "BDFFP", "Caparu": "Caparu",
        "Madre_Selva": "Madre Selva", "Mocoa": "Mocoa", "Paracou": "Paracou",
        "Paranapiacaba": "Paranapiacaba", "Pinkaiti": "Pinkaiti",
        "RioDoce": "Rio Doce", "Rio_Itaya": "Rio Itaya", "SaltoMorato": "Salto Morato",
    }
    groups = [
        ("forest_deletion", "Forest omitted (11 checks)",
         [("omit_forest_" + key, label) for key, label in forest_labels.items()]),
        ("genus_deletion_eight", "Genus omitted (8 checks)",
         [("omit_genus_" + genus, genus.capitalize()) for genus in
          ["artibeus", "carollia", "chiroderma", "molossus", "myotis", "phyllostomus", "saccopteryx", "sturnira"]]),
        ("vegetation_sensitivity", "Alternative foliage definition (2 checks)",
         [("vegetation_alternative", "Lower 0–5 m / upper 10–15 m"),
          ("vegetation_neighborhood", "3 × 3-cell mean profile")]),
    ]
    records = []
    for panel, pairs in [("A", main), ("B", [pair for _, _, pairs in groups for pair in pairs])]:
        for order, (analysis, label) in enumerate(pairs, start=1):
            source = selected.loc[analysis]
            records.append({
                "panel": panel, "display_order": order, "analysis": analysis,
                "group": source.group, "label": label, "term": TERM,
                "beta": source.estimate, "se": source.se, "conditional_wald_p": source.wald_p,
                "beta_ci95_lower": source.ci95_lower, "beta_ci95_upper": source.ci95_upper,
                "interaction_odds_ratio": np.exp(source.estimate),
                "interaction_or_ci95_lower": np.exp(source.ci95_lower),
                "interaction_or_ci95_upper": np.exp(source.ci95_upper),
                "source_commit": SOURCE_COMMIT,
            })
    table = pd.DataFrame(records)
    assert len(table) == 25 and (table.panel.eq("B").sum() == 21)
    assert table.analysis.nunique() == len(table)
    assert table.loc[table.panel.eq("B"), "group"].value_counts().to_dict() == {
        "forest_deletion": 11, "genus_deletion_eight": 8, "vegetation_sensitivity": 2,
    }
    assert (table.interaction_or_ci95_lower <= table.interaction_odds_ratio).all()
    assert (table.interaction_odds_ratio <= table.interaction_or_ci95_upper).all()
    # These are retained, not filtered or visually hidden.
    assert table.loc[table.panel.eq("B"), "beta_ci95_upper"].ge(0).sum() == 4
    return table, groups, lock


def draw_row(ax, row, y, color, size):
    estimate = row.interaction_odds_ratio
    ax.errorbar(
        estimate, y,
        xerr=np.array([[estimate - row.interaction_or_ci95_lower],
                       [row.interaction_or_ci95_upper - estimate]]),
        fmt="o", markersize=size, color=color, ecolor=color,
        elinewidth=1.15, capsize=2.2, capthick=1.0, zorder=3,
    )


def make_figure():
    table, groups, lock = load_plotting_data()
    table.to_csv(HERE / "plotting_data.csv", index=False, float_format="%.17g", lineterminator="\n")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.4,
        "axes.titlesize": 11.5, "axes.labelsize": 10,
        "xtick.labelsize": 9, "ytick.labelsize": 9.4,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "axes.unicode_minus": True, "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(7.5, 10.7), facecolor="white")
    grid = fig.add_gridspec(2, 1, height_ratios=[4.6, 26.2],
                            left=0.425, right=0.96, top=0.855, bottom=0.115,
                            hspace=0.27)
    ax_a = fig.add_subplot(grid[0])
    ax_b = fig.add_subplot(grid[1], sharex=ax_a)
    lower = np.exp(table.beta_ci95_lower.min() - 0.075)
    upper = np.exp(table.beta_ci95_upper.max() + 0.075)
    for ax in (ax_a, ax_b):
        ax.set_xscale("log")
        ax.set_xlim(lower, upper)
        ax.xaxis.set_major_locator(FixedLocator([0.4, 0.6, 0.8, 1.0, 1.2]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:.1f}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.grid(axis="x", color="#E8EBED", linewidth=0.65, zorder=0)
        ax.axvline(1.0, color="#626B73", linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
        ax.tick_params(axis="y", length=0, pad=9)
        ax.tick_params(axis="x", length=3, color="#7A838A")
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
        ax.spines["bottom"].set_color("#9BA2A7")
        ax.spines["bottom"].set_linewidth(0.7)

    panel_a = table.loc[table.panel.eq("A")]
    y_a = np.arange(len(panel_a), 0, -1)
    for y, row in zip(y_a, panel_a.itertuples()):
        draw_row(ax_a, row, y, NAVY if row.analysis == "primary" else CHARCOAL,
                 6.2 if row.analysis == "primary" else 5.0)
    ax_a.set_yticks(y_a, panel_a.label)
    ax_a.set_ylim(0.35, 4.75)
    ax_a.tick_params(axis="x", labelbottom=False)
    ax_a.text(-0.71, 1.13, "A  Main analysis and subsets", transform=ax_a.transAxes,
              ha="left", va="bottom", fontsize=11.5, fontweight="bold", color=CHARCOAL)

    positions, labels, headers = [], [], []
    current_y = 24.8
    rows = table.loc[table.panel.eq("B")].set_index("analysis")
    for group, header, pairs in groups:
        headers.append((current_y, header))
        current_y -= 1.2
        for analysis, label in pairs:
            row = rows.loc[analysis]
            draw_row(ax_b, row, current_y, CHARCOAL, 4.7)
            positions.append(current_y)
            labels.append(label)
            current_y -= 1.0
        current_y -= 0.2
    ax_b.set_yticks(positions, labels)
    ax_b.set_ylim(current_y + 0.35, 26.25)
    label_transform = blended_transform_factory(ax_b.transAxes, ax_b.transData)
    for y, header in headers:
        ax_b.text(-0.71, y, header, transform=label_transform,
                  fontsize=9.6, fontweight="bold", color=CHARCOAL, ha="left", va="center")
    ax_b.text(-0.71, 1.045, "B  Sensitivity analyses", transform=ax_b.transAxes,
              ha="left", va="bottom", fontsize=11.5, fontweight="bold", color=CHARCOAL)
    ax_b.set_xlabel("Ratio of odds ratios, exp(β)  (log scale)", labelpad=10)

    fig.text(0.05, 0.971, "Call frequency × relative foliage distribution",
             ha="left", va="top", fontsize=14.2, fontweight="bold", color=NAVY)
    fig.text(0.05, 0.943, "Association with upper-to-lower capture odds",
             ha="left", va="top", fontsize=11.2, color=CHARCOAL)
    fig.text(0.05, 0.919,
             f"Main dataset: {lock['n_forests']} forests · {lock['n_species']} species · {lock['captures']:,} captures",
             ha="left", va="top", fontsize=9.5, color="#4F5961")
    fig.text(0.05, 0.043, "Points: estimates. Bars: conditional 95% confidence intervals.",
             ha="left", va="center", fontsize=9.0, color=CHARCOAL)
    fig.text(0.05, 0.024, "Models retain body mass, wing shape and phylogenetic effects; all 21 checks are shown.",
             ha="left", va="center", fontsize=8.7, color=CHARCOAL)
    title = "Call-frequency by relative-foliage interaction in upper-to-lower capture odds"
    fig.savefig(HERE / "call_vegetation_standalone.pdf",
                metadata={"Title": title, "Creator": "make_figure.py; saved estimates only", "CreationDate": None})
    fig.savefig(HERE / "call_vegetation_standalone.svg", metadata={"Title": title, "Date": None})
    svg = HERE / "call_vegetation_standalone.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    fig.savefig(HERE / "call_vegetation_standalone.png", dpi=300, metadata={"Title": title})
    plt.close(fig)
    print(json.dumps({"rows": len(table), "panel_B_checks": 21,
                      "shared_OR_limits": [lower, upper], "source_commit": SOURCE_COMMIT,
                      "output_stem": str(HERE / "call_vegetation_standalone")}, indent=2))


if __name__ == "__main__":
    make_figure()
