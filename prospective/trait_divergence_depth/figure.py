"""Render saved outcomes only; never rerun model fits or simulations."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
DEST = HERE / "figures"
COLORS = {"height": "#16877B", "wing": "#3566A3", "voice": "#CF7627"}
LABELS = {"height": "Vertical capture allocation", "wing": "Wing aspect ratio", "voice": "Peak call frequency"}


def main():
    DEST.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})
    trait = pd.read_csv(OUT / "trait_depths.csv").query("scenario=='primary'")
    tests = pd.read_csv(OUT / "tree_tests.csv").query("scenario=='primary'")
    summary = pd.read_csv(OUT / "summary_tests.csv")
    events = pd.read_csv(OUT / "diet_events.csv.gz").query("root_prior=='uniform'")
    fig, axs = plt.subplots(2, 2, figsize=(12.0, 9.0), gridspec_kw={"hspace": .42, "wspace": .34})
    ax = axs[0, 0]
    for k, name in enumerate(("height", "wing", "voice")):
        g = trait.query("trait==@name").sort_values("tree")
        jitter = np.linspace(-.18, .18, len(g))
        ax.scatter(g.D, k+jitter, color=COLORS[name], alpha=.65, s=25, edgecolor="none")
        ax.plot([g.D.min(), g.D.max()], [k, k], color=COLORS[name], lw=1, alpha=.4)
        ax.plot(g.D.median(), k, "|", ms=18, mew=2.2, color="#20252B")
        ax.plot(g.loc[g.tree.eq(25), "D"], [k], marker="D", ms=7, mfc="white", mec=COLORS[name], mew=1.5)
    ax.set(yticks=range(3), yticklabels=[LABELS[k] for k in ("height", "wing", "voice")],
           xlabel="Contrast-weighted node depth, D", xlim=(0, .44), ylim=(2.45, -.55))
    ax.set_title("A  Trait depth depends on the tree", loc="left", fontweight="bold", pad=12)
    ax.legend(handles=[Line2D([], [], marker="o", color="none", mfc="#7A8390", mec="none", label="One dated tree"),
                       Line2D([], [], marker="D", color="none", mec="#555", mfc="white", label="Reference tree 25")],
              loc="lower right", frameon=False, fontsize=8.5)

    ax = axs[0, 1]
    pivot = tests.pivot(index="tree", columns="comparison", values="difference_D")
    ax.axhline(0, color="#98A0A8", lw=1, ls="--"); ax.axvline(0, color="#98A0A8", lw=1, ls="--")
    ax.scatter(pivot.height_minus_voice, pivot.wing_minus_voice, s=40, color="#515D6B", alpha=.7)
    ref = pivot.loc[25]
    ax.scatter([ref.height_minus_voice], [ref.wing_minus_voice], s=100, marker="D", color="white", edgecolors="#262C34", linewidths=1.6)
    ax.annotate("Reference tree", (ref.height_minus_voice, ref.wing_minus_voice), xytext=(8, -20), textcoords="offset points", fontsize=8.5)
    ax.set(xlabel="Vertical allocation − voice, ΔD", ylabel="Wing − voice, ΔD", xlim=(-.19, .12), ylim=(-.045, .16))
    ax.text(.98, .96, "Both differences positive", ha="right", va="top", transform=ax.transAxes, fontsize=8.5, color="#55606C")
    ax.set_title("B  The paired order is not consistent", loc="left", fontweight="bold", pad=12)
    ax.text(.03, .03, "Cross-tree Holm p = 1.00 for both tests", ha="left", transform=ax.transAxes, fontsize=9,
            bbox={"boxstyle":"round,pad=.35", "fc":"#F3F5F7", "ec":"none"})

    ax = axs[1, 0]
    choices = [("primary", "All species (49)"), ("within_family", "Within-family nodes (49)"),
               ("phyllostomidae", "Phyllostomidae (37)"), ("repeated_forests", "Repeated forests (31)"),
               ("mass_adjusted", "Mass adjusted (40)")]
    for j, (scenario, _) in enumerate(choices):
        for offset, comparison, color in [(-.12, "height_minus_voice", COLORS["height"]),
                                           (.12, "wing_minus_voice", COLORS["wing"])]:
            row = summary.query("scenario==@scenario and comparison==@comparison").iloc[0]
            center = row.median_difference_D
            ax.errorbar(center, j+offset, xerr=[[center-row.min_difference_D], [row.max_difference_D-center]],
                        fmt="o", color=color, ms=4.5, lw=1.3, capsize=2)
    ax.axvline(0, color="#98A0A8", lw=1, ls="--")
    ax.set(yticks=range(len(choices)), yticklabels=[x[1] for x in choices],
           ylim=(4.55, -.65), xlim=(-.24, .21), xlabel="ΔD: median and full range across 20 trees")
    ax.set_title("C  Restricted cohorts do not resolve the order", loc="left", fontweight="bold", pad=12)
    ax.legend(handles=[Line2D([], [], color=COLORS["height"], marker="o", ms=4, label="Allocation − voice"),
                       Line2D([], [], color=COLORS["wing"], marker="o", ms=4, label="Wing − voice")],
              loc="lower left", frameon=False, ncol=2, fontsize=8)

    ax = axs[1, 1]
    bins = np.arange(0, 58.1, 2.)
    centers = (bins[:-1] + bins[1:]) / 2
    values = []
    for tree_id, g in events.groupby("tree_draw"):
        density = np.histogram(g.event_age_ma, bins)[0] / (999 * np.diff(bins))
        values.append(density)
        ax.plot(centers, density, color="#B5A3C1", alpha=.45, lw=.8)
    ref_events = events.loc[events.tree_draw.eq(25), "event_age_ma"]
    ref_density = np.histogram(ref_events, bins)[0] / (999 * np.diff(bins))
    ax.plot(centers, ref_density, color="#6C3F7D", lw=2, label="Reference tree 25")
    ax.set(xlabel="Mapped dietary transition age (Ma)", ylabel="Transitions per map per Myr", xlim=(0, 58), ylim=(0, None))
    ax.set_title("D  Diet is a separate, conditional reconstruction", loc="left", fontweight="bold", pad=12)
    ax.legend(handles=[Line2D([], [], color="#B5A3C1", lw=1, label="20 fixed trees"),
                       Line2D([], [], color="#6C3F7D", lw=2, label="Reference tree 25")], frameon=False, loc="upper right", fontsize=8.5)
    ax.text(.98, .72, "36 species; fruit dominance\n999 maps per tree\nRates fixed at their fitted values", transform=ax.transAxes,
            ha="right", va="top", fontsize=8.5)

    fig.suptitle("Matched-species trait differences across phylogenetic depth", x=.06, ha="left", y=.985, fontsize=16, fontweight="bold")
    fig.text(.06, .946, "49 bat species · 14 forests · 7,129 captures · 20 dated phylogenies", ha="left", fontsize=11, color="#59616C")
    fig.subplots_adjust(left=.18, right=.97, top=.88, bottom=.10)
    fig.text(.06, .035, "Tree ranges are not confidence intervals. D describes where contrasts lie on a tree, not when trait changes occurred.", fontsize=9, color="#59616C")
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(DEST / f"trait_depth_comparison.{suffix}", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Rendered PDF, SVG, and PNG from saved outcomes only.")


if __name__ == "__main__":
    main()
