"""Counting uncertainty and genuinely held-out gap changes from the same 11 capture dyads."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from inputs import HERE


def draw():
    spans = pd.read_csv(HERE / "map_decomposition.csv")
    sim = (
        pd.read_csv(HERE / "count_simulation.csv").query("metric=='median_span_pp'").set_index("count_model")
    )
    tests = pd.read_csv(HERE / "transition_predictions.csv").query(
        "setting=='primary' and mapped and model=='local_full'"
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.35), gridspec_kw={"width_ratios": [1, 1.12]})
    for i, key in enumerate(["map", "nominal", "cap30", "field"]):
        if key in sim.index:
            r = sim.loc[key]
            v = r["median"]
            a.hlines(i, r.q025, r.q975, color="#527491", linewidth=3)
            color = "#527491"
        else:
            v = spans.map_span.median() if key == "map" else spans.observed_span.median()
            color = "#393d44" if key == "map" else "#117368"
        a.scatter(v, i, c=color, s=42, zorder=3)
        a.annotate(f"{v:.1f}", (v, i), xytext=(0, 10), textcoords="offset points", ha="center", fontsize=9)
    a.set_yticks(range(4), ["SDM point estimates", "Simulated counts", "Simulated, cap 30", "Field counts"])
    a.set_ylim(3.55, -0.65)
    a.set_xlim(-2, 54)
    a.set_xlabel("Median within-pair range (pp)")
    a.set_title("A   Variation across forests", loc="left", weight="bold")
    col = np.where(tests.oriented_hit, "#cb571d", np.where(tests.obs_reversal, "#117368", "#a6b4be"))
    b.plot([-75, 75], [-75, 75], color="#54616c", ls="--", lw=0.8)
    b.axhline(0, color="#c8c8c8", lw=0.7)
    b.axvline(0, color="#c8c8c8", lw=0.7)
    b.scatter(
        tests.gap_change, tests.pred_gap_change, c=col, s=22, alpha=0.85, linewidths=0.3, edgecolors="white"
    )
    hits = tests[tests.oriented_hit]
    b.scatter(
        hits.gap_change,
        hits.pred_gap_change,
        c="#cb571d",
        marker="D",
        s=46,
        edgecolors="white",
        linewidths=0.6,
        zorder=5,
    )
    b.set(
        xlim=(-72, 72),
        ylim=(-72, 72),
        xlabel="Observed change in absolute gap (pp)",
        ylabel="Predicted change (pp)",
    )
    b.set_aspect("equal", adjustable="box")
    b.set_title("B   Two forests held out together", loc="left", weight="bold")
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.24, top=0.89, wspace=0.39)
    fig.text(
        0.02,
        0.058,
        "A: Bars show 95% of 5,000 simulated surveys.   B: One point per dyad and pair of forests (100 comparisons).",
        fontsize=8,
    )
    fig.text(
        0.02,
        0.014,
        "Teal and orange mark observed rank reversals beyond ±5 pp; orange marks a correctly predicted reversal.",
        fontsize=8,
    )
    fig.savefig(HERE / "compression_and_transfer.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    draw()
