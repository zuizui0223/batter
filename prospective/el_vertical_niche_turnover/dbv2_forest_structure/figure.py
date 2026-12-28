"""Plot only capture pairs with map and observations at the same three or more forests."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from data import HERE


def short(name):
    genus, species = name.split("_", 1)
    return genus[0].upper() + ". " + species


def draw():
    obs = pd.read_csv(HERE / "map_at_sites.csv").dropna(subset=["map_delta"])
    pairs = pd.read_csv(HERE / "map_ranges.csv").query("setting=='primary'").sort_values(["obs_span", "a"])
    fig, ax = plt.subplots(figsize=(10.6, 5.9))
    labels = []
    for i, r in enumerate(pairs.itertuples()):
        g = obs[obs.a.eq(r.a) & obs.b.eq(r.b)]
        for offset, values, color, marker in [
            (0.13, g.observed, "#17686d", "o"),
            (-0.13, g.map_delta, "#bb5b20", "D"),
        ]:
            ax.hlines(i + offset, values.min(), values.max(), lw=1.25, color=color)
            ax.scatter(
                values,
                np.full(len(values), i + offset),
                color=color,
                marker=marker,
                s=20,
                edgecolors="white",
                linewidths=0.35,
                zorder=3,
            )
        labels.append(f"{short(r.a)}  /  {short(r.b)}  ({r.sites})")
    ax.axvspan(-5, 5, color="#e8e8e3", zorder=0)
    ax.axvline(0, color="#76766f", lw=0.7)
    ax.set_yticks(range(len(pairs)), labels, fontsize=9)
    ax.set_xlabel("Upper-stratum share of second species minus first (percentage points)", labelpad=9)
    ax.set_title(
        "Forest-to-forest differences in the field and in the two-layer SDM", loc="left", fontsize=14, pad=22
    )
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", alpha=0.15)
    legend = [
        Line2D([0], [0], marker=m, color=c, label=s, lw=1)
        for m, c, s in [
            ("o", "#17686d", "Observed captures"),
            ("D", "#bb5b20", "Model at the same locations"),
        ]
    ]
    ax.legend(handles=legend, frameon=False, loc="lower right", fontsize=8)
    fig.subplots_adjust(left=0.33, bottom=0.17, top=0.89, right=0.98)
    fig.text(
        0.02,
        0.025,
        "Parentheses give the number of forests per pair. The shaded band marks differences within ±5 points.",
        fontsize=9,
        color="#40443f",
    )
    fig.savefig(HERE / "field_and_sdm.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    draw()
