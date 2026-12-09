"""Plot the fixed global strategy projection and the most widely repeated same-strategy pair."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    composition = pd.read_csv(HERE / "layer_composition.csv").query("setting == 'primary' and species >= 3")
    pairs = pd.read_csv(HERE / "same_strategy_pairs.csv").query("cutoff == 5 and method == 'capture'")
    iw = pd.read_csv(HERE / "iwokrama_pairs.csv").query("cutoff == 5")
    a, b = "artibeus_lituratus", "artibeus_obscurus"
    counts = pairs.groupby(["a", "b"]).forest.nunique()
    assert counts.loc[a, b] == counts.max() and (counts == counts.max()).sum() == 1
    obs = pairs[(pairs.a == a) & (pairs.b == b)].sort_values("forest")
    ext = iw[(iw.a == a) & (iw.b == b)].iloc[0]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.6), gridspec_kw={"width_ratios": [1.08, 1]})
    ax = axes[0]
    for y, method in enumerate(["acoustic", "capture"]):
        group = composition[composition.method == method].sort_values(["retained", "forest"])
        jitter = np.linspace(-.13, .13, len(group))
        ax.scatter(group.retained * 100, y + jitter, color=["#167082", "#ad5938"][y], s=40, zorder=3)
        ax.scatter(group.retained.mean() * 100, y + .27, marker="D", color="#222222", s=32, zorder=3)
    ax.set_yticks([0, 1], ["Acoustic (8 forests)", "Capture (7 forests)"])
    ax.set_ylim(1.52, -.43)
    ax.set_xlim(-3, 104)
    ax.set_xlabel("Species-level dissimilarity retained (%)")
    ax.set_title("A   Upper and lower layers", loc="left", fontweight="bold")
    ax.text(.02, .05, "Each circle represents one forest\nDiamonds show forest-weighted means", transform=ax.transAxes, fontsize=9)
    ax = axes[1]
    vals = np.r_[obs.observed.to_numpy(), ext.observed] * 100
    names = [str(x).replace("Amana", "Amanã").replace("RioDoce", "Rio Doce") for x in obs.forest] + ["Iwokrama"]
    for y, val in enumerate(vals):
        ax.hlines(y, 0, val, color="#bbbbbb", lw=1.25)
        ax.scatter(val, y, color="#ad5938" if y == 4 else "#167082", zorder=3, s=42)
    ax.scatter(ext.predicted * 100, 4, facecolors="white", edgecolors="#333333", marker="D", zorder=4, s=42)
    ax.set_yticks(np.arange(len(vals)), names)
    ax.set_ylim(5.3, -.6)
    ax.set_xlim(0, 42)
    ax.set_xlabel("Upper capture share difference (points)")
    ax.set_title("B   Two Artibeus species", loc="left", fontweight="bold")
    ax.text(.02, .04, "Filled points show observed gaps\nOpen diamond shows the four-forest forecast", transform=ax.transAxes, fontsize=9)
    for ax in axes:
        ax.grid(axis="x", color="#dddddd", lw=.7)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    fig.tight_layout(w_pad=2.1)
    fig.savefig(HERE / "global_to_forest.png", dpi=170, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
