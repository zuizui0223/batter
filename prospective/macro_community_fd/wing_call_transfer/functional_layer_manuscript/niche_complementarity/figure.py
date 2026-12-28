"""Display the comparison against the BM null and transfer errors for individual forests."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
COLORS = {"acoustic": "#23667e", "capture": "#a75837"}


def main():
    result = pd.read_csv(HERE / "primary.csv")
    scores = pd.read_csv(HERE / "trait_scores.csv")
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.2, 4.65), gridspec_kw={"width_ratios":[1.05, 1]})
    labels = []
    for i, row in enumerate(result.itertuples()):
        color = COLORS[row.method]
        left.hlines(i, row.null_lo, row.null_hi, color="#a4a4a4", lw=4, zorder=2)
        left.scatter(row.r, i, color=color, s=53, zorder=3)
        axis = "range" if row.axis == "range_d" else "climate"
        labels.append(f"{row.method.title()} · {axis}")
    left.set_yticks(range(4), labels)
    left.set_ylim(3.7, -.5)
    left.set_xlim(-.25, .25)
    left.set_xlabel("Forest-adjusted partial correlation")
    left.set_title("A   Horizontal vs vertical overlap", loc="left", fontweight="bold", fontsize=12)
    left.legend([Line2D([0],[0], color="#a4a4a4", lw=4), Line2D([0],[0], marker="o", ls="", color="#333333")],
                ["Central 95% of BM null", "Observed"], loc="lower left", bbox_to_anchor=(-.05,-.39), frameon=False)
    for i, (method, group) in enumerate(scores.groupby("method", sort=True)):
        gain = 100*(group["mean"] - group.add_both)
        y = i + np.linspace(-.13,.13,len(gain))
        for k, (_, row) in enumerate(group.iterrows()):
            right.scatter(gain.iloc[k], y[k], facecolors="white" if row.pairs == 1 else COLORS[method],
                          edgecolors=COLORS[method], s=43, linewidths=1.6, zorder=3)
        right.scatter(gain.mean(), i+.23, marker="D", s=35, color="#333333", zorder=3)
    right.set_ylim(1.53,-.38)
    right.set_yticks([0,1], ["Acoustic", "Capture"])
    right.set_xlim(-12,19)
    right.set_xlabel("Error reduction vs training mean (points)")
    right.set_title("B   Wing and call model in held-out forests", loc="left", fontweight="bold", fontsize=12)
    right.legend([Line2D([0],[0], marker="o", ls="", markerfacecolor="white", color="#333333"),
                  Line2D([0],[0], marker="D", ls="", color="#333333")],
                 ["One evaluable pair", "Equal-forest mean"], loc="lower left", bbox_to_anchor=(-.04,-.39), frameon=False)
    for ax in (left,right):
        ax.axvline(0,color="#777777",lw=1,ls="--",zorder=1)
        ax.spines[["left","top","right"]].set_visible(False)
        ax.tick_params(axis="y",length=0)
        ax.grid(axis="x",color="#dddddd",lw=.7,zorder=0)
    fig.subplots_adjust(left=.16,right=.98,top=.87,bottom=.29,wspace=.43)
    fig.savefig(HERE / "complementarity.png", dpi=170, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
