"""Plot observed rank transfer, its two reference distributions, and a three-forest example."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    bm = pd.read_csv(HERE / "bm_comparison.csv").query("metric == 'rank_pct'").set_index("method")
    labels = pd.read_csv(HERE / "label_check.csv").set_index("method")
    records = pd.read_csv(HERE.parent / "niche_complementarity/forest_pairs.csv")
    focal = records.query("a == 'myotis_riparius' and b == 'saccopteryx_bilineata' and method == 'acoustic'")
    focal = focal.set_index("forest").loc[["Amana", "BDFFP", "Nouragues"]]
    fig, (rank, pair) = plt.subplots(1, 2, figsize=(9.4, 3.7), layout="constrained")
    for y, method in enumerate(["capture", "acoustic"]):
        rank.plot([labels.at[method, "null_lower"], labels.at[method, "null_upper"]], [y-.075]*2,
                  color="#aaaeb1", lw=5, label="Shuffled species" if y == 0 else None)
        rank.plot([bm.at[method, "bm_lower"], bm.at[method, "bm_upper"]], [y+.075]*2,
                  color="#637eae", lw=5, label="Brownian model" if y == 0 else None)
        rank.scatter(bm.at[method, "observed"], y, color="#151f31", zorder=3, s=43,
                     label="Observed" if y == 0 else None)
    rank.axvline(50, color="#777", ls=":", lw=1, zorder=0)
    rank.set(yticks=[0, 1], yticklabels=["Capture", "Acoustic"], ylim=(-.45, 1.45),
             xlim=(20, 100), xlabel="Pairs ranked correctly in a held-out forest (%)")
    rank.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, -.54), ncol=2, fontsize=9)
    rank.set_title("A   Rank across forests", loc="left", weight="bold")
    y = np.arange(3)[::-1]
    pair.hlines(y, focal.upper_a*100, focal.upper_b*100, color="#b8b8b8", lw=2)
    pair.scatter(focal.upper_a*100, y, color="#b65822", marker="o", s=45, zorder=3, label="Myotis riparius")
    pair.scatter(focal.upper_b*100, y, color="#00756f", marker="s", s=43, zorder=3, label="Saccopteryx bilineata")
    pair.set(yticks=y, yticklabels=["Amanã", "BDFFP", "Nouragues"], ylim=(-.5, 2.5),
             xlim=(0, 100), xlabel="Effort-adjusted upper acoustic share (%)")
    pair.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, -.54), prop={"style": "italic", "size": 9})
    pair.set_title("B   One pair in three forests", loc="left", weight="bold")
    for ax in (rank, pair):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(HERE / "transfer.png", dpi=180, bbox_inches="tight", pad_inches=.12)
    plt.close(fig)


if __name__ == "__main__":
    main()
