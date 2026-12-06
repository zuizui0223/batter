"""Plot the frozen FG4 primary contrast; this script does not fit models."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(sys.argv[1])
result = json.loads((root / "result.json").read_text())
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "svg.fonttype": "none"})
colors = {"canopy": "#BA5C42", "understory": "#087F8C"}
fig, axes = plt.subplots(1, 2, figsize=(12, 6.3), sharex=True)
for ax, frame, title in zip(axes, ["core", "broad"], ["Primary: 25 areas / 5 held regions", "Geography sensitivity: 30 areas / 6 held regions"]):
    data = result["frames"][frame]
    folds = data["held_folds"]
    positions = np.arange(len(folds) + 1)
    ax.axvline(0, color="#6E7781", linewidth=1.15)
    for guild, offset in [("canopy", -.12), ("understory", .12)]:
        q = data["guilds"][guild]["contrasts"]["own_vs_opposing_primary"]
        values = [q["fold_gains"][f] for f in folds]
        ax.scatter(values, positions[:-1] + offset, color=colors[guild], s=49, label=guild.capitalize(), zorder=4)
        ax.scatter(q["mean_gain"], positions[-1] + offset, color=colors[guild], marker="D", s=66, zorder=4)
        ax.annotate(f"{100*q['relative_gain']:.1f}% lower MSE", (q["mean_gain"], positions[-1]+offset),
                    xytext=(7, -4 if guild == "understory" else 3), textcoords="offset points",
                    fontsize=9, color=colors[guild])
    ax.axhline(len(folds) - .5, color="#CBD2D9", linewidth=.9)
    ax.set_yticks(positions, ["Region " + f for f in folds] + ["Equal-fold mean"])
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#E4E8ED", linewidth=.7)
    ax.set_axisbelow(True)
    ax.set_xlim(-.028, .155)
    ax.set_xticks([-.02, 0, .04, .08, .12])
    ax.set_xlabel("MSE of opposing food model minus MSE of own food model", fontsize=9)
    ax.set_title(title, fontsize=12, loc="left", pad=16)
axes[0].legend(loc="lower right", frameon=False, bbox_to_anchor=(.98, -.37), ncol=2)
fig.suptitle("Guild-specific food geography: prediction in held-out regions", fontsize=17, x=.065, ha="left", y=.975)
fig.text(.065, .92, "Positive values favor each bat's own food set. Both models include the same environment and food-plant background.", fontsize=10, color="#404B56")
fig.text(.065, .06, "Each point averages three species; each species averages the held areas equally. Region IDs are WGSRPD level 2.\n"
                     "Six species / four genera. Descriptive predictive comparison; no causal guild effect or p-value is inferred.",
         fontsize=9, color="#56616D", linespacing=1.6)
fig.subplots_adjust(top=.81, bottom=.22, left=.105, right=.975, wspace=.36)
fig.savefig(root / "primary_transfer.svg", metadata={"Date": None}, facecolor="white", bbox_inches="tight", pad_inches=.16)
fig.savefig(root / "primary_transfer.png", dpi=180, facecolor="white", bbox_inches="tight", pad_inches=.16)
print("Saved primary_transfer.svg and primary_transfer.png")
