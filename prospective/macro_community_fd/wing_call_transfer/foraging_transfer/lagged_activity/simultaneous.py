"""Replay the earlier simultaneous separation contrast before and after location matching."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def compare(frame, cutoff):
    pivot = frame.pivot(index=["date","hour"], columns="species", values=["low","high"])
    total = pivot.high + pivot.low
    fractions = (pivot.high / total).where(total.ge(cutoff))
    hourly = frame.hour.ge(0).all()
    groups = (fractions.index.get_level_values("hour") if hourly else
              fractions.index.get_level_values("date").str[:7])
    values = []
    for a, b in combinations(fractions.columns, 2):
        matched = fractions[[a,b]].assign(block=groups).dropna()
        observed, permuted = [], []
        for _, group in matched.groupby("block"):
            if len(group) < 3:
                continue
            dist = np.abs(group[a].to_numpy()[:,None] - group[b].to_numpy()[None,:])
            same = np.diag(dist)
            observed.extend(same)
            permuted.extend((dist.sum(axis=1) - same) / (len(group) - 1))
        if observed:
            values.append(np.mean(observed) - np.mean(permuted))
    return len(values), np.mean(values) if values else np.nan


if __name__ == "__main__":
    rows = []
    for folder in [HERE, HERE / "recording_checked"]:
        panel = pd.read_csv(folder / "paired_windows.csv.gz")
        for (place, station), group in panel.groupby(["landscape", "station"]):
            for cutoff in [1,5,10]:
                count, effect = compare(group, cutoff)
                rows.append(dict(positions="published" if folder == HERE else "recording_checked",
                                 landscape=place, station=station, cutoff=cutoff, eligible_pairs=count,
                                 difference_pp=100 * effect))
    pd.DataFrame(rows).to_csv(HERE / "simultaneous_sensitivity.csv", index=False, float_format="%.12g")
