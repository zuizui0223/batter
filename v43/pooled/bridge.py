"""Re-fit v43 named-pair predictions using an unpenalized intercept and ridge slope.

Usage: python3 bridge.py [path/to/v43/results/prediction_folds.csv]
The v43 cohort and evaluation weights are fixed. Test-forest status is known.
Training minimizes sum of squared errors plus lambda times the squared slope.
"""
import csv
import sys
from collections import defaultdict
from math import fsum, inf, isclose
from pathlib import Path
from statistics import mean


def default_path():
    here = Path(__file__).resolve().parent
    return here.parent / "results/prediction_folds.csv"


def evaluate(path):
    with path.open(newline="", encoding="utf-8") as src:
        rows = list(csv.DictReader(src))
    blocks = defaultdict(dict)
    for r in rows:
        block = blocks[r["focal"], r["partner"]]
        assert r["forest"] not in block and r["joint"] in {"True", "False"}
        block[r["forest"]] = r
    assert len(rows) == 105 and len(blocks) == 11
    assert len({(r["focal"], r["forest"]) for r in rows}) == 57
    w = [float(r["weight"]) for r in rows]
    assert isclose(fsum(w), 1)
    errors = {penalty: [] for penalty in (inf, 0, 1, 2, 4)}
    for r in rows:
        block = blocks[r["focal"], r["partner"]]
        train = set(block) - {r["forest"]}
        assert train == set(r["training"].split("|")) and len(train) == int(r["n_train"])
        x = [int(block[f]["joint"] == "True") for f in sorted(train)]
        y = [float(block[f]["observed_pp"]) for f in sorted(train)]
        xbar, ybar = mean(x), mean(y)
        xx = fsum((v - xbar)**2 for v in x)
        xy = fsum((v - xbar)*(z - ybar) for v, z in zip(x, y))
        assert xx > 0
        dx = int(r["joint"] == "True") - xbar
        for penalty in errors:
            pred = ybar + dx * xy / (xx + penalty)
            if penalty in (inf, 0):
                key = "baseline_pp" if penalty == inf else "conditional_pp"
                assert isclose(pred, float(r[key]), abs_tol=1e-8)
            errors[penalty].append(pred - float(r["observed_pp"]))
    def avg(values):
        return fsum(v * t for v, t in zip(values, w)) / fsum(w)
    for penalty, e in errors.items():
        mae, mse = avg(map(abs, e)), avg(z*z for z in e)
        if penalty == inf:
            base_mae, base_mse = mae, mse
        yield [penalty, mae, mse, mae-base_mae, 100*(mse/base_mse - 1)]


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["lambda", "mae_pp", "mse_pp2", "delta_mae_pp", "mse_change_pct"])
    out.writerows(evaluate(Path(sys.argv[1]) if len(sys.argv)>1 else default_path()))
