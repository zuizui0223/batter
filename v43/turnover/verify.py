"""Independent v43 turnover recalculation, stdlib only. Pass path to v43/turnover."""
from collections import defaultdict
from csv import DictReader
from fractions import Fraction
from itertools import combinations, product
from math import log, log1p, asin, cos, radians, sin, sqrt
from pathlib import Path
from statistics import mean
import sys

here = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
data = here.parent.parent / "v42/data"


def read(path):
    with path.open(newline="") as fh:
        yield from DictReader(fh)


coords = {row["landscape_id"]: tuple(radians(float(row[k])) for k in ("lat", "lon"))
          for path in data.glob("locations_*.csv") for row in read(path)}


def km(f, g):
    a, b = coords[f]
    c, d = coords[g]
    return 12742*asin(sqrt(sin((a-c)/2)**2 + cos(a)*cos(c)*sin((b-d)/2)**2))


def sign(x):
    return int(x > 0) - int(x < 0)


def score(a, b):
    return 50 + 50*sign(a)*sign(b)


def bc(u, v):
    return sum(abs(u.get(k, 0) - v.get(k, 0)) for k in u.keys() | v.keys()) / 2


lookup = {"artibeus_watsoni": "dermanura_watsoni"}
for r in read(here.parent / "pooled/links.csv"):
    lookup[r["key"]] = lookup[r["source"]] = r["accepted"]
panels = {r["panel"]: r["forest"] for r in read(data / "capture.csv") if r["use"] == "True"}
counts = defaultdict(dict)
upper = defaultdict(dict)
ratios = {}
for r in read(data / "pair_decisions_v09.csv"):
    panel = r["panel_id"]
    if panel not in panels or r["method"] != "capture":
        continue
    if r["absolute_effort_ratio_conflict"] != "0" or not all(
        r[key] == "1" for key in ("paired_counts_known", "binomial_archive_key", "effort_ratio_consistent")
    ):
        continue
    effort = Fraction(r["effort_ratio"])
    u, l, n = (int(float(r[key])) for key in ("upper_count", "lower_count", "count_total"))
    if n < 1 or effort <= 0:
        continue
    species = lookup.get(r["taxon_key"], r["taxon_key"])
    assert u + l == n and species not in counts[panel] and panels[panel] == r["landscape_id"]
    assert ratios.setdefault(panel, effort) == effort
    counts[panel][species] = n
    if n >= 5:
        upper[panel][species] = 100*u/(u + effort*l)

# Store each signed difference and both-species-excluded composition exactly as rationals.
observed = defaultdict(lambda: defaultdict(list))
for p, values in upper.items():
    for a, b in combinations(sorted(values), 2):
        other = {k: n for k, n in counts[p].items() if k not in (a, b)}
        total = sum(other.values())
        if total:
            observed[a, b][panels[p]].append((values[a] - values[b],
                                               {k: Fraction(n, total) for k, n in other.items()}, p))

all_scores, high_scores, low_scores, contrasts = [], [], [], []
all_high, all_low, pair_weighted_cov, pair_weighted_var = [], [], [], []
within_high, within_low, centered = [], [], []
heldout = defaultdict(list)
n_cells = n_held = n_panels = n_ties = n_3links = n_held_panels = 0
n_no_shared = n_tied_nearest = n_tied_geo = 0
links = defaultdict(list)
for pair, groups in observed.items():
    if len(groups) < 2:
        continue
    dist = {}
    controls = []
    high, low, x, y = [], [], [], []
    for f, g in combinations(groups, 2):
        d, scores = [], []
        link_data = []
        for (u, comp1, p), (v, comp2, q) in product(groups[f], groups[g]):
            n1, n2 = sum(counts[p][k] for k in comp1), sum(counts[q][k] for k in comp2)
            risk = sum(1/counts[h][s] for s in pair for h in (p, q))
            link_data.append((log1p(km(f, g)), abs(log(n1/n2)), abs(log(ratios[p]/ratios[q])),
                              risk, float(abs(abs(u) - abs(v)))))
            d.append(bc(comp1, comp2))
            scores.append(score(u, v))
            n_panels += 1
            n_ties += (u == 0 or v == 0)
        controls.append(tuple(map(mean, zip(*link_data))))
        dist[f, g] = dist[g, f] = mean(d)
        x.append(float(mean(d)))
        y.append(mean(scores))
        n_cells += 1
        if mean(d) >= Fraction(4, 5):
            high.append(mean(scores))
            links[tuple(sorted([f, g]))].append(mean(scores))
        else:
            low.append(mean(scores))
    all_scores.append(mean(y))
    if high:
        high_scores.append(mean(high))
        all_high.extend(high)
    if low:
        low_scores.append(mean(low))
        all_low.extend(low)
    if high and low:
        within_high.append(mean(high))
        within_low.append(mean(low))
        contrasts.append(mean(high) - mean(low))
    if len(groups) < 3:
        continue
    n_3links += len(x)
    block = [(xv*10, *control, yv) for xv, control, yv in zip(x, controls, y)]
    centers = list(map(mean, zip(*block)))
    centered.extend([(a - b)/sqrt(len(block)) for a, b in zip(row, centers)] for row in block)
    xm, ym = mean(x), mean(y)
    pair_weighted_cov.append(mean((a - xm)*(b - ym) for a, b in zip(x, y)))
    pair_weighted_var.append(mean((a - xm)**2 for a in x))

    # For each held-out forest, average donor gaps within each donor forest first.
    gaps = {f: mean(v for v, _, _ in rows) for f, rows in groups.items()}
    preds = defaultdict(list)
    for f, target in groups.items():
        n_held += 1
        n_held_panels += len(target)
        donors = set(groups) - {f}
        w = {g: 1 - dist[f, g] for g in donors}
        nearest = [g for g in donors if w[g] == max(w.values())]
        geo = {g: km(f, g) for g in donors}
        closest = [g for g in donors if geo[g] == min(geo.values())]
        n_tied_nearest += len(nearest) > 1
        n_tied_geo += len(closest) > 1
        n_no_shared += sum(w.values()) == 0
        base = mean(gaps[g] for g in donors)
        pred = {"equal": base, "weighted": sum(w[g]*gaps[g] for g in donors) / sum(w.values())
                if sum(w.values()) else base,
                "nearest_bc": mean(gaps[g] for g in nearest),
                "nearest_geo": mean(gaps[g] for g in closest)}
        for name, value in pred.items():
            preds[name].append(mean(score(value, gap) for gap, _, _ in target))
    for name, values in preds.items():
        heldout[name].append(mean(values))

print("n_rows n_captures", sum(map(len, counts.values())), sum(sum(g.values()) for g in counts.values()))
print("n_panel_links ties n_links", n_panels, n_ties, n_cells)
for key, values in [("overall", all_scores), ("ge80", high_scores), ("lt80", low_scores),
                    ("same_high", within_high), ("same_low", within_low),
                    ("diff_within", contrasts), ("ge80_forestpair", [mean(v) for v in links.values()]),
                    ("ge80_all", all_high), ("lt80_all", all_low)]:
    print(key, len(values), mean(values))
print("n_pairs n_links slope_per_.1", len(pair_weighted_cov), n_3links,
      0.1*sum(pair_weighted_cov)/sum(pair_weighted_var))
print("n_held n_held_panels n_fallback n_tie_bc n_tie_geo",
      n_held, n_held_panels, n_no_shared, n_tied_nearest, n_tied_geo)
for key, vals in heldout.items():
    print(key, len(vals), mean(vals), mean(vals) - mean(heldout["equal"]))

# Orthogonalize the BC vector against the four centered covariates.
def dot(a, b):
    return sum(v*w for v, w in zip(a, b))


def residual(a, b):
    scale = dot(a, b)/dot(b, b)
    return [v - scale*w for v, w in zip(a, b)]


x, geo, other, effort_diff, risk, gap, score_vec = zip(*centered)
print("gap_slope", dot(x, gap)/dot(x, x))
axes = []
for control in [geo, other, effort_diff, risk]:
    for axis in axes:
        control = residual(control, axis)
    axes.append(control)
    x = residual(x, control)
print("adjusted_slope", dot(x, score_vec)/dot(x, x))


def check(found, expected):
    assert abs(float(found)-float(expected)) < 1e-8, (found, expected)


if __name__ == "__main__":
    output = here/"results"
    primary = next(read(output/"sensitivity.csv"))
    assert (n_panels, n_ties, n_cells, n_3links, n_held, n_held_panels) == (1658,97,1421,1105,705,764)
    assert (len(all_scores), len(high_scores), len(within_low)) == (505,85,61)
    for name, values in [("overall",all_scores),("high_mean",high_scores),
                         ("low_mean",low_scores),("paired_change",contrasts),
                         ("paired_high",within_high),("paired_low",within_low),
                         ("high_link_mean",[mean(v) for v in links.values()])]:
        check(primary[name],mean(values))
    check(primary["slope"],.1*sum(pair_weighted_cov)/sum(pair_weighted_var))
    check(primary["adjusted"],dot(x, score_vec)/dot(x, x))
    check(primary["gap_slope"],dot([v[0] for v in centered],gap)/sum(v[0]**2 for v in centered))
    for row, name in zip(read(output/"prediction.csv"),("equal","weighted","nearest_bc","nearest_geo"),strict=True):
        check(row["pair_mean"],mean(heldout[name]))
    folds = list(read(output/"forecasts.csv"))
    assert len(folds) == len({(r["target"],r["pair"]) for r in folds}) == n_held
    for row in folds:
        candidates = set(row["donors"].split("|"))
        assert len(candidates)==int(row["n_train"]) and row["target"] not in candidates
        assert candidates|{row["target"]}==set(observed[tuple(row["pair"].split(" / "))])
    for row in read(output/"reference.csv"):
        if row["reference"] != "species_forest_shuffle":
            field = {"same_low":"paired_low","same_high":"paired_high",
                     "high":"high_mean","change":"paired_change"}.get(row["stat"],row["stat"])
            check(row["observed"],primary[field])
        assert int(row["draws"])==19999
    print("PASS independent counts, slopes, matched contrasts, held forests and predictions")
