"""Exact rational comparison of digit ratios & within-forest order. Pass path to v43/turnover."""
from io import StringIO
from contextlib import redirect_stdout
from collections import defaultdict
from fractions import Fraction
from statistics import mean
from itertools import combinations, product

with redirect_stdout(StringIO()):
    from verify import here, data, read, lookup, observed, score, sign, bc

digits = {}
for r in read(data/"digits.csv"):
    if r["source_flag"] == "ok":
        name = lookup.get(r["sp"], r["sp"])
        assert name not in digits
        digits[name] = Fraction(r["LD3"]) / Fraction(r["LD5"])
assert "artibeus_lituratus" not in digits

guild = {}
for r in read(data/"capture.csv"):
    if r["use"] == "True":
        s = lookup.get(r["sp"], r["sp"])
        guild[s] = ("fruit" if r["fruit"] and float(r["fruit"]) >= 50 else
                    "animal" if r["plant"] and float(r["plant"]) <= 0.2 else "other")


def average(data):
    return tuple(map(mean, zip(*data)))


def panel_result(x, y, direction):
    matches = score(x, direction), score(y, direction)
    return tuple(map(Fraction, [score(x, y), 100*(min(matches)==100),
                                100*(max(matches)==0), 100*(set(matches)=={0, 100}),
                                100*(50 in matches), mean(matches)]))


rows = defaultdict(lambda: defaultdict(dict))
for (a, b), groups in observed.items():
    if a not in digits or b not in digits or digits[a] == digits[b]:
        continue
    direction = sign(digits[a] - digits[b])
    labels = ["all"]
    if guild[a] == guild[b] and guild[a] != "other":
        labels.extend(["same_diet", guild[a]])
    if a.split("_")[0] == b.split("_")[0]:
        labels.append("congeneric")
    for f, g in combinations(sorted(groups), 2):
        panels = list(product(groups[f], groups[g]))
        dissim = mean(bc(v[1], w[1]) for v, w in panels)
        result = average([panel_result(v[0], w[0], direction) for v, w in panels])
        assert sum(result[1:5]) == 100
        assert result[0] == result[1] + result[2] + result[4]/2
        for label in labels:
            rows[label, "all"][a, b][f, g] = result
            if dissim >= Fraction(4, 5):
                rows[label, "high"][a, b][f, g] = result

print("subset area pairs links cells species score both_match both_oppose switch any_tie wing_score")
for (label, area), pairs in rows.items():
    stats = average([average(links.values()) for links in pairs.values()])
    print(label, area, len(pairs), len(set().union(*pairs.values())), sum(map(len, pairs.values())),
          len(set().union(*pairs)), *(float(v) for v in stats))

against = {(r["subset"], r["region"]): r for r in read(here/"results/wing.csv")}
assert rows.keys() == against.keys()
for key, pairs in rows.items():
    result = against[key]
    assert int(result["pairs"]) == len(pairs)
    assert int(result["links"]) == len(set().union(*pairs.values()))
    assert int(result["cells"]) == sum(map(len,pairs.values()))
    assert int(result["species"]) == len(set().union(*pairs))
    stats = average([average(links.values()) for links in pairs.values()])
    for field, expected in zip("score both_match both_oppose switch any_tie wing_score".split(), stats):
        assert abs(float(result[field])-float(expected)) < 1e-8, (field, key)
print("PASS rational digit comparison, names, nested means and all wing subsets")
