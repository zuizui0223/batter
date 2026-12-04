"""Compare capture, time, and food margins and test rank portability across sites."""
import csv
from collections import defaultdict
from statistics import mean

from extract_pairs import HERE, ROSTER, read_csv, species_id


def save(rows, name):
    with (HERE / name).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def shared_mass(a, b):
    return sum(min(x / sum(a), y / sum(b)) for x, y in zip(a, b))


def compare_itaya():
    table = read_csv(HERE / "itaya_table2.csv")
    species = {species_id(row["species"]): row for row in table}
    codes = {r["bat_code"]: species_id(r["species"]) for r in read_csv(HERE / "itaya_food_codes.csv")}
    foods = defaultdict(set)
    food_rows = read_csv(HERE / "itaya_food_appendix4.csv")
    for row in food_rows:
        for code in row["bat_codes"].split():
            foods[codes[code]].add(row["plant_id"])
    reported = {(r["a"], r["b"]): r for r in read_csv(HERE / "itaya_reported_overlap.csv")}
    layers = ["pooled_low", "pooled_high"]
    times = ["night_18_20", "night_20_22", "night_22_24"]
    # Cuadro 2 gives identical bat totals on each marginal measurement.
    assert [sum(int(r[k]) for r in table) for k in layers + times] == [111, 84, 118, 42, 35]
    assert all(sum(int(r[k]) for k in layers) == sum(int(r[k]) for k in times) for r in table)
    assert len(food_rows) == 49 and len(foods) == 15
    result = []
    for pair in read_csv(ROSTER):
        a, b = pair["a"], pair["b"]
        if not {a, b} <= species.keys() or not {a, b} <= foods.keys():
            continue
        lists = [[int(species[s][k]) for k in keys] for s in (a, b) for keys in (layers, times)]
        az, at, bz, bt = lists
        common = len(foods[a] & foods[b])
        union = len(foods[a] | foods[b])
        reference = reported[(a, b)]
        assert common == int(reference["published_shared_foods"])
        result.append(dict(
            a=a, b=b, forest="Rio_Itaya", captured_a=sum(az), captured_b=sum(bz),
            height_shared_mass=round(shared_mass(az, bz), 6),
            first_six_hours_shared_mass=round(shared_mass(at, bt), 6),
            diet_food_types_a=len(foods[a]), diet_food_types_b=len(foods[b]),
            diet_shared_types=common, diet_union_types=union,
            diet_jaccard=round(common / union, 6), diet_pianka_published=reference["published_pianka"],
        ))
    save(result, "itaya_axes.csv")


def upper_use(row, suffix):
    low = int(row["low_" + suffix]) / float(row["effort_low"])
    high = int(row["high_" + suffix]) / float(row["effort_high"])
    return high / (low + high)


def forest_transfer():
    # Average by treatment first so that logged and unlogged grids are one training forest.
    results = []
    data = read_csv(HERE / "paired_counts.csv")
    for threshold in (1, 5, 10):
        panels = defaultdict(lambda: defaultdict(list))
        for r in data:
            if min(int(r["low_" + s]) + int(r["high_" + s]) for s in ("a", "b")) < threshold:
                continue
            panels[(r["a"], r["b"])][r["forest"]].append(upper_use(r, "b") - upper_use(r, "a"))
        for (a, b), sites in panels.items():
            for site, obs in sites.items():
                other = [mean(values) for name, values in sites.items() if name != site]
                if not other:
                    continue
                observed = mean(obs)
                prediction = mean(other)
                results.append(dict(
                    a=a, b=b, minimum_each_species_per_condition=threshold,
                    held_forest=site, n_train_forests=len(other),
                    observed_upper_b_minus_a=round(observed, 6),
                    prediction_other_forests=round(prediction, 6),
                    absolute_error=round(abs(prediction - observed), 6),
                    zero_difference_absolute_error=round(abs(observed), 6),
                ))
    save(results, "field_rank_holdout.csv")


if __name__ == "__main__":
    compare_itaya()
    forest_transfer()
