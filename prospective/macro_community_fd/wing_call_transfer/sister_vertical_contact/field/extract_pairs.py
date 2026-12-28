"""Recover local same-method coobservations by exact sister roster matching."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROSTER = HERE.parent.parent / "macro_inventory_20261203" / "sister_coverage.csv"


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def species_id(name):
    # Names occurring in the source tables under a different genus than the tree.
    alias = {
        "artibeus_glaucus": "dermanura_glauca",
        "artibeus_phaeotis": "dermanura_phaeotis",
        "vampyressa_brocki": "vampyriscus_brocki",
        "vampiressa_brocki": "vampyriscus_brocki",
    }
    key = name.lower().replace(" ", "_")
    return alias.get(key, key)


def pair_counts(filename, forest, efforts, source, table, lat, lon, precision, units):
    observed = {species_id(r["species"]): r for r in read_csv(HERE / filename)}
    results = []
    for pair in read_csv(ROSTER):
        a, b = pair["a"], pair["b"]
        if a not in observed or b not in observed:
            continue
        for condition, (effort_low, effort_high) in efforts.items():
            cells = [observed[sp][f"{condition}_{h}"] for sp in (a, b) for h in ("low", "high")]
            if any(cell == "" for cell in cells):
                continue
            low_a, high_a, low_b, high_b = map(int, cells)
            if min(low_a + high_a, low_b + high_b) == 0:
                continue
            results.append(dict(
                a=a, b=b, forest=forest, condition=condition, method="mist_net",
                low_a=low_a, high_a=high_a, low_b=low_b, high_b=high_b,
                effort_low=effort_low, effort_high=effort_high,
                effort_ratio=round(effort_high / effort_low, 9), effort_unit=units,
                source=source, table=table, lat=lat, lon=lon, location_precision=precision,
            ))
    return results


def main():
    # Peters gives mean effort per grid rounded to one decimal place.
    results = pair_counts(
        "pinkaiti_table1.csv", "Pinkaiti",
        {"logged": (5 * 158.4, 4 * 55.5), "unlogged": (5 * 198.9, 5 * 61.8)},
        "10.1111/j.1523-1739.2006.00526.x", "1", -7.683333, -51.866667,
        "study_station_1_arcminute", "12m_net_hours_approx",
    )
    results.extend(pair_counts(
        "madre_selva_table4.csv", "Madre_Selva", {"pooled": (620, 620)},
        "hdl:20.500.12737/5171", "4", -3.616833, -72.261667, "study_station",
        "net_hours",
    ))
    results.extend(pair_counts(
        "itaya_table2.csv", "Rio_Itaya", {"pooled": (648, 648)},
        "hdl:20.500.12737/2016", "2", -4.219408, -73.709638, "midpoint_Yanayacu_UTM18S_extent",
        "12m_net_hours",
    ))
    with (HERE / "paired_counts.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
