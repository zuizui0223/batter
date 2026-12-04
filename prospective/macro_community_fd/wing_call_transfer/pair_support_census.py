"""Count recurring open/narrow species pairs within the same family and region."""
import csv
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

root = Path(__file__).resolve().parent
def rows(path):
    with (root / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

families = {}
for row in rows("work/v55b_global/macro_fd_v55b_predictions.csv"):
    species, family = row["species"], row["family"]
    assert family and families.setdefault(species, family) == family

strata = defaultdict(lambda: defaultdict(set))
for row in rows("outputs/global_trait_structure/forest_guild_predictions_family.csv"):
    if row["model"] == "wing" and float(row["penalty"]) == 1:
        key = row["roster"], row["region"], families[row["species"]]
        strata[key][row["label"]].add(row["species"])

counts = defaultdict(Counter)
for (roster, region, family), labels in strata.items():
    assert not labels["open"] & labels["narrow"]
    counts[roster].update(product(labels["open"], labels["narrow"]))

for roster, pairs in sorted(counts.items()):
    print(roster, "regional pairs", pairs.total(), "unique pairs", len(pairs),
          "pairs in multiple regions", sum(n > 1 for n in pairs.values()),
          "unique species", len({s for pair in pairs for s in pair}))
print("shared ordered pairs across rosters", len(counts["original"].keys() & counts["common_external"].keys()))
