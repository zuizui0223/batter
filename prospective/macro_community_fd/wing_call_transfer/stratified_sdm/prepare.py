"""Prepare species-level aggregates from archived tables (UTF-8 JSON, Crane CSV)."""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
V55B = ROOT.parent / "work/v55b_global"


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def make_rows(study, panel):
    for index, context in enumerate(panel["contexts"]):
        for species, *cells in panel["rows"]:
            if not re.fullmatch(r"[A-Z][a-z]+ [a-z]+", species):
                continue
            if species == "Artibeus jamaicensis" or (study == "Peters" and species == "Artibeus lituratus"):
                continue
            if study == "Silva":
                low, mid1, mid2, high, total = cells[index*5:index*5+5]
                upper = mid1 + mid2 + high
                if low + upper != total:
                    continue
            else:
                low, upper = cells[index*2:index*2+2]
            if low + upper >= 5:
                yield (study, context, panel["landscape"], species, low, upper)


def prepare(counts_path, peters_path, wings_path):
    panels = load(counts_path)
    panels["Peters"]["rows"] = [row[:5] for row in load(peters_path)["rows"]
                                if min(row[1:5]) > 0 and min(sum(row[1:3]), sum(row[3:5])) >= 5]
    assert len(panels["Peters"]["rows"]) == 7
    observations = pd.DataFrame(
        [row for study, panel in panels.items() for row in make_rows(study, panel)],
        columns=["study", "context", "landscape", "species", "lower", "upper"])
    observations["id"] = observations.species.str.lower().str.replace(" ", "_")
    wings = pd.read_csv(wings_path).rename(columns={"scientificName.iucn": "species"})
    data = observations.merge(wings[["species", "AR", "WL_N_m2", "mass_g_physical"]],
                              on="species", how="left", validate="many_to_one")
    with np.load(V55B / "macro_fd_v55b_phylo.npz") as trees:
        data["in_tree"] = data.id.isin(trees["names"])
    calls = pd.read_csv(V55B / "macro_fd_v55b_predictions.csv")
    cols = ["log_PF", "log_duration", "log_band"]
    calls = calls[["species", *cols]].drop_duplicates().rename(columns={"species": "id"})
    data.merge(calls, on="id", how="left", validate="many_to_one").to_csv(
        ROOT / "species_context.csv", index=False)


if __name__ == "__main__":
    prepare(*sys.argv[1:])
