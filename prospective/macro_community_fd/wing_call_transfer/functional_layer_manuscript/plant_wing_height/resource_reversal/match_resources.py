"""Extract paired sources into small auditable tables. Pass a directory containing the pinned originals."""
from hashlib import sha256
from pathlib import Path
import re
import sys

import pandas as pd
import pymupdf

HERE = Path(__file__).resolve().parent
SOURCE_HASH = {
    "salto_thesis.pdf": "b2025aa0d33e8256f5a579777be9bf315244c662446ad8b2d77f5aa3095e8aba",
    "salto.txt": "5d2145aac9605d474333f3d560451a336254b529254be215bfcb244f06e2052c",
    "amfruit.pdf": "d064189b0e84a870171c34cc32301495067322017cc895e6157efafb76540aa2",
    "amseason.pdf": "af02da682abd9ac128649db3d0ffa21a0ebfebf68b1a1a840ac2af3dcf9c853f",
}


def extract_salto(folder):
    with pymupdf.open(folder / "salto_thesis.pdf") as doc:
        text = "\n".join(doc[i].get_text(sort=True) for i in [38, 39])
        rows = []
        for line in text.splitlines():
            m = re.match(r"^\s*([A-Z][a-z]+ [a-z]+)\s+.*?\s+((?:[\d-]+\s+){6}\d+)\s*$", line)
            if m:
                ns = [int(n) if n != "-" else 0 for n in m[2].split()]
                assert sum(ns[:6:2]) == ns[-1]
                rows.append([m[1].lower().replace(" ", "_"), *ns[:6:2]])
        catch = pd.DataFrame(rows, columns=["species", "low", "middle", "high"])
        assert len(catch) == catch.species.nunique() == 25
        assert catch.iloc[:, 1:].sum().tolist() == [473, 437, 290]
        catch["effort_m2h_per_layer"] = 52020
        catch.to_csv(HERE / "salto_captures.csv", index=False)
        rows = []
        for line in doc[93].get_text(sort=True).splitlines():
            vals = line.strip().split()
            if len(vals) == 7 and all(re.fullmatch(r"\d+,\d+", v) for v in vals[1:]):
                rows.append([float(v.replace(",", ".")) for v in vals[1:]])
        assert len(rows) == 12
        ripe = pd.DataFrame(rows, columns=[f"{stage}_{layer}" for stage in ("unripe", "ripe")
                                           for layer in ("low", "middle", "high")])
        ripe.insert(0, "month", pd.period_range("2013-09", periods=12, freq="M").astype(str))
        ripe.to_csv(HERE / "salto_monthly_supply.csv", index=False)
    d = pd.read_csv(folder / "salto.txt", sep="\t", index_col=0)
    d.columns = d.columns.str.strip().str.lower()
    d = d.rename(columns={"demanura_cinerea": "dermanura_cinerea", "vampyressa_pussila": "vampyressa_pusilla"})
    genus = d.groupby(d.index.str.strip().str.split("_").str[0].str.lower()).sum().T
    genus.index.name = "species"
    genus["all_interactions"] = genus.sum(axis=1)
    genus.to_csv(HERE / "salto_diet_genus.csv")


def extract_amana(folder):
    with pymupdf.open(folder / "amfruit.pdf") as doc:
        drawings = doc[7].get_drawings()
    rows = []
    groups = [
        ("high", ["cecropia", "ficus"], list(range(16, 28)), 3.865),
        ("low", ["vismia", "piper"], [109, 110, 112, 114, 115, 117, 119, 121, 123, 125, 127, 129], 23.231)
    ]
    for layer, genera, indices, points_per_plant in groups:
        for j, idx in enumerate(indices):
            bar = drawings[idx]
            assert bar["fill"] is not None and max(bar["fill"]) < .15
            h = bar["rect"].height
            # A vector sliver (<0.05 pt) at the baseline is a plotted zero.
            mean = round(h / points_per_plant, 2) if h > .05 else 0
            rows.append([["tf", "igapo", "varzea"][j//4], ["banks", "matrix"][(j//2)%2],
                         layer, genera[j%2], mean, idx])
    pd.DataFrame(rows, columns=["habitat", "transect", "layer", "genus", "mean_fruiting_plants",
                                "pdf_drawing"]).to_csv(HERE / "amana_genus_supply.csv", index=False)
    # Figure 2, p. 683, rendered 1.6 pixels per PDF point. Symbol centres, not CI endpoints.
    # Coordinates refer to y from the top of the page. Two pixels correspond to ~150 fruits.
    rows = []
    for habitat, season, y_a, y_b in [
        ("tf", "wet", 341, 560), ("tf", "dry", 350, 605),
        ("igapo", "wet", 332, 563), ("igapo", "dry", 340, 604),
        ("varzea", "wet", 282, 548), ("varzea", "dry", 354, 608),
    ]:
        a = round((355-y_a)*16000/(355-141)/100)*100
        b = round((609-y_b)*16000/(609-395)/100)*100
        rows.append([habitat, season, a, b, y_a, y_b, habitat=="tf" or season=="dry"])
    pd.DataFrame(rows, columns=["habitat", "season", "A_axis_high_caption_low",
                                "B_axis_low_caption_high", "y_A_px", "y_B_px", "both_nets"]
                 ).to_csv(HERE / "amana_season_supply.csv", index=False)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    for name, expected in SOURCE_HASH.items():
        assert sha256((folder / name).read_bytes()).hexdigest() == expected, name
    extract_salto(folder)
    extract_amana(folder)
