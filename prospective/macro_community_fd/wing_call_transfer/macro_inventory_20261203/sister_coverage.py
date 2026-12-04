"""Audit published sister pairs against observed forest records, without refitting models."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PAPER = BASE / "functional_layer_manuscript"
GUIANAS = PAPER / "guianas_layer_forecast"
sys.path.insert(0, str(PAPER / "acoustic_resource_validation"))
from evolution import inputs


def survey_tables():
    field = inputs().rename(columns={"effort_ratio": "ratio"}).copy()
    field.loc[field.forest == "Catuaba", "ratio"] = .25
    field["sample"] = "13_landscapes"
    field["minimum"] = field.low + field.high
    field["both_layers"] = (field.low > 0) & (field.high > 0)
    field["q"] = (field.high + .5) / (field.high + .5 + field.ratio * (field.low + .5))
    p = pd.read_csv(GUIANAS / "paracou_t69.csv")
    p["minimum"] = p.low + p.high
    p["both_layers"] = (p.low > 0) & (p.high > 0)
    p["q"] = (p.high + .5) / (p.high + .5 + (2722 / 24957) * (p.low + .5))
    p = p.assign(forest="Paracou", method="capture", sample="external_exact")
    iw = pd.read_csv(GUIANAS / "iwokrama_appendix.csv").merge(
        pd.read_csv(GUIANAS / "iwokrama_denominators.csv"), on="species", validate="one_to_one")
    lower_percent = iw.percent_understorey_subset
    iw["both_layers"] = lower_percent.between(0, 100, inclusive="neither")
    iw["q"] = (100 - lower_percent) / ((100 - lower_percent) + (46 / 54) * lower_percent)
    iw = iw.assign(forest="Iwokrama", method="capture", sample="external_rounded")
    fields = ["species", "forest", "method", "sample", "minimum", "both_layers", "q"]
    observations = pd.concat([t[fields] for t in (field, p, iw)], ignore_index=True)
    assert not observations.duplicated(["species", "forest", "method"]).any()
    return observations


def main():
    atlas = pd.read_csv(BASE / "sister_species_layers/sisters.csv")
    assert atlas.sister_trees.ge(800).all() and len(set(atlas.a) | set(atlas.b)) == 2 * len(atlas)
    panel = survey_tables()
    totals = atlas[["a", "b", "family", "sister_trees", "age_ma", "age05_ma", "age95_ma"]].copy()
    totals["both_markers"] = np.minimum(atlas.markers_a, atlas.markers_b) > 0
    totals["both_ranges"] = np.minimum(atlas.cells_a, atlas.cells_b) > 0
    totals["range_intersection_cells"] = atlas.shared
    for label, features in {"wing": ["AR", "WL_N_m2"], "voice": ["PF", "duration", "Band"]}.items():
        cols = [f"{feature}_{suffix}" for feature in features for suffix in ("a", "b")]
        totals["paired_" + label] = atlas[cols].gt(0).all(axis=1)
    diets = pd.read_csv(PAPER / "traits.csv").set_index("species")
    food_columns = [c for c in diets.columns if c.startswith("det_") and c != "det_diet_breadth_n"]
    has_diet = diets[food_columns].notna().all(axis=1) & (diets[food_columns].sum(axis=1) > 0)
    totals["paired_diet_in_field_compilation"] = totals.a.isin(has_diet[has_diet].index) & totals.b.isin(has_diet[has_diet].index)
    events = []
    for (forest, method), g in panel.groupby(["forest", "method"]):
        records = g[g.minimum > 0].set_index("species")
        for pair in atlas[atlas.a.isin(records.index) & atlas.b.isin(records.index)].itertuples():
            a, b = records.loc[pair.a], records.loc[pair.b]
            events.append(dict(a=pair.a, b=pair.b, forest=forest, method=method, sample=a["sample"],
                minimum_a=a.minimum, minimum_b=b.minimum, both_taxa_both_layers=a.both_layers and b.both_layers,
                q_a=a.q, q_b=b.q, signed_gap_b_minus_a=b.q-a.q))
    events = pd.DataFrame(events).sort_values(["a", "b", "forest", "method"])
    for sample, mask in [("core", events["sample"].eq("13_landscapes")), ("external", events["sample"].ne("13_landscapes"))]:
        for threshold in (1, 5, 10):
            rows = events[mask & (events[["minimum_a", "minimum_b"]].min(axis=1) >= threshold)]
            counts = rows.groupby(["a", "b"]).size()
            totals[f"{sample}_panels_ge{threshold}"] = [counts.get(pair, 0) for pair in zip(totals.a, totals.b)]
    totals.to_csv(HERE / "sister_coverage.csv", index=False, float_format="%.10g")
    events.to_csv(HERE / "sister_observations.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
