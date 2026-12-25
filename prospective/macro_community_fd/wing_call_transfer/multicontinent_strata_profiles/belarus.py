"""External validation on complete simultaneous six-detector nights in the public Dryad preview."""
from itertools import product
from pathlib import Path
from sys import argv

import numpy as np
import pandas as pd

from score import LAYERS, ROOT, evaluate, model_data, predict


STRUCTURES = ["closed canopy", "gap"]
LEVELS = ["low", "mid", "high"]
# Single-species headers identifiable in the paper. Group and ambiguous labels are excluded.
CODES = {
    "Pnat": "pipistrellus_nathusii", "Ppyg": "pipistrellus_pygmaeus",
    "Vmur": "vespertilio_murinus", "Mnat": "myotis_nattereri",
    "Mdas": "myotis_dasycneme", "Bbar": "barbastella_barbastellus",
    "Mdau": "myotis_daubentonii", "Ppip": "pipistrellus_pipistrellus",
    "Enil": "eptesicus_nilssonii", "Nlei": "nyctalus_leisleri",
    "Nnoc": "nyctalus_noctula", "Eser": "eptesicus_serotinus",
    "Malc": "myotis_alcathoe",
}


def import_preview(path):
    from bs4 import BeautifulSoup

    page = BeautifulSoup(Path(path).read_bytes(), "html.parser")
    names = [cell.get_text(strip=True) for cell in page.select("th")]
    values = [[cell.get_text(strip=True) for cell in row.select("td")]
              for row in page.select("tbody tr")]
    valid = pd.DataFrame([row for row in values if len(row) == len(names)], columns=names)
    key = ["plot_def", "date", "structure", "height"]
    assert not valid.duplicated(key).any()
    expected = set(product(STRUCTURES, LEVELS))
    complete = [frame for _, frame in valid.groupby(key[:2])
                if set(zip(frame.structure, frame.height)) == expected]
    matched = pd.concat(complete).sort_values(key)
    assert (len(valid), len(matched), matched.plot_def.unique().tolist()) == (59, 42, ["E1"])
    matched.to_csv(ROOT / "belarus_matched_nights.csv", index=False)


def run():
    nights = pd.read_csv(ROOT / "belarus_matched_nights.csv")
    assert not nights.duplicated(["plot_def", "date", "structure", "height"]).any()
    assert nights.plot_def.nunique() == 1 and nights.date.nunique() == 7
    assert (nights.groupby("date").size() == 6).all()
    assert (nights.groupby(["structure", "height"]).size().reindex(
        pd.MultiIndex.from_product([STRUCTURES, LEVELS])) == 7).all()
    grouped = nights.groupby(["structure", "height"])[list(CODES)].sum().rename(columns=CODES)
    data, models, rosters, kernel = model_data(regional=True)
    required = dict(rosters)["with_call"]
    european = data.loc[data.forest.eq("Bavarian")].dropna(subset=required + ["tip"])
    total = data[LAYERS].sum(axis=1)
    reference = pd.read_csv(ROOT / "regional_predictions.csv").query(
        "held_forest == 'Bavarian' and roster == 'with_call'")
    results, prediction_rows = [], []
    for cutoff in (5, 10):
        train = data.loc[data.forest.eq("Amana") & (total >= cutoff)].dropna(subset=required + ["tip"])
        profiles = {s: grouped.loc[s].reindex(LEVELS).T.set_axis(LAYERS, axis=1)
                    for s in STRUCTURES}
        eligible = {s: set(p.index[p.sum(axis=1) >= cutoff]) for s, p in profiles.items()}
        reference_cut = reference[reference.threshold.eq(cutoff)]
        for structure, frame in profiles.items():
            test = european.drop(columns=LAYERS).merge(frame, left_on="species", right_index=True,
                                                       validate="one_to_one")
            assert set(train.species).isdisjoint(test.species)
            for roster, named in [("within_structure", eligible[structure]),
                                  ("same_species_both", set.intersection(*eligible.values()))]:
                take = test[test.species.isin(named)].sort_values("species")
                for model in ("base", "aspect", "aspect_diet_call"):
                    key = dict(threshold=cutoff, structure=structure, roster=roster, model=model,
                               train=len(train), identified_ge_threshold=len(named), test=len(take),
                               also_scored_in_bavaria=int(take.species.isin(reference_cut.species).sum()))
                    if len(take) < 3:
                        results.append(key)
                        continue
                    # Seven simultaneous nights at each height imply equal nominal effort ratios.
                    lp = predict(train, take, models[model], kernel, test_log_effort=np.zeros(3))
                    probs = pd.DataFrame(np.exp(lp), columns=LAYERS, index=take.species)
                    frozen = reference_cut.loc[reference_cut.model.eq(model)].set_index("species")
                    shared = probs.index.intersection(frozen.index)
                    np.testing.assert_allclose(probs.loc[shared], frozen.loc[shared, LAYERS], atol=1e-8)
                    losses, pair_error = evaluate(take, lp)
                    results.append(dict(**key, log_loss=losses.mean(), species_pair_clr_mse=pair_error))
                    for row in take.itertuples():
                        prediction_rows.append(dict(**key, species=row.species,
                            **{f"observed_{v}": getattr(row, v) for v in LAYERS},
                            **{f"predicted_{v}": probs.loc[row.species, v] for v in LAYERS}))
    pd.DataFrame(results).to_csv(ROOT / "belarus_scores.csv", index=False, float_format="%.10g")
    pd.DataFrame(prediction_rows).to_csv(ROOT / "belarus_predictions.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    if len(argv) > 1:
        import_preview(argv[1])
    run()
