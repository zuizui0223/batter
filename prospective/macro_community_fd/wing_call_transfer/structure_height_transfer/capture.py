"""Test species' wing and diet predictions in effort-matched capture data across continents."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "multicontinent_observed_strata"
sys.path.insert(0, str(OLD))
from extensions import capture_fit
from score import DIET, MASS, WING, tip


def run():
    meta = pd.read_csv(OLD / "forest_effort.csv")
    historical = pd.read_csv(OLD / "records.csv").merge(meta, on="study", validate="many_to_one")
    colombia = pd.read_csv(ROOT / "guacharacal.csv").assign(study="Guacharacal", continent="South_America",
        lower_effort=1246, upper_effort=890, canopy_height_m=np.nan)
    assert colombia[["lower", "upper"]].sum().tolist() == [60, 110] and len(colombia) == 13
    data = pd.concat([historical, colombia], ignore_index=True)
    assert not data.duplicated(["study", "species"]).any()
    data = data.merge(pd.read_csv(OLD / "traits.csv"), on="species", how="left", validate="many_to_one")
    data = data.merge(pd.read_csv(ROOT / "fruit_nectar.csv"), on="species", how="left", validate="many_to_one")
    data["tip"] = data.species.map(tip)
    regional = pd.read_csv(OLD / "regional_wings.csv").set_index("species")
    models = {"base": MASS, "wing": WING, "broad_diet": DIET, "fruit_nectar": DIET + ["det_fruit", "det_nect"]}
    results, predictions, coverage = [], [], []
    local = pd.read_csv(ROOT / "guacharacal_wings.csv").set_index("species")
    for roster in ["global", "regional_PH", "regional_PH_CO"]:
        frame = data.copy()
        if roster != "global":
            for col in WING:
                replacement = frame.species.map(regional[col]).where(frame.continent.eq("Asia"))
                frame[col] = replacement.fillna(frame[col])
                if roster == "regional_PH_CO":
                    replacement = frame.species.map(local[col]).where(frame.study.eq("Guacharacal"))
                    frame[col] = replacement.fillna(frame[col])
        frame[WING] = np.log(frame[WING])
        for cutoff in [5, 10]:
            abundant = frame[frame.lower + frame.upper >= cutoff]
            eligible = abundant.dropna(subset=models["fruit_nectar"] + ["tip"])
            for study, pool in abundant.groupby("study"):
                if roster == "regional_PH_CO" and study != "Guacharacal":
                    continue
                test = eligible[eligible.study.eq(study)]
                other = eligible[eligible.continent.ne(pool.continent.iloc[0]) & ~eligible.species.isin(test.species)]
                train = other[other.groupby("study").species.transform("size") >= 2]
                assert set(train.species).isdisjoint(test.species)
                key = dict(roster=roster, threshold=cutoff, study=study, eligible_counts=len(pool),
                           train_forests=train.study.nunique(), train_species=train.species.nunique(), test=len(test))
                ranges = {f"{col}_{label}_{end}": getattr(group[col], end)()
                          for group, label in [(train, "train"), (test, "test")]
                          for col in ["det_fruit", "det_nect"] for end in ["min", "max"]}
                coverage.append(dict(**key, **ranges))
                if len(test) < 3 or train.study.nunique() < 2:
                    continue
                offset = np.log(test.upper_effort / test.lower_effort)
                for model, cols in models.items():
                    logits = capture_fit(train, test, cols, None) + offset
                    residual = np.log((test.upper + .5) / (test.lower + .5)) - logits
                    loss = np.logaddexp(0, logits) - test.upper / (test.upper + test.lower) * logits
                    results.append(dict(**key, model=model, pair_logodds_mse=2 * residual.var(), log_loss=loss.mean()))
                    for row, probability in zip(test.itertuples(), expit(logits)):
                        predictions.append(dict(**key, model=model, species=row.species, lower=row.lower,
                            upper=row.upper, fruit=row.det_fruit, nectar=row.det_nect,
                            predicted_upper=probability))
    for name, items in [("capture_scores", results), ("capture_predictions", predictions),
                        ("capture_coverage", coverage)]:
        pd.DataFrame(items).to_csv(ROOT / (name + ".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
