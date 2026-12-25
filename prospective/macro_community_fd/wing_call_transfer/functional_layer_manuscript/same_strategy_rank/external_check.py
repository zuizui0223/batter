"""Check both wing-complete capture pairs against the archived Iwokrama bounds."""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
records = pd.read_csv(HERE / "predictions.csv")
pairs = records.query("method=='capture' and cutoff==5 and roster=='wing_available' and holdout=='forest_and_pair_species'")
bounds = pd.read_csv(HERE.parent / "guianas_layer_forecast/iwokrama_denominators.csv").set_index("species",verify_integrity=True)
checks = []
for (a, b), group in pairs.groupby(["a","b"]):
    prob = group.BM_wing.mean()
    entry = dict(a=a, b=b, predicted_a_above_b=prob, a_in_table=a in bounds.index, b_in_table=b in bounds.index)
    for label, species in [("a",a),("b",b)]:
        if species in bounds.index:
            entry[label+"_minimum"] = int(bounds.loc[species,"minimum"])
    if a not in bounds.index or b not in bounds.index:
        entry["status"] = "incomplete_species_pair"
    elif min(entry["a_minimum"],entry["b_minimum"]) < 5:
        entry["status"] = "insufficient_minimum_records"
    else:
        left, right = bounds.loc[a], bounds.loc[b]
        low = left.corrected_q_min - right.corrected_q_max
        high = left.corrected_q_max - right.corrected_q_min
        entry.update(gap_lower=low,gap_upper=high)
        entry["status"] = "ambiguous_rank" if low <= 0 <= high else "scored"
        if entry["status"] == "scored":
            entry["correct"] = (prob > .5) == (low > 0)
    checks.append(entry)
assert len(checks) == 2
pd.DataFrame(checks).to_csv(HERE / "external_check.csv",index=False,float_format="%.12g")
