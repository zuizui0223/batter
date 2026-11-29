"""Post hoc one-provider-deleted estimates for the European paired-label analysis.

Place in the audit folder next to ../eu/bootstrap.py. Use the original eu/inputs.json
and its preparation step. Results measure leverage on fitted slopes, without isolating
observation method or providing confidence intervals.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "eu"))
from bootstrap import EuropeanModel

def run():
    model = EuropeanModel()
    focal = model.species.index("5218507")
    paired = (model.sa == focal) | (model.sb == focal)
    retained = np.ones(len(paired), dtype=bool)
    weights = model.weights(("mask", None, retained))
    full, start, _, _ = model.fit(weights)
    assert model.names[model.species[focal]] == "Plecotus auritus"
    assert abs(full[focal] - (-0.17384336072399598)) < 1e-7
    results = []
    for p in model.live_providers:
        deleted = model.provider == p
        keep = ~deleted
        point, _, info, _ = model.fit(model.weights(("mask", None, keep)), start)
        slope = point[:model.n]
        results.append({
            "provider_index": int(p),
            "deleted_pairs": int(deleted.sum()),
            "deleted_focal_pairs": int((deleted & paired).sum()),
            "deleted_share_of_focal_pair_weight": weights[deleted & paired].sum() / weights[paired].sum(),
            "retained_species": info["n_species"],
            "focal_r50": slope[focal],
            "focal_ascending_rank": int(1 + (slope < slope[focal]).sum()),
        })
    df = pd.DataFrame(results)
    assert df.deleted_focal_pairs.sum() == paired.sum()
    assert np.isclose(df.deleted_share_of_focal_pair_weight.sum(), 1)
    summary = {
        "post_hoc": True, "fit": "First stage reweighted and refitted at fixed 14-species roster, one provider deleted at a time",
        "pairs": int(len(retained)), "focal_pairs": int(paired.sum()),
        "providers": len(results), "providers_with_focal_pairs": int((df.deleted_focal_pairs > 0).sum()),
        "spatial_blocks_with_focal_pairs": int(np.unique(model.block[paired]).size),
        "focal_species_full_r50": float(full[focal]),
        "complete_roster_refits": int((df.retained_species == model.n).sum()),
    }
    ok = df[df.retained_species == model.n]
    summary.update(min_r50=float(ok.focal_r50.min()), max_r50=float(ok.focal_r50.max()),
                   lowest_count=int((ok.focal_ascending_rank == 1).sum()))
    return df, summary

if __name__ == "__main__":
    frame, report = run()
    out = Path(__file__).resolve().parent
    frame.to_csv(out / "provider_influence.csv", index=False)
    (out / "provider_influence.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
