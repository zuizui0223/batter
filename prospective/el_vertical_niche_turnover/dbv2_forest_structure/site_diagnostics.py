"""Range and count-uncertainty diagnostics on identical dyad/site support."""

import numpy as np
import pandas as pd

from data import KEY, contrasts, recurring


def map_ranges(mapped, field, available):
    keys = ["a", "b", "forest"]
    coordinates = mapped.dropna(subset=["map_delta"])[keys + ["map_delta"]]
    results = []
    for setting, cut, clean in [
        ("primary", 5, False),
        ("min10", 10, False),
        ("quality", 5, True),
        ("quality_min10", 10, True),
    ]:
        data, panels = contrasts(field, cut, clean)
        capture = data.query("method=='capture'").dropna(subset=["structure"])
        capture = recurring(capture[capture.a.isin(available) & capture.b.isin(available)])
        joined = capture.merge(coordinates, on=keys, validate="one_to_one")
        joined = recurring(joined)
        panel = panels[panels.method.eq("capture")].merge(joined[KEY], on=KEY, validate="many_to_one")
        # One draw vector per observed species/panel, reused across every pair it enters.
        rng = np.random.default_rng(104)
        sample = {}
        measured = field[field.method.eq("capture") & field.records.ge(cut)].sort_values(
            ["forest", "condition", "species"]
        )
        for r in measured.itertuples():
            scale = min(30, r.records) / r.records
            p = rng.beta(0.5 + scale * r.high, 0.5 + scale * r.low, 4000)
            sample[r.forest, r.condition, r.species] = 100 * p / (p + r.effort_ratio * (1 - p))
        for (a, b), g in joined.groupby(["a", "b"]):
            tie = panel[panel.a.eq(a) & panel.b.eq(b)]
            confidence = []
            for forest, rows in tie.groupby("forest"):
                draws = np.mean(
                    [
                        sample[forest, r.condition, b] - sample[forest, r.condition, a]
                        for r in rows.itertuples()
                    ],
                    axis=0,
                )
                confidence.append(((draws > 5).mean(), (draws < -5).mean()))
            pp, pm = np.max(confidence, axis=0)
            results.append(
                {
                    "setting": setting,
                    "a": a,
                    "b": b,
                    "sites": len(g),
                    "obs_min": g.delta.min(),
                    "obs_max": g.delta.max(),
                    "map_min": g.map_delta.min(),
                    "map_max": g.map_delta.max(),
                    "obs_span": np.ptp(g.delta),
                    "map_span": np.ptp(g.map_delta),
                    "obs_reversal": g.delta.min() < -5 - 1e-9 and g.delta.max() > 5 + 1e-9,
                    "map_reversal": g.map_delta.min() < -5 - 1e-9 and g.map_delta.max() > 5 + 1e-9,
                    "max_p_plus": pp,
                    "max_p_minus": pm,
                    "both_sides_90": min(pp, pm) >= 0.90,
                }
            )
    return pd.DataFrame(results)
