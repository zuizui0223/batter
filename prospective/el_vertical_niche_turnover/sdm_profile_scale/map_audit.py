"""Decompose the stored SDM and simulate the counting process on the very same survey rows."""

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.special import expit, logit

from inputs import grid, recurring, save


def audit(field, dyads, panels, sites):
    dyads = dyads[dyads.method == "capture"].copy()
    with grid() as ds:
        names = list(ds["species"][:])
        q = ds["upper_fraction"][list(ds["scenario"][:]).index("brownian")].filled(np.nan).astype(float)
        h = ds["horizontal_suitability"][:].filled(np.nan)
        ht = ds["canopy_height"][:].filled(np.nan)
        x, y = ds["x"][:], ds["y"][:]
    q = np.where(h > 0, q, np.nan)
    tr = Transformer.from_crs(4326, 6933, always_xy=True)
    positions = {}
    for forest in dyads.forest.unique():
        row = sites.loc[forest]
        px, py = tr.transform(row.lon, row.lat)
        j, i = np.argmin(abs(x - px)), np.argmin(abs(y - py))
        assert abs(x[j] - px) <= abs(x[1] - x[0]) / 2 and abs(y[i] - py) <= abs(y[1] - y[0]) / 2
        positions[forest] = (i, j)
    dyads["map_delta"] = [
        100 * (q[names.index(r.b)][positions[r.forest]] - q[names.index(r.a)][positions[r.forest]])
        for r in dyads.itertuples()
    ]
    target = recurring(dyads.dropna(subset=["map_delta"]))
    assert len(target) == 49
    coefs = {}
    for sp in sorted(set(target.a) | set(target.b)):
        field_q = q[names.index(sp)]
        ok = np.isfinite(field_q) & np.isfinite(ht)
        X = np.column_stack((np.ones(ok.sum()), ht[ok].astype(float)))
        b = np.linalg.lstsq(X, logit(field_q[ok]), rcond=None)[0]
        assert np.max(abs(expit(X @ b) - field_q[ok])) < 1e-6
        coefs[sp] = b
    rows = []
    for (a, b), g in target.groupby(["a", "b"]):
        canopy = np.array([ht[positions[f]] for f in g.forest])
        aa, ba = coefs[a]
        ab, bb = coefs[b]
        pred = 100 * (expit(ab + bb * canopy.astype(float)) - expit(aa + ba * canopy.astype(float)))
        np.testing.assert_allclose(pred, g.map_delta, atol=1e-4, rtol=0)
        root = (aa - ab) / (bb - ba) if abs(bb - ba) > 1e-12 else np.nan
        both = np.isfinite(q[names.index(a)] + q[names.index(b)])
        global_h = ht[both]
        global_delta = 100 * (q[names.index(b)][both] - q[names.index(a)][both])
        rows.append(
            {
                "a": a,
                "b": b,
                "forests": len(g),
                "min_canopy_m": canopy.min(),
                "max_canopy_m": canopy.max(),
                "slope_diff_logit_per_m": bb - ba,
                "crossing_canopy_m": root,
                "crosses_local": canopy.min() <= root <= canopy.max(),
                "crosses_common_domain": global_h.min() <= root <= global_h.max(),
                "logit_span": abs(bb - ba) * np.ptp(canopy),
                "map_span": np.ptp(g.map_delta),
                "map_common_domain_span": np.ptp(global_delta),
                "observed_span": np.ptp(g.delta),
                "observed_reverse": g.delta.min() < -5 and g.delta.max() > 5,
            }
        )
    save(pd.DataFrame(rows), "map_decomposition")
    # Sample once per species and condition; never sample a separate animal just because its partner changes.
    subset = panels.merge(target[["method", "a", "b", "forest"]], validate="many_to_one")
    counts = field[field.method == "capture"].set_index(["forest", "condition", "species"])
    keys = sorted({(r.forest, r.condition, s) for r in subset.itertuples() for s in (r.a, r.b)})
    rng = np.random.default_rng(10407)
    stats = []
    pair_checks = []
    for alternative in ["nominal", "cap30"]:
        draws = {}
        for f, c, s in keys:
            row = counts.loc[f, c, s]
            total = int(row.records)
            assert total == row.records
            n = total if alternative == "nominal" else min(30, total)
            share = q[names.index(s)][positions[f]]
            e = row.effort_ratio
            probability = e * share / (1 - share + e * share)
            upper = rng.binomial(n, probability, 5000)
            mult = min(30, n) / n
            h = upper * mult + 0.5
            l = (n - upper) * mult + 0.5
            draws[f, c, s] = 100 * h / (h + e * l)
        spans = []
        switches = []
        for (a, b), g in subset.groupby(["a", "b"]):
            samples = np.stack(
                [
                    np.mean([draws[f, c, b] - draws[f, c, a] for c in t.condition], axis=0)
                    for f, t in g.groupby("forest")
                ]
            )
            facts = (
                target[(target.a == a) & (target.b == b)].set_index("forest").loc[sorted(g.forest.unique())]
            )
            observed = np.ptp(facts.delta - facts.map_delta)
            sim = np.ptp(samples - facts.map_delta.to_numpy()[:, None], axis=0)
            pair_checks.append(
                {
                    "count_model": alternative,
                    "a": a,
                    "b": b,
                    "observed_residual_span": observed,
                    "simulated_median": np.median(sim),
                    "simulated_q975": np.quantile(sim, 0.975),
                    "upper_rank": (1 + sum(sim >= observed - 1e-9)) / (1 + len(sim)),
                }
            )
            spans.append(np.ptp(samples, axis=0))
            switches.append((samples.max(axis=0) > 5 + 1e-9) & (samples.min(axis=0) < -5 - 1e-9))
        for metric, sim, actual in [
            ("median_span_pp", np.median(spans, axis=0), np.median([r["observed_span"] for r in rows])),
            ("reversing_pairs", np.sum(switches, axis=0), sum(r["observed_reverse"] for r in rows)),
        ]:
            stats.append(
                {
                    "count_model": alternative,
                    "metric": metric,
                    "observed": actual,
                    "q025": np.quantile(sim, 0.025),
                    "median": np.median(sim),
                    "q975": np.quantile(sim, 0.975),
                    "upper_rank": (1 + sum(sim >= actual - 1e-9)) / (len(sim) + 1),
                }
            )
    save(pd.DataFrame(stats), "count_simulation")
    by_pair = pd.DataFrame(pair_checks).sort_values(["count_model", "upper_rank"])
    by_pair["holm"] = by_pair.groupby("count_model").upper_rank.transform(
        lambda p: np.minimum(1, np.maximum.accumulate(p.to_numpy() * np.arange(len(p), 0, -1)))
    )
    save(by_pair, "count_check_by_pair")
    return target
