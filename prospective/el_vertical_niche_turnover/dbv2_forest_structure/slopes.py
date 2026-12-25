"""Describe wing and voice coefficients in the joint within-pair fit, with forest omissions."""

import numpy as np
import pandas as pd

from models import Features, design, pair_center, ridge, scale_structure, weights


def slopes(frame, traits, cov):
    rows = []
    for method, part in frame.groupby("method"):
        for omit in [None, *sorted(part.forest.unique())]:
            g = part if omit is None else part[part.forest.ne(omit)]
            scale = scale_structure(g, "structure")[1]
            w = weights(g)
            group = g.groupby(["a", "b"]).ngroup().to_numpy()
            feat = Features(g, g, traits, cov)
            z = pair_center(g.structure.to_numpy(), group, w) / scale
            for absolute in [False, True]:
                y = abs(g.delta.to_numpy()) if absolute else g.delta.to_numpy()
                y = pair_center(y, group, w)
                base, ts = feat.components(g, absolute)
                beta = ridge(design(base, ts, [1, 2]) * z[:, None], y, w, 1)
                rows.append(
                    {
                        "method": method,
                        "outcome": "absolute" if absolute else "signed",
                        "omitted": omit or "none",
                        "forests": g.forest.nunique(),
                        "pairs": len(g[["a", "b"]].drop_duplicates()),
                        "structure_sd": scale,
                        "wing_beta": beta[-2],
                        "voice_beta": beta[-1],
                        "trait_correlation": np.corrcoef(feat.traits[:, 1:].T)[0, 1],
                    }
                )
    return pd.DataFrame(rows)
