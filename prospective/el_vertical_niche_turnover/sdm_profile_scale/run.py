"""Run matched-forest SDM diagnostics. Optional --archive re-extracts native and coarse profiles."""

import argparse

import numpy as np
import pandas as pd

from diagnostics import decompose
from inputs import KEY, extract, inputs, recurring, save
from map_audit import audit
from profile_model import fit, outcomes


def summarise(g):
    metrics = ["gap_change_error", "signed_change_error", "gap_direction_hit", "endpoint_mae"]
    by = g.groupby(["a", "b"])[metrics].mean()
    return dict(
        pairs=len(by),
        transitions=len(g),
        forests=len(set(g.f1) | set(g.f2)),
        **by.mean().to_dict(),
        obs_switch=int(g.obs_reversal.sum()),
        pred_switch=int(g.pred_reversal.sum()),
        switch_hits=int(g.hit_reversal.sum()),
        switch_correct_order=int(g.oriented_hit.sum()),
        switch_false=int(g.false_reversal.sum()),
        meaningful_gap_changes=int(g.gap_direction_hit.notna().sum()),
    )


def run():
    all_predictions = []
    null = []
    missing = []
    for label, cut, clean in [
        ("primary", 5, False),
        ("min10", 10, False),
        ("quality", 5, True),
        ("quality_min10", 10, True),
    ]:
        field, obs, dyads, panels, traits, cov, sites, profiles = inputs(cut, clean)
        if label == "primary":
            main = audit(field, dyads, panels, sites)
        mapped = recurring(dyads.merge(main[KEY], on=KEY, validate="one_to_one"))
        if label == "primary":
            decompose(obs, dyads, mapped, traits, cov, profiles)
        pred, rank, miss = fit(obs, dyads, mapped, traits, cov, profiles, label)
        all_predictions.append(pred)
        null.extend(rank)
        missing.extend(miss)
    d = outcomes(pd.concat(all_predictions, ignore_index=True))
    d["oriented_hit"] = d.hit_reversal & (np.sign(d.d1) == np.sign(d.p1))
    assert not d.duplicated(["setting", "model", "method", "a", "b", "f1", "f2"]).any()
    pairs_on_map = d[d.mapped & d.setting.eq("primary")].copy()
    selected = pairs_on_map[pairs_on_map.model.eq("local_full")]
    estimated = []
    for (a, b), g in selected.groupby(["a", "b"]):
        # Orient the two endpoints from smaller to larger observed gap for reporting.
        r = g.loc[g.gap_change.abs().idxmax()]
        reverse = abs(r.d1) > abs(r.d2)
        null_rows = pairs_on_map.query("model=='local_null' and a==@a and b==@b")
        estimated.append(
            {
                "a": a,
                "b": b,
                "transitions": len(g),
                "actual_reversals": g.obs_reversal.sum(),
                "correctly_oriented": g.oriented_hit.sum(),
                "false_reversals": g.false_reversal.sum(),
                "null_mae": null_rows.gap_change_error.mean(),
                "full_mae": g.gap_change_error.mean(),
                "smaller_gap_site": r.f2 if reverse else r.f1,
                "larger_gap_site": r.f1 if reverse else r.f2,
                "observed_widening": abs(r.gap_change),
                "predicted_widening": -r.pred_gap_change if reverse else r.pred_gap_change,
            }
        )
    save(pd.DataFrame(estimated), "mapped_pairs")
    diagnostics = []
    stricter = d[d.mapped & d.setting.eq("min10")][["a", "b", "f1", "f2"]].drop_duplicates()
    for setting in ["primary", "min10"]:
        common = d[d.mapped & d.setting.eq(setting)].merge(stricter, validate="many_to_one")
        for model, g in common.groupby("model"):
            diagnostics.append(
                {
                    "setting": setting,
                    "model": model,
                    "forest_pair_comparisons": len(g),
                    "pairs": len(g[["a", "b"]].drop_duplicates()),
                    "gap_change_mae": g.groupby(["a", "b"]).gap_change_error.mean().mean(),
                }
            )
    save(pd.DataFrame(diagnostics), "min10_common_comparisons")
    save(d, "transition_predictions")
    save(pd.DataFrame(null), "trait_reference")
    save(
        pd.DataFrame(missing, columns=["setting", "method", "f1", "f2", "transitions", "reason"]),
        "unscorable",
    )
    scores = []
    influence = []
    pairs = []
    for (setting, method, model), part in d.groupby(["setting", "method", "model"]):
        for scope, g in [("field", part), ("mapped", part[part.mapped])]:
            if g.empty:
                continue
            scores.append(dict(setting=setting, method=method, model=model, scope=scope, **summarise(g)))
            if setting != "primary":
                continue
            for (a, b), p in g.groupby(["a", "b"]):
                pairs.append(dict(scope=scope, method=method, model=model, a=a, b=b, **summarise(p)))
            if model in ["coarse_full", "local_null", "local_full"]:
                for site in sorted(set(g.f1) | set(g.f2)):
                    sub = g[(g.f1 != site) & (g.f2 != site)]
                    if not sub.empty:
                        influence.append(
                            dict(method=method, scope=scope, model=model, omitted=site, **summarise(sub))
                        )
    save(pd.DataFrame(scores), "scores")
    save(pd.DataFrame(pairs), "pair_scores")
    save(pd.DataFrame(influence), "forest_influence")
    print(
        pd.DataFrame(scores)
        .query("setting=='primary' and method=='capture' and scope=='mapped'")
        .round(3)
        .to_string(index=False)
    )
    print(pd.DataFrame(null))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive")
    args = parser.parse_args()
    if args.archive:
        extract(args.archive)
    run()
