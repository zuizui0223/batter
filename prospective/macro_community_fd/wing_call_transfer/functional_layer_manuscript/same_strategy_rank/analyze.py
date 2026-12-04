"""Predict the recorded upper-layer rank within identical foraging strategies.

Run with python -B analyze.py. Outputs are aggregate scores and the held pair forecasts.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit, ndtr
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0, str(PAPER / "pair_transfer"))
from transfer import comparisons, donor_matrix, rank_score
from complementarity import N_SIM, bm_draws, field_roster, holm, kernels, measurements

WING = ["AR", "WL_N_m2"]
CALL = ["PF", "duration", "Band"]
DOMAINS = {"complete": WING + CALL, "wing_available": WING, "call_available": CALL}
PROFILE = ["foraging_stratum", "dphy_plant", "dphy_vertebrate", "dphy_invertebrate"]


def targets(panel):
    """Identify recurrent pairs before the focal trait-completeness filter."""
    pairs, indices, donors = comparisons(panel, False)
    keys = panel.profile.to_numpy()
    same = keys[pairs.i] == keys[pairs.j]
    keep = same & (keys[pairs.i] >= 0)
    chosen = np.flatnonzero(keep[indices])
    return pairs, indices[chosen], [donors[j] for j in chosen]


def forest_weights(rows):
    return 1 / (rows.groupby("forest").forest.transform("size").to_numpy() * rows.forest.nunique())


def known_pair_check(panel, bm, method):
    pairs, ix, donors = targets(panel)
    t = donor_matrix(donors, len(pairs))
    obs = expit(measurements(panel, 30)[0])
    q = np.column_stack([obs, bm_draws(panel, bm, method)])
    score = []
    w = forest_weights(pairs.iloc[ix])
    for chunk in np.array_split(q, 25, axis=1):
        gaps = chunk[pairs.i] - chunk[pairs.j]
        score.extend(w @ rank_score(gaps[ix], t @ gaps))
    observed, *sims = score
    sims = np.asarray(sims)
    previous = pd.read_csv(PAPER / "pair_transfer/strategy_scores.csv").query(
        "method == @method and profile == 'identical'").iloc[0]
    assert abs(observed * 100 - previous.rank_pct) < 1e-8
    assert len(ix) == previous.pair_forests and len(sims) == N_SIM
    return dict(method=method, forests=int(previous.forests), species=int(previous.species),
                pairs=int(previous.pairs), rows=len(ix), observed=observed, null_mean=sims.mean(),
                null_lower=np.quantile(sims, .025), null_upper=np.quantile(sims, .975),
                p_upper=(1 + (sims >= observed - 1e-12).sum()) / (1 + N_SIM))


def training_contrasts(panel, eligible):
    """One basis of the differences within each training forest and strategy."""
    rows, used = [], []
    for _, grp in panel.loc[eligible].groupby(["forest", "profile"]):
        ids = grp.index.to_numpy()
        if len(ids) < 2:
            continue
        used.extend(ids)
        for i in ids[1:]:
            v = np.zeros(len(panel))
            v[i], v[ids[0]] = 1, -1
            rows.append(v)
    return np.asarray(rows), panel.loc[used]


def trait_kernel(panel, train, cols, contrast, test):
    # Only positive, complete traits of admitted training and test rows enter any dot product.
    distinct = train.drop_duplicates("species")
    st = np.log(distinct[cols])
    sd = st.std(ddof=0)
    active = sd.index[sd > 1e-10]
    if not len(active):
        return np.zeros((len(contrast) + 1, len(contrast) + 1))
    rows = sorted(set(train.index) | set(np.flatnonzero(test)))
    x = (np.log(panel.loc[rows, active]) - st[active].mean()) / sd[active]
    d = np.vstack([contrast[:, rows], test[rows]]) @ x.to_numpy()
    return (.25 / len(cols)) * d @ d.T


def rank_probability(cov, dy):
    factor = cho_factor(cov[:-1, :-1])
    gain = cho_solve(factor, cov[:-1, -1])
    variance = cov[-1, -1] - cov[-1, :-1] @ gain
    assert variance > 0
    return ndtr((gain @ dy) / np.sqrt(variance))


def one_forecast(panel, row, columns, holdout, prior, ys):
    eligible = (panel.profile >= 0) & panel[columns].gt(0).all(axis=1) & (panel.forest != row.forest)
    if holdout == "forest_and_pair_species":
        eligible &= ~panel.species.isin([row.a, row.b])
    contrast, train = training_contrasts(panel, eligible)
    stats = dict(training_forests=train.forest.nunique(), training_species=train.species.nunique(),
                 training_contrasts=len(contrast))
    if stats["training_forests"] < 2 or stats["training_species"] < 3 or not len(contrast):
        return stats, {}, None
    assert row.forest not in train.forest.values
    if holdout == "forest_and_pair_species":
        assert not {row.a, row.b}.intersection(train.species)
    test = np.zeros(len(panel))
    test[row.i], test[row.j] = 1, -1
    design = np.vstack([contrast, test])
    cov = design @ prior @ design.T
    dy = contrast @ ys
    mods = {"BM": cov}
    if set(WING).issubset(columns):
        kw = trait_kernel(panel, train, WING, contrast, test)
        mods["BM_wing"] = cov + kw
    if set(CALL).issubset(columns):
        kc = trait_kernel(panel, train, CALL, contrast, test)
        mods["BM_call"] = cov + kc
    if columns == WING + CALL:
        mods["BM_wing_call"] = cov + kw + kc
    probs = {m: rank_probability(v, dy) for m, v in mods.items()}
    delta = ys[row.i] - ys[row.j]
    labels = np.where(abs(delta) <= 1e-12, .5, (delta > 0).astype(float))
    return stats, probs, labels


def assess(panel, bm, method, cutoff, known, predictions, coverage, by_forest, scores):
    panel = panel[panel.low + panel.high >= cutoff].reset_index(drop=True)
    pairs, ix, _ = targets(panel)
    pairs = pairs.iloc[ix]
    tip = panel.tip.to_numpy()
    n = np.minimum(panel.low + panel.high, 30).to_numpy()
    prior = 1.5 * bm[np.ix_(tip, tip)] + np.diag(.5 + 4 / (n + 1))
    rng = np.random.default_rng(20261207 + int(method == "capture") + cutoff)
    sims = np.linalg.cholesky(prior) @ rng.standard_normal((len(panel), N_SIM))
    ys = np.column_stack([measurements(panel, 30)[0], sims])

    for roster, cols in DOMAINS.items():
        good = set(panel.loc[panel[cols].gt(0).all(axis=1), "species"])
        test_pairs = pairs[pairs.a.isin(good) & pairs.b.isin(good)]
        for holdout in ["forest_and_pair_species", "forest_only"]:
            common = dict(method=method, cutoff=cutoff, roster=roster, holdout=holdout)
            results, losses, admitted = [], {}, []
            for row in test_pairs.itertuples():
                stats, probs, labels = one_forecast(panel, row, cols, holdout, prior, ys)
                data = dict(**common, forest=row.forest, a=row.a, b=row.b, **stats)
                if not probs:
                    predictions.append(dict(**data, admitted=False))
                    continue
                admitted.append(row)
                acc = {}
                for model, probability in probs.items():
                    p = probability[0]
                    acc[model] = float(rank_score(np.array([labels[0]-.5]), np.array([p-.5]))[0])
                    losses.setdefault(model, []).append((probability - labels) ** 2)
                predictions.append(dict(**data, admitted=True, observed_a_above_b=labels[0],
                                        other_forest_a_above_b=known.get((row.forest, row.a, row.b), np.nan)
                                        if cutoff == 5 else np.nan,
                                        **{m: p[0] for m, p in probs.items()}))
                results.append(acc)
            coverage.append(dict(**common, all_pairs=len(pairs[["a","b"]].drop_duplicates()),
                                 all_rows=len(pairs), complete_pairs=len(test_pairs[["a","b"]].drop_duplicates()),
                                 complete_rows=len(test_pairs), scored_rows=len(admitted),
                                 scored_pairs=len({(r.a,r.b) for r in admitted}),
                                 scored_species=len({s for r in admitted for s in [r.a,r.b]}),
                                 scored_forests=len({r.forest for r in admitted})))
            if not admitted:
                continue
            rows = pd.DataFrame([{"forest":r.forest} for r in admitted])
            weights = forest_weights(rows)
            acc = pd.DataFrame(results)
            for model, arr in losses.items():
                arr = np.asarray(arr)
                regional = []
                for forest, group in rows.groupby("forest"):
                    idx = group.index
                    gain = (np.asarray(losses["BM"])[idx,0] - arr[idx,0]).mean()
                    regional.append(gain)
                    by_forest.append(dict(**common, model=model, forest=forest, rows=len(idx),
                                          rank=acc.loc[idx,model].mean(), brier=arr[idx,0].mean(), gain=gain))
                gains = weights @ (np.asarray(losses["BM"]) - arr)
                g, sim = gains[0], gains[1:]
                omit = [(sum(regional)-r)/(len(regional)-1) for r in regional] if len(regional)>1 else [np.nan]
                primary = roster=="complete" and cutoff==5 and holdout=="forest_and_pair_species" and model=="BM_wing_call"
                scores.append(dict(**common, model=model, rows=len(rows), forests=len(regional),
                                   rank=weights @ acc[model].to_numpy(), brier=weights @ arr[:,0],
                                   gain=g, positive_forests=sum(r>1e-12 for r in regional),
                                   omit_low=min(omit), omit_high=max(omit),
                                   null_lower=np.quantile(sim,.025) if model!="BM" else np.nan,
                                   null_upper=np.quantile(sim,.975) if model!="BM" else np.nan,
                                   p_upper=(1+(sim>=g-1e-12).sum())/(1+N_SIM) if model!="BM" else np.nan,
                                   primary=primary))


def main():
    field, ages = field_roster()
    tags = pd.read_csv(PAPER / "global_strategy_layers/field_match.csv")[["species",*PROFILE]].dropna().drop_duplicates()
    assert tags.species.is_unique
    tags["profile"] = tags.groupby(PROFILE, sort=True).ngroup()
    traits = pd.read_csv(PAPER / "traits.csv")[["species",*WING,*CALL]]
    field = field.merge(tags[["species","profile"]],how="left",validate="many_to_one").merge(
        traits, how="left", on="species", validate="many_to_one")
    field["profile"] = field.profile.fillna(-1).astype(int)
    bm = kernels(ages)[0]
    archived = pd.read_csv(PAPER / "pair_transfer/predictions.csv")
    known, pred, coverage, each, scores = [], [], [], [], []
    for method, group in field.groupby("method"):
        panel = group.sort_values(["forest","species"]).reset_index(drop=True)
        known.append(known_pair_check(panel, bm, method))
        donor = archived[archived.method==method].set_index(["forest","a","b"]).predicted
        lookup = (.5 + .5*np.sign(donor.where(donor.abs()>1e-12,0))).to_dict()
        for cutoff in [5,10]:
            assess(panel,bm,method,cutoff,lookup,pred,coverage,each,scores)
    known = pd.DataFrame(known)
    known["p_holm"] = holm(known.p_upper.to_numpy())
    scores = pd.DataFrame(scores)
    primary = scores.primary
    if primary.any():
        scores.loc[primary,"p_holm_primary"] = holm(scores.loc[primary,"p_upper"].to_numpy())
    for name, table in [("known_pair_null",known),("coverage",coverage),("predictions",pred),
                        ("forest_scores",each),("scores",scores)]:
        pd.DataFrame(table).to_csv(HERE / (name+".csv"),index=False,float_format="%.12g")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
