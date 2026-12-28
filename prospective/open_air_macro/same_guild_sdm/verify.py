"""Check archived SDM predictions and independently rescore all forecast rows."""
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from compare import FIELD, HERE, KEY, counted, make_predictor, read_field


def verify_parent(field, K):
    traits = pd.read_csv(FIELD.parent.parent / "sister_vertical_contact/macro_traits/conenna_species.csv").set_index("species")
    panel = field[field.canopy.notna() & field.method.eq("capture") & field.records.ge(5)].copy()
    for col, original in [("log_AR", "aspect.ratio"), ("log_PF", "peak.f")]:
        panel[col] = np.log(panel.species.map(traits[original].where(traits[original].gt(0))))
    panel = panel.dropna(subset=["log_AR", "log_PF"])
    panel = counted(panel[panel.groupby(["forest","condition"]).species.transform("size").ge(2)])
    archived = pd.read_csv(FIELD/"sdm_held_forests.csv").query("roster=='observed_AR_PF' and holdout=='one_forest'")
    for row in archived.itertuples():
        train = panel[panel.forest.ne(row.forest)]
        test = panel[panel.forest.eq(row.forest)].copy()
        test["pred"] = make_predictor(train, K, row.model)(test)
        scores = []
        for _, group in test.groupby("condition"):
            for a,b in combinations(group.itertuples(), 2):
                upper = int(a.high+b.high)
                if max(0, upper-a.records) < min(upper, b.records):
                    gain = score(a.records, b.records, upper, b.high, b.pred-a.pred)
                    scores.append((a.species,b.species,gain))
        pairs = pd.DataFrame(scores, columns=["a","b","gain"]).groupby(["a","b"]).gain.mean()
        assert len(pairs) == row.pairs and abs(pairs.mean()-row.gain) < 1e-8
    return len(archived)


def score(na, nb, upper, upper_b, delta):
    # Adjacent Fisher cell probability ratios, independent of the fit's factorial implementation.
    x = np.arange(max(0, upper-na), min(upper,nb)+1, dtype=float)
    i = x[:-1]
    log_steps = np.log((nb-i)*(upper-i)) - np.log((i+1)*(na-upper+i+1))
    baseline = np.r_[0., np.cumsum(log_steps)]
    return (logsumexp(baseline)-logsumexp(baseline+(x-upper_b)*delta))/(na+nb)


def verify_rows(field):
    rows = pd.read_csv(HERE/"pair_predictions.csv")
    assert not rows.duplicated(KEY+["forest","condition","a","b"]).any()
    source = field.set_index(["method","forest","condition","species"])
    for r in rows.itertuples():
        species = [source.loc[(r.method,r.forest,r.condition,s)] for s in (r.a,r.b)]
        shares = [s.high/(s.high+s.low*s.effort_ratio) for s in species]
        assert np.allclose(shares, [r.qa_observed,r.qb_observed])
        for model in ["BM","wing","call","both","canopy_BM"]:
            d = getattr(r,"delta_"+model)
            if pd.isna(d):
                continue
            recalculated = score(r.na,r.nb,r.upper,r.upper_b,d)
            assert abs(recalculated-getattr(r,"gain_"+model)) < 1e-8
            rank = getattr(r,"rank_"+model)
            diff = shares[1]-shares[0]
            if abs(diff) <= 1e-12:
                assert pd.isna(rank)
            else:
                expected = 0.5 if abs(d)<=1e-10 else float(np.sign(d)==np.sign(diff))
                assert rank == expected
    cells = pd.read_csv(HERE/"held_map_cells.csv")
    assert np.allclose(cells.upper+cells.lower,cells.horizontal,equal_nan=True)
    assert (cells.q.between(0,1)).all()
    return len(rows)


if __name__ == "__main__":
    with threadpool_limits(1):
        observations, covariance = read_field()
        print("Original held-forest model scores matched:", verify_parent(observations,covariance))
        print("New paired forecasts independently rescored:", verify_rows(observations))
