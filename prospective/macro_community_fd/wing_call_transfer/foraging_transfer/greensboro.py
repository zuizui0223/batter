"""Held-landscape validation on simultaneous nights at three North Carolina stations."""
from hashlib import md5
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
PROFILE = HERE.parent / "multicontinent_strata_profiles"
sys.path.insert(0, str(PROFILE))
from score import LAYERS, evaluate, model_data, predict

STATIONS = {"woods":"ground", "wild":"subcanopy", "roof":"canopy"}
SPECIES = {"EPTFUS":"eptesicus_fuscus", "LASBOR":"lasiurus_borealis",
           "LASCIN":"lasiurus_cinereus", "LASNOC":"lasionycteris_noctivagans",
           "NYCHUM":"nycticeius_humeralis", "PERSUB":"perimyotis_subflavus",
           "TADBRA":"tadarida_brasiliensis"}


def assemble(path):
    assert md5(path.read_bytes()).hexdigest() == "9587f012036c3f5798dc6e4fcecb70d6"
    raw = pd.read_csv(path)
    a = raw.loc[raw.site.isin(STATIONS) & raw.date.between("2017-04-01", "2020-12-31")].copy()
    assert len(raw) == 7270 and not a.duplicated(["date", "site"]).any()
    # Match Table 1 season totals before restricting to common nights.
    expected = {"woods":1148, "wild":7725, "roof":8792}
    assert a.loc[a.time.eq("2017-Summer")].groupby("site").total_raw.sum().to_dict() == expected
    a = a.loc[a.complete.eq("yes") & a.night_span.gt(0)].copy()
    keys = ["date", "site"]
    cols = [c+"_raw" for c in SPECIES]
    assert not a[cols + keys].isna().any().any()
    assert (a[cols].to_numpy() >= 0).all() and (a[cols].sum(axis=1) == a.id_raw).all()
    a = a[a.groupby("date").site.transform("size") == len(STATIONS)].copy()
    assert a.groupby("date").night_span.nunique().eq(1).all()
    a["layer"] = a.site.map(STATIONS)
    strata = ["year", "season", "site", "layer"]
    summary = a.groupby(strata).agg(nights=("date","size"), hours=("night_span","sum"),
                                      total_raw=("total_raw","sum"), id_raw=("id_raw","sum"),
                                      **{sp:(code+"_raw","sum") for code, sp in SPECIES.items()})
    assert summary.nights.sum() == 512*3
    summary.to_csv(HERE / "greensboro_seasons.csv", float_format="%.12g")


def evaluate_two(counts, lp):
    y = counts[:, :2]
    p = lp[:, :2] - logsumexp(lp[:, :2], axis=1, keepdims=True)
    ll = -np.mean(np.sum(y / y.sum(axis=1, keepdims=True) * p, axis=1))
    error = np.log((y[:, 1]+.5)/(y[:, 0]+.5)) - (p[:, 1]-p[:, 0])
    return ll, 2 * np.var(error, ddof=1)


def run():
    source = pd.read_csv(HERE / "greensboro_seasons.csv")
    groups = [("all", source)] + [(str(year), frame) for year,frame in source.groupby("year")]
    # Descriptive repeatability of the 8-to-11 m species contrast, over all 21 pairs.
    annual = []
    for period, frame in groups:
        counts = frame.groupby('site')[list(SPECIES.values())].sum()
        for a, b in combinations(SPECIES.values(), 2):
            numer = counts.loc['wild',a] * counts.loc['woods',b]
            denom = counts.loc['woods',a] * counts.loc['wild',b]
            annual.append(dict(period=period,species_a=a,species_b=b,numerator=numer,denominator=denom,
                               direction=int(np.sign(numer-denom)),ratio=numer/denom if denom else np.nan))
    pd.DataFrame(annual).to_csv(HERE/'greensboro_observed_pairs.csv',index=False,float_format='%.12g')
    tree = np.load(HERE / "phylogeny.npz")
    tip = dict(zip(tree["names"],range(len(tree["names"]))))
    # Preserve the mass definition in the three-layer model, including for new US species.
    field_traits = pd.read_csv(HERE / "greensboro_traits.csv").set_index("species")
    for col in ["mass_g_physical","AR","WL_N_m2","PF","duration","Band"]:
        field_traits[col] = np.log(field_traits[col])
    field_traits["tip"] = field_traits.index.map(tip)
    scores, predictions, coverage = [], [], []
    for regional in [False, True]:
        training, models, rosters, _ = model_data(regional)
        models = {"phylogeny":[], **models}
        training["tip"] = training.species.map(tip)
        for forest in ["Amana","Bavarian"]:
            for cutoff in [5,10]:
                for roster, required in rosters:
                    held_traits = field_traits.dropna(subset=required+["tip"]).copy()
                    tr = training.loc[training.forest.eq(forest) & ~training.species.isin(held_traits.index) &
                                      training[LAYERS].sum(axis=1).ge(cutoff)].dropna(subset=required+["tip"])
                    key = dict(train_forest=forest, regional=regional, threshold=cutoff, roster=roster)
                    coverage.append(dict(**key, train_species=len(tr), matched_us_species=len(held_traits)))
                    if min(len(tr),len(held_traits))<3:
                        continue
                    for model, cols in models.items():
                        if not set(cols).issubset(required):
                            continue
                        lp = predict(tr, held_traits, cols, tree["cov"], np.zeros((len(held_traits),3)))
                        for period, frame in groups:
                            table = frame.groupby("layer")[list(SPECIES.values())].sum().T[LAYERS].loc[held_traits.index]
                            for test, layers in [("three_stations",LAYERS),("8m_11m",LAYERS[:2])]:
                                ok = table[layers].sum(axis=1).ge(cutoff)
                                if ok.sum()<3:
                                    continue
                                t, p = table[ok], lp[ok]
                                if test=="three_stations":
                                    losses, mse = evaluate(t, p)
                                    loss = losses.mean()
                                else:
                                    loss, mse = evaluate_two(t.to_numpy(),p)
                                scores.append(dict(**key, model=model, period=period, comparison=test,
                                    species=len(t), nights=int(frame.groupby("site").nights.sum().min()),
                                    log_loss=loss, pair_mse=mse))
                        for sp, probs in zip(held_traits.index, np.exp(lp)):
                            predictions.append(dict(**key,model=model,species=sp,
                                               **dict(zip(["below","within","above"],probs))))
    for name, rows in [("greensboro_scores",scores),("greensboro_predictions",predictions),
                       ("greensboro_coverage",coverage)]:
        pd.DataFrame(rows).to_csv(HERE/(name+".csv"),index=False,float_format="%.12g")


if __name__ == "__main__":
    if len(sys.argv)>1:
        assemble(Path(sys.argv[1]))
    run()
