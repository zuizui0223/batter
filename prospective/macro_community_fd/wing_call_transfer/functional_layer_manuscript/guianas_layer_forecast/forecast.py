"""Transfer Brazilian layer observations to two held-out Guiana Shield landscapes."""
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
PAIR = ["phyllostomus_elongatus", "phyllostomus_hastatus"]
DONORS = ["BDFFP", "Amana", "Catuaba"]
EFFORT = 2722 / 24957
IW_EFFORT = 46 / 54


def save(rows, name):
    pd.DataFrame(rows).to_csv(HERE / name, index=False, float_format="%.10g")


def allocation(low, high, ratio, correction=.5):
    return (high + correction) / (high + correction + ratio * (low + correction))


def donor_data():
    f = pd.read_csv(HERE.parent / "field.csv")
    d = f[f.forest.isin(DONORS) & f.method.eq("capture")].copy()
    assert not d.duplicated(["species", "forest"]).any()
    return d


def donor_predictions(d, cutoff=5, forests=DONORS, catuaba_ratio=.25, correction=.5):
    eligible = d[d.forest.isin(forests) & (d.low + d.high >= cutoff)].copy()
    eligible.loc[eligible.forest == "Catuaba", "effort_ratio"] = catuaba_ratio
    eligible["predicted"] = allocation(eligible.low, eligible.high, eligible.effort_ratio, correction)
    return eligible.groupby("species").agg(predicted=("predicted", "mean"), donors=("forest", "nunique"))


def possible_counts(total, percent):
    # A displayed integer represents its nearest-percent interval. Include both boundaries.
    return [(n - lo, lo) for n in range(1, total + 1) for lo in range(n + 1)
            if abs(100 * lo - percent * n) <= .5 * n]


def inputs():
    p = pd.read_csv(HERE / "paracou_t69.csv").set_index("species")
    iw = pd.read_csv(HERE / "iwokrama_appendix.csv").set_index("species")
    assert p.index.is_unique and iw.index.is_unique
    assert (len(p), p.low.sum(), p.high.sum()) == (78, 2414, 302)
    assert (len(iw), iw.all_survey_count.sum()) == (73, 2117)
    p["minimum"] = p.low + p.high
    p["observed"] = allocation(p.low, p.high, EFFORT)
    support = []
    for sp, r in iw.iterrows():
        counts = possible_counts(r.all_survey_count, r.percent_understorey_subset)
        assert counts, sp
        probs = [allocation(lo, hi, IW_EFFORT) for hi, lo in counts]
        den = [lo + hi for hi, lo in counts]
        support.append(dict(species=sp, solutions=len(counts), minimum=min(den), maximum=max(den),
                            corrected_q_min=min(probs), corrected_q_max=max(probs)))
    save(support, "iwokrama_denominators.csv")
    iw = iw.join(pd.DataFrame(support).set_index("species"))
    iw["observed"] = allocation(iw.percent_understorey_subset, 100-iw.percent_understorey_subset, IW_EFFORT, 0)
    return p, iw


def focal(d, p, iw):
    old = pd.read_csv(BASE / "sister_species_layers/external_forecasts.csv")
    old = old[old.exclude_test_species & old.habitat.eq("all_paired")].set_index("model")
    scenarios = {"shared_layer": 0., "BM_mass_unseen_species": old.loc["phylogeny_mass", "predicted_signed_gap"],
                 "BM_mass_diet_unseen_species": old.loc["ecology", "predicted_signed_gap"]}
    for name, forests, ratio in [("three_forests", DONORS, .25), ("three_alt_effort", DONORS, .625),
                                 ("two_canopy", DONORS[:2], .25), ("subcanopy_only", DONORS[2:], .25)]:
        v = donor_predictions(d, forests=forests, catuaba_ratio=ratio).loc[PAIR].predicted
        scenarios[name] = v.iloc[1] - v.iloc[0]
    contrasts = []
    samples = []
    for name, frame, ratio in [
        ("Paracou_all", p.loc[PAIR], EFFORT),
        ("Paracou_primary", pd.DataFrame(dict(low=[145, 26], high=[0, 5])), 772 / 18625),
        ("Paracou_modified", pd.DataFrame(dict(low=[12, 8], high=[1, 17])), 1950 / 6332)]:
        for correction in (.5, 0):
            q = allocation(frame.low.to_numpy(), frame.high.to_numpy(), ratio, correction)
            contrasts.append((name, "corrected" if correction else "raw", q[1]-q[0]))
        naive = frame.high / (frame.low + frame.high)
        contrasts.append((name, "uncorrected_no_effort", naive.iloc[1] - naive.iloc[0]))
        rng = np.random.default_rng(633)
        f = rng.beta(frame.high.to_numpy()+.5, frame.low.to_numpy()+.5, size=(100000, 2))
        q = f / (f + ratio * (1-f))
        delta = q[:, 1] - q[:, 0]
        samples.append(dict(target=name, lower025=np.quantile(delta,.025), median=np.median(delta),
                            upper975=np.quantile(delta,.975), prob_positive=np.mean(delta>0)))
    # Report the range across compatible counts; a single subset size is not imputed.
    ie, ih = (iw.loc[s] for s in PAIR)
    iw_sensitivity = []
    for ratio in (.5*IW_EFFORT,IW_EFFORT,1.,2*IW_EFFORT):
        q = []
        for r in (ie,ih):
            counts = possible_counts(int(r.all_survey_count),int(r.percent_understorey_subset))
            q.append([allocation(lo,hi,ratio) for hi,lo in counts])
        raw = [allocation(r.percent_understorey_subset,100-r.percent_understorey_subset,ratio,0) for r in (ie,ih)]
        iw_sensitivity.append(dict(upper_lower_effort=ratio,
            raw_rate_gap=raw[1]-raw[0],
            gap_min=min(q[1])-max(q[0]),gap_max=max(q[1])-min(q[0])))
    save(iw_sensitivity,"iwokrama_effort.csv")
    for label, value in [("published_rate", ih.observed-ie.observed),
                         ("min_compatible_corrected", ih.corrected_q_min-ie.corrected_q_max),
                         ("max_compatible_corrected", ih.corrected_q_max-ie.corrected_q_min)]:
        contrasts.append(("Iwokrama_pooled", label, value))
    results = []
    for (target, observation, gap), (model, prediction) in product(contrasts, scenarios.items()):
        results.append(dict(target=target, observation=observation, model=model, observed_gap=gap,
                            predicted_gap=prediction, gap_error=abs(gap-prediction),
                            observed_overlap=1-abs(gap), predicted_overlap=1-abs(prediction),
                            overlap_error=abs(abs(gap)-abs(prediction))))
    save(results, "sister_forecasts.csv")
    save(samples, "count_uncertainty.csv")


def community(d, p, iw):
    details = []
    scores = []
    for forest, counts in [("Paracou",p), ("Iwokrama",iw)]:
        for cutoff in (5,10):
            candidates = counts[counts.minimum >= cutoff].copy()
            if forest == "Paracou":
                candidates["raw"] = allocation(candidates.low, candidates.high, EFFORT, 0)
            else:
                candidates["raw"] = candidates.observed
            for model, roster in [("three_forests",DONORS), ("two_canopy",DONORS[:2])]:
                rows = candidates.join(donor_predictions(d, cutoff, roster), how="inner").sort_index()
                for taxon, r in rows.iterrows():
                    details.append(dict(forest=forest, cutoff=cutoff, model=model, species=taxon,
                                        donors=r.donors, observed=r.observed, predicted=r.predicted))
                filters = {"all":[], "without_focal_pair":PAIR,
                           "without_selected_historical_names":["tonatia_saurophila","pteronotus_parnellii",
                                                               "sturnira_lilium","myotis_nigricans"]}
                for sample, excluded in filters.items():
                    group = rows[~rows.index.isin(excluded)]
                    if len(group)<3:
                        continue
                    i,j = np.triu_indices(len(group),1)
                    v = group.predicted.to_numpy()
                    for scale in (["observed","raw"] if forest=="Paracou" else ["observed"]):
                        y = group[scale].to_numpy()
                        observed = y[i]-y[j]
                        predicted = v[i]-v[j]
                        err = np.mean(abs(observed-predicted))
                        overlap_err = np.mean(abs(abs(observed)-abs(predicted)))
                        rng = np.random.default_rng(46)
                        exceed = 0
                        overlap_exceed = 0
                        shuffle_error = 0.
                        shuffle_overlap = 0.
                        for rep in range(9999):
                            perm = rng.permutation(v)
                            gap = perm[i]-perm[j]
                            score = np.mean(abs(observed-gap))
                            separation = np.mean(abs(abs(observed)-abs(gap)))
                            exceed += score <= err+1e-13
                            overlap_exceed += separation <= overlap_err+1e-13
                            shuffle_error += score
                            shuffle_overlap += separation
                        scores.append(dict(forest=forest,cutoff=cutoff,model=model,sample=sample,scale=scale,
                            species=len(group),pairs=len(i),gap_mae=err,shared_layer_mae=np.mean(abs(observed)),
                            rho=spearmanr(y,v).statistic, species_shuffle_p=(1+exceed)/10000,
                            overlap_mae=overlap_err,overlap_shuffle_p=(1+overlap_exceed)/10000,
                            mean_shuffle_gap_mae=shuffle_error/9999,mean_shuffle_overlap_mae=shuffle_overlap/9999))
    save(details,"community_predictions.csv")
    save(scores,"community_scores.csv")


def sister_census(p, iw):
    atlas = pd.read_csv(BASE / "sister_species_layers/sisters.csv").query("markers_a>0 and markers_b>0")
    out = []
    for forest, rows in [("Paracou",p),("Iwokrama",iw)]:
        for pair in atlas.itertuples():
            if pair.a not in rows.index or pair.b not in rows.index:
                continue
            a,b = rows.loc[pair.a], rows.loc[pair.b]
            if a.minimum==0 or b.minimum==0:
                continue
            out.append(dict(forest=forest,a=pair.a,b=pair.b,sister_trees=pair.sister_trees,
                            minimum_guaranteed=min(a.minimum,b.minimum),gap=b.observed-a.observed))
    save(out,"sister_census.csv")


if __name__ == "__main__":
    donors = donor_data()
    paracou, iwokrama = inputs()
    focal(donors, paracou, iwokrama)
    community(donors, paracou, iwokrama)
    sister_census(paracou, iwokrama)
