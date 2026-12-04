"""Leave a forest and both focal genera out before predicting the sister-pair height contrast."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PAPER = BASE / "functional_layer_manuscript"
PLANTS = PAPER / "plant_wing_height"
COL = ["forest", "species", "low", "high", "effort_ratio"]
VOICE = ["peak_khz", "duration_ms", "sweep_khz"]
MODELS = {"BM_mass": [], "wing": ["aspect_ratio"], "voice": VOICE,
          "wing_voice": ["aspect_ratio"] + VOICE}


def captures():
    # Full exact-count sources where available; do not duplicate Paracou or the original six.
    core = pd.read_csv(PAPER / "field.csv").query("method=='capture'")[COL].copy()
    core.loc[core.forest == "Catuaba", "effort_ratio"] = .25
    regional = pd.read_csv(PLANTS / "capture_inventory.csv")
    regional = regional[~regional.forest.isin(set(core.forest) | {"Paracou"})]
    paracou = pd.read_csv(PAPER / "guianas_layer_forecast/paracou_t69.csv").assign(
        forest="Paracou", effort_ratio=2722/24957)
    south = pd.read_csv(PLANTS / "southern_tables.csv")
    salto = pd.read_csv(PLANTS / "resource_reversal/salto_captures.csv").assign(forest="SaltoMorato", effort_ratio=1.)
    f = pd.concat([x[COL] for x in [core, regional, paracou, south, salto]], ignore_index=True)
    assert not f.duplicated(["forest", "species"]).any()
    f = f[(f.low + f.high > 0) & (f.effort_ratio > 0)].copy()
    f["outcome"] = np.log((f.high + .5) / (f.low + .5) / f.effort_ratio)
    return f


def comparisons(f, sisters):
    rows = []
    for forest, community in f.groupby("forest"):
        members = community.set_index("species")
        for r in sisters[sisters.a.isin(members.index) & sisters.b.isin(members.index)].itertuples():
            a,b = members.loc[r.a],members.loc[r.b]
            rows.append(dict(a=r.a,b=r.b,forest=forest,condition="pooled",low_a=a.low,high_a=a.high,
                             low_b=b.low,high_b=b.high,effort_ratio=a.effort_ratio,source_set="prior_exact"))
            assert a.effort_ratio == b.effort_ratio
    old = pd.DataFrame(rows)
    new = pd.read_csv(HERE / "field/paired_counts.csv")
    new = new[new.method.isin(["capture","mist_net"])].copy()
    new["source_set"] = "new_external"
    assert not set(old.forest) & set(new.forest)
    old = pd.concat([old,new[old.columns]],ignore_index=True)
    assert not old.duplicated(["a","b","forest","condition"]).any()
    lookup = {tuple(sorted(v)) for v in sisters[["a","b"]].values}
    assert all(tuple(sorted(v)) in lookup for v in old[["a","b"]].values)
    old["minimum"] = np.minimum(old.low_a+old.high_a,old.low_b+old.high_b)
    # The common effort offset cancels from the difference, even if unknown.
    old["observed"] = np.log((old.high_b+.5)/(old.low_b+.5))-np.log((old.high_a+.5)/(old.low_a+.5))
    return old


def load_phylogeny():
    with np.load(HERE/"regional_node_ages.npz") as raw:
        ages = raw["ages_ma"]
        names = raw["names"].tolist()
    K = (1. - ages / ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    assert np.linalg.eigvalsh(K).min() > -1e-8 and np.allclose(np.diag(K),1)
    return pd.DataFrame(K,index=names,columns=names)


def fit(train,pair,traits,K,features, penalty=.1):
    sp = train.species.tolist()
    unique = sorted(set(sp))
    cols = ["mass_g"] + features
    Z = np.log(traits[cols])
    scale = Z.loc[unique].std(ddof=0).replace(0,1.)
    Z = (Z-Z.loc[unique].mean())/scale
    x = Z.loc[sp].to_numpy()
    kernel = K.loc[sp,sp].to_numpy() + x@x.T
    cross = K.loc[pair,sp].to_numpy() + Z.loc[pair].to_numpy()@x.T
    # Difference both design and response within each observed forest; no forest mean known at test.
    group = train.forest.to_numpy()
    same = group[:,None] == group
    mean = same / same.sum(axis=1,keepdims=True)
    center = np.eye(len(train)) - mean
    w = (1. / len(set(group))) / same.sum(axis=1)
    within = center@kernel@center.T
    y = train.outcome.to_numpy()
    alpha = np.linalg.solve(within + np.diag(penalty/w), center @ y)
    delta = (cross[1]-cross[0]) @ center.T @ alpha
    # Scenario only: assign absolute log odds using the forest-equal training mean,
    # carrying no test-forest capture level. The pair contrast does not depend on it.
    level = w@y
    pred = level + (cross - w@kernel)@center.T@alpha
    assert np.isclose(delta,pred[1]-pred[0])
    return float(delta),*expit(pred)


def run():
    field = captures()
    sisters = pd.read_csv(BASE / "sister_species_layers/sisters.csv")
    scores = comparisons(field,sisters)
    K = load_phylogeny()
    traits_full = pd.read_csv(HERE/"measured_traits.csv").set_index("species")
    traits_wing = pd.read_csv(HERE/"regional_wings.csv").set_index("species")
    results=[]
    for cohort,traits in [("joint_HME3",traits_full),("wing_extended",traits_wing)]:
        taxa = set(K.index) & set(traits.index)
        for cut in (5,1,10):
            frame=field[(field.low+field.high >= cut) & field.species.isin(taxa)]
            eligible=scores[(scores.minimum>=cut)&scores.a.isin(taxa)&scores.b.isin(taxa)]
            for r in eligible.itertuples():
                genera={s.split("_",1)[0] for s in (r.a,r.b)}
                train=frame[(frame.forest!=r.forest) & ~frame.species.str.split("_").str[0].isin(genera)].copy()
                train=train[train.groupby("forest").species.transform("size")>=2]
                assert r.forest not in set(train.forest) and not genera & set(train.species.str.split("_").str[0])
                if train.forest.nunique()<2 or train.species.nunique()<3:
                    raise ValueError(f"Insufficient training for {r.forest}, {r.a}, {r.b}")
                for model,features in MODELS.items():
                    if cohort=="wing_extended" and model not in {"BM_mass","wing"}:
                        continue
                    delta,qa,qb=fit(train,[r.a,r.b],traits,K,features)
                    results.append(dict(cohort=cohort,minimum=cut,a=r.a,b=r.b,forest=r.forest,condition=r.condition,
                        source_set=r.source_set,training_forests=train.forest.nunique(),training_species=train.species.nunique(),
                        train_rows=len(train),model=model,predicted_logodds_gap=delta,observed_logodds_gap=r.observed,
                        abs_error=abs(delta-r.observed),correct_order=np.sign(delta)==np.sign(r.observed) if r.observed!=0 else np.nan,
                        predicted_q_a=qa,predicted_q_b=qb))
    scores.to_csv(HERE/"exact_pair_counts.csv",index=False,float_format="%.10g",lineterminator="\n")
    results=pd.DataFrame(results)
    results.to_csv(HERE/"forest_holdouts.csv",index=False,float_format="%.10g",lineterminator="\n")
    # Equal forest within each evolutionary split, including any within-forest conditions.
    avg=results.groupby(["cohort","minimum","a","b","model","forest"],as_index=False).agg(
        abs_error=("abs_error","mean"),correct_order=("correct_order","mean"))
    stats=avg.groupby(["cohort","minimum","a","b","model"],as_index=False).agg(
        forests=("forest","nunique"),mae=("abs_error","mean"),rank_accuracy=("correct_order","mean"))
    stats.to_csv(HERE/"branch_scores.csv",index=False,float_format="%.10g",lineterminator="\n")
    print(stats[stats.minimum==5].to_string(index=False))


if __name__=="__main__":
    run()
