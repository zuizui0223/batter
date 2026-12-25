"""Phylogenetically conditional height–time and height–diet comparisons by forest."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from prepare import BASE, FIELD, HERE, LAG, SALTO, canonical

DRAWS = 9999
SEED = 310410
OUT = ["a", "b", "other_overlap", "nights"]


def itaya():
    f = pd.read_csv(FIELD/"itaya_table2.csv")
    f.index = f.species.map(canonical)
    f = f.drop(columns="species")
    h = f[["pooled_low","pooled_high"]].set_axis(["low","high"],axis=1)
    t = f.filter(like="night_")
    assert h.sum().tolist()==[111,84] and t.sum().tolist()==[118,42,35] and (h.sum(axis=1)==t.sum(axis=1)).all()
    code = pd.read_csv(FIELD/"itaya_food_codes.csv").set_index("bat_code").species.map(canonical)
    foods = pd.read_csv(FIELD/"itaya_food_appendix4.csv")
    rows = foods.assign(bat_codes=foods.bat_codes.str.split()).explode("bat_codes")
    diet = pd.crosstab(rows.bat_codes.map(code),rows.plant_id)
    assert diet.shape==(15,49) and diet.to_numpy().max()==1
    return h, t, diet


def nouragues(threshold, metric="passes", split=None):
    data = pd.read_csv(HERE/"nouragues_counts.csv")
    if metric=="incidence":
        data[["low","high"]] = data[["low","high"]].gt(0).astype(int)
    windows = pd.read_csv(LAG/"recording_checked/paired_windows.csv.gz").query("landscape=='Nouragues'")[
        ["station","date","hour"]].drop_duplicates()
    days = sorted(windows.date.unique())
    ha = data if split is None else data[data.date.isin(days[split::2])]
    h = ha.groupby("species")[["low","high"]].sum()
    if split is not None:
        windows = windows[windows.date.isin(days[1-split::2])]
    obs = []
    for (date,station), recording in windows.groupby(["date","station"]):
        if len(recording)<4:
            continue
        part = data[(data.station==station)&(data.date==date)]
        for layer in ["low","high"]:
            m = part.pivot(index="species",columns="hour",values=layer).reindex(columns=recording.hour).fillna(0)
            m = m[m.sum(axis=1)>=threshold]
            norm = m.div(m.sum(axis=1),axis=0)
            for a,b in combinations(sorted(m.index),2):
                obs.append((a,b,date,np.minimum(norm.loc[a],norm.loc[b]).sum()))
    unit = pd.DataFrame(obs,columns=["a","b","date","overlap"])
    # Equal tower/layer combinations inside each night, equal date for the pair.
    by_night = unit.groupby(["a","b","date"]).overlap.mean()
    other = by_night.groupby(["a","b"]).agg(["mean","size"]).reset_index()
    other.columns=OUT
    return h, other[other.nights>=2]


def all_pairs(axis, metric, threshold):
    if metric in {"jaccard","jaccard_2types"}:
        axis=axis[axis.gt(0).sum(axis=1) >= (2 if metric=="jaccard_2types" else 1)]
    elif metric=="time":
        axis=axis[axis.sum(axis=1)>=threshold]
    rel = axis.div(axis.sum(axis=1),axis=0)
    output = []
    for a,b in combinations(sorted(axis.index),2):
        if metric.startswith("jaccard"):
            x,y = axis.loc[a].gt(0),axis.loc[b].gt(0)
            score = (x&y).sum()/(x|y).sum()
        else:
            score = np.minimum(rel.loc[a],rel.loc[b]).sum()
        output.append((a,b,score,np.nan))
    return pd.DataFrame(output,columns=OUT)


def setup(forest, axis, minimum, variant):
    if forest=="Nouragues":
        metric="incidence" if variant=="hour_incidence" else "passes"
        split={"separate_even_height":0,"separate_odd_height":1}.get(variant)
        return nouragues(minimum,metric,split)
    if forest=="Rio_Itaya":
        h,t,d = itaya()
        other = t if axis=="time" else d
    else:
        h = pd.read_csv(SALTO/"salto_captures.csv").set_index("species")[["low","high"]]
        other = pd.read_csv(HERE/"salto_food_types.csv").set_index("plant_type").T
    metric = "time" if axis=="time" else ("jaccard_2types" if variant=="min_two_foods" else "jaccard")
    return h, all_pairs(other,metric,minimum)


def correlation(x, y):
    # Rounding solely resolves mathematically equal fractions from different floating-point operations.
    x = rankdata(np.round(x,12),axis=-1)
    y = rankdata(np.round(y,12))
    x = x-x.mean(axis=-1,keepdims=True)
    y = y-y.mean()
    den = np.sqrt(np.sum(x*x,axis=-1)*np.sum(y*y))
    return np.divide(x@y,den,out=np.full_like(den,np.nan),where=den>0)


def evaluate(forest, axis, minimum, variant, ages):
    h, p = setup(forest, axis, minimum, variant)
    h = h[(h.sum(axis=1)>=minimum)&h.index.isin(ages["names"])].sort_index()
    p = p[p.a.isin(h.index)&p.b.isin(h.index)].copy()
    names = sorted(set(p.a)|set(p.b))
    if len(p)<3 or len(names)<3:
        return None,p.iloc[0:0]
    h=h.loc[names]
    ia = h.index.get_indexer(p.a)
    ib = h.index.get_indexer(p.b)
    n = h.sum(axis=1).to_numpy()
    q = (h.high / n).to_numpy()
    z = 1-np.abs(q[ia]-q[ib])
    y = p.other_overlap.to_numpy()
    observed = correlation(z,y).item()
    if not np.isfinite(observed):
        return None,p.iloc[0:0]
    # The simulated random vector is drawn once for the entire roster in each replicate.
    # Root location cancels from the order. All trees contribute approximately equally.
    index = pd.Index(ages["names"]).get_indexer(names)
    assert (index>=0).all()
    rng = np.random.default_rng(SEED)
    ranks_only, sampled = [], []
    smooth = np.sort((h.high.to_numpy()+0.5)/(n+1))
    for j, age in enumerate(ages["ages_ma"]):
        a = age[np.ix_(index,index)]
        cov = 1-a/age.max()
        draws = len(range(j,DRAWS,len(ages["ages_ma"])))
        raw = rng.standard_normal((draws,len(n))) @ np.linalg.cholesky(cov+1e-10*np.eye(len(n))).T
        order = np.argsort(np.argsort(raw,axis=1),axis=1)
        s = np.sort(q)[order]
        ranks_only.extend(correlation(1-np.abs(s[:,ia]-s[:,ib]),y))
        noisy = rng.binomial(n,smooth[order])/n
        sampled.extend(correlation(1-np.abs(noisy[:,ia]-noisy[:,ib]),y))
    result=dict(forest=forest,axis=axis,minimum=minimum,variant=variant,species=len(names),pairs=len(p),
                observations=h.to_numpy().sum(),rho=observed)
    for label,values in [("bm",ranks_only),("bm_count",sampled)]:
        v=np.asarray(values)
        v=v[np.isfinite(v)]
        result.update({label+"_draws":len(v),label+"_mean":v.mean(),label+"_q025":np.quantile(v,.025),
                       label+"_q975":np.quantile(v,.975),label+"_p_lower":(1+(v<=observed+1e-12).sum())/(1+len(v))})
    p["low_a"],p["high_a"]=h.low.to_numpy()[ia],h.high.to_numpy()[ia]
    p["low_b"],p["high_b"]=h.low.to_numpy()[ib],h.high.to_numpy()[ib]
    p["height_overlap"]=z
    for col in ["forest","axis","minimum","variant"]:
        p[col]=result[col]
    return result,p


def transfer(primary):
    result=[]
    for axis, frame in primary.groupby("axis"):
        for target in frame.forest.unique():
            train = frame[frame.forest!=target]
            test = frame[frame.forest==target].copy()
            assert train.forest.nunique()==1
            x,y=train.height_overlap.to_numpy(),train.other_overlap.to_numpy()
            intercept,slope=np.linalg.lstsq(np.c_[np.ones(len(x)),x],y,rcond=None)[0]
            test["predicted"]=np.clip(intercept+slope*test.height_overlap,0,1)
            test["constant"]=y.mean()
            same=test.merge(train[["a","b"]],on=["a","b"],validate="one_to_one")
            for sample,sub in [("all",test),("same_dyad",same)]:
                result.append(dict(axis=axis,held_forest=target,train_forest=train.forest.iloc[0],
                    train_pairs=len(train),sample=sample,test_pairs=len(sub),slope=slope,
                    constant_mae=(sub.other_overlap-sub.constant).abs().mean(),
                    height_mae=(sub.other_overlap-sub.predicted).abs().mean()))
    return pd.DataFrame(result)


def main():
    age = np.load(HERE/"ages.npz")
    stats, pairs = [], []
    for forest, axis in [("Nouragues","time"),("Rio_Itaya","time"),("Rio_Itaya","diet"),("Salto_Morato","diet")]:
        variants = ["main"]
        if forest=="Nouragues":
            variants += ["hour_incidence","separate_even_height","separate_odd_height"]
        if axis=="diet":
            variants.append("min_two_foods")
        for minimum in (5,10):
            for variant in variants:
                result,p=evaluate(forest,axis,minimum,variant,age)
                if result is None:
                    stats.append(dict(forest=forest,axis=axis,minimum=minimum,variant=variant))
                    continue
                stats.append(result)
                if variant=="main":
                    pairs.append(p)
    stats=pd.DataFrame(stats)
    primary=stats[(stats.minimum==5)&(stats.variant=="main")].sort_values("bm_p_lower")
    assert len(primary)==4
    stats.loc[primary.index,"holm_four"]=np.minimum(1,np.maximum.accumulate(primary.bm_p_lower.to_numpy()*np.arange(4,0,-1)))
    pairs=pd.concat(pairs,ignore_index=True)
    save=lambda f,name:f.to_csv(HERE/name,index=False,float_format="%.10g",lineterminator="\n")
    save(stats,"forest_tests.csv")
    save(pairs,"pair_axes.csv")
    save(transfer(pairs.query("minimum==5")),"forest_transfer.csv")


if __name__=="__main__":
    main()
