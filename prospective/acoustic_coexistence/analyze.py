"""Recompute both co-occurrence diagnostics from a local batter checkout."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.stats import hypergeom
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
BASE = Path("prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript")
REPS = 1999


def two_tails(x, null):
    lo = (1 + np.count_nonzero(null <= x + 1e-12)) / (len(null) + 1)
    hi = (1 + np.count_nonzero(null >= x - 1e-12)) / (len(null) + 1)
    return min(1., 2 * min(lo, hi))


def fraction(k, n, effort):
    return k / (k + effort * (n - k))


@lru_cache(maxsize=None)
def chance_disparity(n, m, upper, effort):
    v = np.arange(max(0, upper - m), min(n, upper) + 1)
    prob = hypergeom.pmf(v, n + m, n, upper)
    assert np.isclose(prob.sum(), 1)
    return prob @ abs(fraction(v, n, effort) - fraction(upper-v, m, effort))


def make_pairs(panels, sp, ages):
    rows = []
    for (forest, condition), data in panels:
        assert data.effort_ratio.nunique() == 1
        effort = data.effort_ratio.iloc[0]
        for a, b in combinations(data.itertuples(), 2):
            n, m = int(a.records), int(b.records)
            high = int(a.high + b.high)
            delta = abs(fraction(a.high, n, effort) - fraction(b.high, m, effort))
            i, j = sp.index(a.species), sp.index(b.species)
            y = delta - chance_disparity(n, m, high, effort)
            rows.append((forest,condition,i,j,y,np.log2(ages[:,i,j]).mean()))
    return pd.DataFrame(rows,columns="forest condition i j disparity log_age".split())


def centered(matrix, panels):
    out = matrix.astype(float).copy()
    for ids in panels:
        out[ids] -= out[ids].mean(axis=0)
    return out


def bm_bandwidth(ages, tree_heights, mass, band, rng):
    """Simulate a species-level trait conditional on mass along the 20 trees."""
    X = np.column_stack((np.ones(len(mass)), mass))
    sim = np.empty((len(mass), REPS))
    for draw, age in enumerate(ages):
        root = tree_heights[draw]
        lower = np.linalg.cholesky((root - age) / root + np.eye(len(mass))*1e-10)
        xw = solve_triangular(lower, X, lower=True)
        yw = solve_triangular(lower, band, lower=True)
        beta = np.linalg.lstsq(xw, yw, rcond=None)[0]
        sd = np.sqrt(np.sum((yw - xw @ beta)**2) / (len(mass)-2))
        ids = np.arange(draw, REPS, len(ages))
        sim[:,ids] = (X @ beta)[:,None] + sd * lower @ rng.normal(size=(len(mass),len(ids)))
    return sim


def pair_test(panels, tr, sp, ages, heights, rng):
    d = make_pairs(panels, sp, ages)
    i, j = d.i.to_numpy(), d.j.to_numpy()
    groups = list(d.groupby(["forest","condition"]).indices.values())
    w = 1 / (d.groupby(["forest","condition"]).i.transform("size").to_numpy()
             * d.groupby("forest").condition.transform("nunique").to_numpy()
             * d.forest.nunique())
    assert np.isclose(w.sum(),1)
    rootw = np.sqrt(w)
    y = centered(d.disparity.to_numpy(),groups)
    mass = np.log2(tr.analysis_mass_g.to_numpy())
    X = centered(np.column_stack((d.log_age,abs(mass[i]-mass[j]))),groups)
    xw = rootw[:,None] * X
    b = np.linalg.pinv(xw)
    if np.linalg.matrix_rank(xw) < 2:
        raise ValueError("not enough variation in age and mass")
    yw = rootw*y
    yr = yw - xw @ (b @ yw)
    def stats(traits):
        dx = centered(abs(traits[i]-traits[j]),groups)
        dxw = rootw[:,None]*dx
        rx = dxw - xw @ (b @ dxw)
        ss = (rx**2).sum(0)
        slope = (yr @ rx) / ss
        r = (yr @ rx) / np.sqrt((yr @ yr)*ss)
        return slope,r,dx
    observed = np.log2(tr[["Band","PF","duration"]].to_numpy())
    slope, corr, dx = stats(observed)
    simulated = bm_bandwidth(ages,heights,mass,observed[:,0],rng)
    _,null,_ = stats(simulated)
    assert np.isfinite(null).all()
    full = np.column_stack((X,dx[:,0]))
    held = []
    for f in sorted(d.forest.unique()):
        test = d.forest.to_numpy() == f
        train = ~test
        gain = []
        for k in (2,3):
            design = full[:,:k]*rootw[:,None]
            beta = np.linalg.lstsq(design[train],yw[train],rcond=None)[0]
            gain.append(np.average((y[test]-full[test,:k] @ beta)**2,weights=w[test]))
        held.append((f,gain[0],gain[1],gain[0]-gain[1],beta[-1]))
    folds = pd.DataFrame(held,columns="forest baseline_mse bandwidth_mse gain leaveout_slope".split())
    summary = dict(forests=d.forest.nunique(),panels=len(groups),species=len(sp),
        pairs=len(set(zip(np.minimum(i,j),np.maximum(i,j)))),pair_instances=len(d),
        bandwidth_slope=slope[0],bandwidth_r=corr[0],p=two_tails(corr[0],null),
        null_r025=np.quantile(null,.025),null_r975=np.quantile(null,.975),
        min_leaveout=folds.leaveout_slope.min(),max_leaveout=folds.leaveout_slope.max(),
        baseline_mse=folds.baseline_mse.mean(),bandwidth_mse=folds.bandwidth_mse.mean(),
        held_gain=folds.gain.mean(),held_improved=int(sum(folds.gain>0)),
        peak_slope=slope[1],duration_slope=slope[2])
    d["species_a"] = [sp[k] for k in i]; d["species_b"] = [sp[k] for k in j]
    d["log2_mass_gap"] = abs(mass[i]-mass[j])
    d["log2_bandwidth_gap"] = abs(observed[i,0]-observed[j,0])
    return summary, folds, d.drop(columns=["i","j"]), null


def layer_distance(counts, dist):
    # Ordered and unordered pairs give the same mean distance.
    total = counts.sum(axis=1)
    den = total**2 - (counts**2).sum(axis=1)
    return np.einsum("ij,ij->i",counts @ dist,counts) / den


def mix_test(panels, rng):
    rows = []
    draws = []
    for (forest,condition),g in panels:
        n = g.records.to_numpy(int)
        h = g.high.to_numpy(int)
        low = n-h
        if min(h.sum(),low.sum())<5 or min(np.count_nonzero(h),np.count_nonzero(low))<2:
            continue
        logb = np.log2(g.Band.to_numpy())
        dist = abs(logb[:,None]-logb)
        observed = (layer_distance(h[None,:],dist)[0]+layer_distance(low[None,:],dist)[0])/2
        sampled = []
        total = 0
        while total < REPS:
            up = rng.multivariate_hypergeometric(n,int(h.sum()),size=REPS-total)
            assert np.all(up.sum(1)==h.sum())
            dn = n-up
            ok = (np.count_nonzero(up,axis=1)>=2)&(np.count_nonzero(dn,axis=1)>=2)
            if np.any(ok):
                block = (layer_distance(up[ok],dist)+layer_distance(dn[ok],dist))/2
                sampled.append(block)
                total += len(block)
        sim = np.concatenate(sampled)
        draws.append(sim)
        rows.append((forest,condition,len(g),int(h.sum()),int(low.sum()),observed,sim.mean()))
    tab = pd.DataFrame(rows,columns="forest condition species high low observed expected".split())
    if tab.empty: return {},tab,np.empty(0)
    w = 1 / (tab.groupby("forest").forest.transform("size").to_numpy()*tab.forest.nunique())
    null = w @ np.stack(draws)
    obs = w @ tab.observed
    by_forest = tab.groupby("forest")[["observed","expected"]].mean()
    est = dict(forests=len(by_forest),panels=len(tab),observed=obs,expected=null.mean(),
             delta=obs-null.mean(),p=two_tails(obs,null),null025=np.quantile(null,.025),
             null975=np.quantile(null,.975),greater_forests=int(sum(by_forest.observed>by_forest.expected)))
    return est,tab,null


def main(repo):
    parent = repo/BASE
    inputs = [parent/"traits.csv",parent/"all_pair_layer_transfer/field_inventory.csv",
              parent/"all_pair_layer_transfer/node_ages.npz"]
    hashes = {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in inputs}
    (OUT/"input_hashes.json").write_text(json.dumps(hashes,indent=2))
    traits, field = (pd.read_csv(x) for x in inputs[:2])
    assert not traits.species.duplicated().any()
    tree = np.load(inputs[2])
    names = list(tree["names"]); ages = tree["ages_ma"]
    heights = ages.max(axis=(1,2))
    rows = field.query("tree_match and forest!='PedrasGrandes' and records>=5").merge(
        traits,on="species",validate="many_to_one").query("analysis_mass_g>0 and Band>0")
    assert np.all(rows.high+rows.low==rows.records) and (rows.effort_ratio>0).all()
    assert not rows.duplicated(["method","forest","condition","species"]).any()
    assert (rows.PF>0).all() and (rows.duration>0).all()
    pair_summaries=[];mix_summaries=[];folds=[];mix_rows=[];dyads=[];nulls={};coverage=[]
    for method_index,method in enumerate(("capture","acoustic")):
        for run,(cut,diet) in enumerate(((5,"all"),(10,"all"),(5,"invertebrate100"))):
            base = rows[(rows.method==method)&(rows.records>=cut)]
            if diet!="all": base=base[base.det_inv==100]
            panels=[]
            for key,g in base.groupby(["forest","condition"],sort=True):
                g = g.sort_values("species")
                coverage.append((method,cut,diet,*key,len(g),len(g)>=3))
                if len(g)>=3: panels.append((key,g))
            if len({k[0] for k,g in panels})<2: continue
            d = pd.concat([g for _,g in panels])
            sp = sorted(d.species.unique()); ix=[names.index(n) for n in sp]
            tr = traits.set_index("species").loc[sp]
            a = ages[:,ix][:,:,ix]
            meta=dict(method=method,cutoff=cut,diet=diet)
            rng=np.random.default_rng(160241+50*method_index+run)
            ps,fold,dyad,pnull=pair_test(panels,tr,sp,a,heights,rng)
            ms,detail,mnull=mix_test(panels,rng)
            pair_summaries.append(dict(**meta,**ps))
            mix_summaries.append(dict(**meta,**ms))
            folds.append(fold.assign(**meta));mix_rows.append(detail.assign(**meta));dyads.append(dyad.assign(**meta))
            nulls[f"{method}_{cut}_{diet}_pair"]=pnull
            nulls[f"{method}_{cut}_{diet}_mix"]=mnull
    ps=pd.DataFrame(pair_summaries);ms=pd.DataFrame(mix_summaries)
    p=np.array([ps.iloc[0].p,ms.iloc[0].p]); order=np.argsort(p)
    adj=np.empty(2);adj[order]=np.minimum(1,np.maximum.accumulate(p[order]*[2,1]))
    for tab,val,name in [(ps,adj[0],"pair_results"),(ms,adj[1],"layer_results")]:
        assert tab.iloc[0]["method"]=="capture" and tab.iloc[0].diet=="all" and tab.iloc[0].cutoff==5
        tab.loc[tab.index[0],"primary_holm_p"]=val
        tab.to_csv(OUT/f"{name}.csv",index=False)
        print(name,tab.round(4).to_string(index=False))
    for tabs,name in [(folds,"held_forests.csv"),(mix_rows,"observed_layers.csv"),(dyads,"pair_data.csv.gz")]:
        pd.concat(tabs,ignore_index=True).to_csv(OUT/name,index=False)
    pd.DataFrame(coverage,columns="method cutoff diet forest condition eligible_species used_pair_test".split()).to_csv(OUT/"coverage.csv",index=False)
    np.savez_compressed(OUT/"nulls.npz",**nulls)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("repo",type=Path)
    with threadpool_limits(limits=1):
        main(parser.parse_args().repo)
