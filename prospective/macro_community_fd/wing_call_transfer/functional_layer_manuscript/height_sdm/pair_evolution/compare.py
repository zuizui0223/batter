"""Compare the existing 3D activity map, withheld forest observations and unpruned trees."""
import argparse
from itertools import combinations
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.special import expit

HERE = Path(__file__).resolve().parent
SDM = HERE.parent
PAPER = SDM.parent
sys.path.insert(0, str(PAPER/"spacetime_niche"))
from spacing import kernels, measurements, null, holm
sys.path.insert(0, str(PAPER.parent/"sister_species_layers"))
from extract_sisters import dated_pairs

N = 4999
MODE = ["wing", "call", "diet"]


def write(rows, filename):
    pd.DataFrame(rows).to_csv(HERE/filename, index=False, float_format="%.9g")


def compare_map(ages, trees):
    coverage = pd.read_csv(SDM/"map_coverage.csv").set_index("species")
    with Dataset(SDM/"forest_height_sdm.nc") as nc:
        names = list(nc["species"][:])
        value = nc["relative_suitability"][:].filled(np.nan).astype(float)
        z = np.asarray(nc["height"][:])
        climate = nc["climate_score"][:].filled(np.nan)
        measured = np.isfinite(value)
        use = measured.any(axis=1)
        assert measured.sum() == 8798 and use.any(axis=0).sum() == 267
        assert np.allclose(np.nansum(value, axis=1)[use], climate[use], atol=3e-7)
    if trees:
        with ZipFile(trees) as archive:
            matches = dated_pairs(archive, set(names))
        sister = {pair: len(draws) for pair, draws in matches.items()}
    else:
        old = pd.read_csv(HERE/"map_pairs.csv")
        sister = {(r.a,r.b):r.sister_trees for r in old.itertuples()}
    out = []
    for a,b in combinations(sorted(names), 2):
        if coverage.loc[a,"region"] != coverage.loc[b,"region"]:
            continue
        ia, ib = names.index(a), names.index(b)
        shared = measured[ia] & measured[ib]
        cells = shared.sum(axis=0) >= 3
        if not cells.any():
            continue
        mask = shared[:,cells]
        p = np.where(mask, value[ia][:,cells], 0)
        q = np.where(mask, value[ib][:,cells], 0)
        p /= p.sum(axis=0)
        q /= q.sum(axis=0)
        overlap = np.minimum(p,q).sum(axis=0)
        gap = z @ (q-p)
        assert np.allclose(1-overlap, np.abs(q-p).sum(axis=0)/2)
        row = dict(region=coverage.loc[a,"region"],a=a,b=b,cells=int(cells.sum()),
                   full_cells=int(mask.all(axis=0).sum()),overlap=overlap.mean(),
                   mean_b_minus_a_m=gap.mean(),abs_gap_m=np.abs(gap).mean(),
                   split_ma=ages.loc[a,b],sister_trees=sister.get((a,b),0))
        for suffix, weights in [("a",p),("b",q)]:
            row["upper16_24_full_"+suffix] = weights[z>=16][:,mask.all(axis=0)].sum(axis=0).mean() if row["full_cells"] else np.nan
        out.append(row)
    return pd.DataFrame(out)


def read_field(tips):
    obs = pd.read_csv(SDM/"observations.csv").sort_values(["forest","species","level"])
    predictions = pd.read_csv(SDM/"forest_validation.csv")
    pred = predictions.query("assumption == 'band' and model == 'canopy_height'").set_index(["forest","species"])
    rows = []
    for (forest,species), group in obs.groupby(["forest","species"]):
        effort = group.effort.to_numpy()
        counts = group["count"].to_numpy()
        f = np.asarray([float(k) for k in pred.loc[(forest,species),"predicted"].split("|")])
        assert np.allclose(counts/counts.sum(),np.fromstring(pred.loc[(forest,species),"observed"],sep="|"),atol=1e-7)
        order = np.linspace(0,1,len(group))
        def center(values):
            rate = values/effort
            return order@rate/rate.sum()
        rows.append(dict(forest=forest,species=species,region=group.region.iloc[0],tip=tips.index(species),
                         total=int(counts.sum()),low=counts[0],high=counts[-1],effort_ratio=effort[-1]/effort[0],
                         observed=center(counts),predicted=center(f)))
    return pd.DataFrame(rows)


def rank_pairs(field):
    rows = []
    for forest,group in field.groupby("forest"):
        for a,b in combinations(group.sort_values("species").itertuples(),2):
            measured = b.observed-a.observed
            forecast = b.predicted-a.predicted
            same = np.sign(measured)==np.sign(forecast)
            score = np.nan if abs(measured)<=1e-7 else (.5 if abs(forecast)<=1e-7 else float(same))
            rows.append(dict(region=a.region,forest=forest,a=a.species,b=b.species,min_count=min(a.total,b.total),
                             observed_gap=measured,heldout_gap=forecast,rank_score=score))
    return pd.DataFrame(rows)


def trait_distances(names):
    table = pd.read_csv(PAPER/"traits.csv").set_index("species").loc[names]
    columns = {"wing":["regional_AR"],"wing_global":["AR","WL_N_m2"],
               "call":["PF","duration","Band"],"diet":[k for k in table if k.startswith("rank_")]}
    out = {}
    for kind,cols in columns.items():
        x = table[cols].to_numpy(float)
        valid = np.isfinite(x).all(axis=1)
        z = np.full_like(x, np.nan)
        if kind == "diet":
            valid &= (x.sum(axis=1)>0)
            z[valid] = np.sqrt(x[valid]/x[valid].sum(axis=1,keepdims=True))
        else:
            assert (x[valid]>0).all()
            xv = np.log(x[valid])
            z[valid] = (xv-xv.mean(axis=0))/xv.std(axis=0)
        diff = z[:,None,:]-z[None,:,:]
        out[kind] = np.sqrt(np.sum(diff**2,axis=2)/(2 if kind=="diet" else len(cols)))
    return out


def center_within_forest(matrix, forests):
    centered = matrix.copy()
    for forest in np.unique(forests):
        ix = forests==forest
        centered[ix] -= np.mean(matrix[ix],axis=0)
    return centered


def weighted_r(x,y,w,forests):
    x = center_within_forest(x,forests)
    y = center_within_forest(y,forests)
    den = np.sqrt((w@(x*x))*(w@(y*y)))
    return np.divide(w@(x*y),den,out=np.zeros_like(den),where=den>1e-12)


def test_distances(field,ages,names,full_ages):
    bm = kernels(full_ages)[0]
    region_by_tip = field.drop_duplicates("species").set_index("species").loc[names,"region"].to_numpy()
    distance = trait_distances(names)
    records = []
    for cutoff in (5,10):
        panel = field[field.low+field.high>=cutoff].reset_index(drop=True)
        sim = null(panel,bm,"acoustic")
        upper = expit(measurements(panel,30)[0])
        edges = []
        for forest,grp in panel.groupby("forest"):
            for ia,ib in combinations(grp.index,2):
                row_a,row_b = panel.iloc[ia],panel.iloc[ib]
                edges.append((forest,row_a.region,ia,ib,names.index(row_a.species),names.index(row_b.species)))
        edge = pd.DataFrame(edges,columns=["forest","region","ia","ib","a","b"])
        for kind in ["height"]+MODE+["wing_global"]:
            e = edge.copy()
            if kind != "height":
                e["trait"] = distance[kind][e.a,e.b]
                e = e[np.isfinite(e.trait)]
            # Require at least three eligible species: two yield only one pair.
            e = e[e.groupby("forest").a.transform("size")>=3].copy()
            if e.empty:
                continue
            forests = e.forest.to_numpy()
            aa,bb = e.a.to_numpy(),e.b.to_numpy()
            ii,jj = e.ia.to_numpy(),e.ib.to_numpy()
            w = (1/(e.region.nunique()*e.groupby("region").forest.transform("nunique")*
                    e.groupby("forest").ia.transform("size"))).to_numpy()
            assert np.isclose(w.sum(),1)
            g = np.abs(upper[ii]-upper[jj])[:,None]
            base = dict(minimum=cutoff,variable=kind,species=len(set(aa)|set(bb)),forests=e.forest.nunique(),
                        regions=e.region.nunique(),forest_pairs=len(e),distinct_pairs=len(set(zip(aa,bb))))
            known = np.array(sorted(set(aa)|set(bb)))
            rng = np.random.default_rng(120316)
            swaps = np.tile(np.arange(len(names)),(N,1))
            for region in np.unique(region_by_tip[known]):
                idx = known[region_by_tip[known]==region]
                swaps[:,idx] = idx[np.argsort(rng.random((N,len(idx))),axis=1)]
            phy = ages[aa,bb][:,None]
            phy_null = ages[swaps[:,aa],swaps[:,bb]].T
            trait = g if kind=="height" else e.trait.to_numpy()[:,None]
            def save(test,x,y,null_corr):
                r = weighted_r(x,y,w,forests).item()
                p = (1+np.sum(null_corr>=r-1e-12))/(1+len(null_corr))
                records.append(dict(**base,test=test,r=r,null_mean=null_corr.mean(),
                                    null_low=np.quantile(null_corr,.025),null_high=np.quantile(null_corr,.975),p=p))
            save("signal_tip_shuffle",phy,trait,weighted_r(phy_null,trait,w,forests))
            if kind!="height":
                g_sim = np.abs(sim[ii]-sim[jj])
                save("height_trait_BM",trait,g,weighted_r(trait,g_sim,w,forests))
    out = pd.DataFrame(records)
    for (cutoff,test),grp in out[out.variable.ne("wing_global")].groupby(["minimum","test"]):
        out.loc[grp.index,"p_holm"] = holm(grp.p.to_numpy())
    return out


def main(trees):
    with np.load(PAPER/"acoustic_resource_validation/expanded_node_ages.npz") as arc:
        tips = arc["names"].tolist()
        full = arc["ages_ma"]
    names = sorted(pd.read_csv(SDM/"map_coverage.csv").species)
    ix = [tips.index(sp) for sp in names]
    age = full.mean(axis=0)[np.ix_(ix,ix)]
    pairs = compare_map(pd.DataFrame(age,index=names,columns=names),trees)
    field = read_field(tips)
    ranks = rank_pairs(field)
    write(pairs,"map_pairs.csv")
    write(ranks,"forest_pairs.csv")
    rows = []
    for cut in (5,10):
        for forest,g in ranks[ranks.min_count>=cut].groupby("forest"):
            rows.append(dict(minimum=cut,forest=forest,distinct_pairs=len(g),untied=g.rank_score.count(),
                             rank_accuracy=g.rank_score.mean()))
    write(rows,"forest_scores.csv")
    write(test_distances(field,age,names,full),"trait_phylogeny.csv")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--trees",type=Path,help="Original PHYLACINE zip; otherwise use archived full-tree sister counts")
    main(parser.parse_args().trees)
