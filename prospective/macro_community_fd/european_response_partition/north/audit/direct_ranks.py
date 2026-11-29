"""Complete-pair, unadjusted recorded-cell R50 ordering. See DESIGN.md."""
import contextlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "input"
EU = HERE.parents[1] / "eu"
REF = "5218507"
PARTNERS = {
    "2432655": "Rhinolophus ferrumequinum",
    "2432439": "Myotis daubentonii",
    "2432389": "Myotis nattereri",
    "5218522": "Nyctalus leisleri",
}
STRATA = ["dataset_key", "year", "bx", "by"]
CELLS = ["cell_x", "cell_y"]


def canonical_prefix(path, directory, boundary):
    code = path.read_text()
    assert code.count(boundary) == 1
    namespace = {"__file__": str(path)}
    with contextlib.chdir(directory):
        exec(compile(code.split(boundary)[0], str(path), "exec"), namespace)
    return namespace


def regions():
    north = canonical_prefix(INPUT / "src/fixed_northern_transfer_v1.py", INPUT,
                             "taxa=sorted(set(roster)|set(target))")
    south = canonical_prefix(EU / "src/gedi_strict_source_block_v1.py", EU / "data",
                             'names=["neutral","TLG","TLG+R50","TLG+PAVD","TLG+R50+PAVD"]')
    good = south["ct"].loc[south["valid"], CELLS]
    # Raw rows preserve records and license totals even when multiple sources
    # or licenses supply an endpoint. Domain is the original strict fit mask.
    old = north["train"].merge(good, on=CELLS, validate="many_to_one")
    old["screened_records"] = old["records"]
    new = north["test"]
    assert set(old.dataset_key).isdisjoint(new.dataset_key)
    assert set(old[["bx", "by"]].itertuples(index=False, name=None)).isdisjoint(
        new[["bx", "by"]].itertuples(index=False, name=None))
    return {"discovery": old, "north": new}


def summarize_groups(frame):
    grouped = frame.groupby(["bx", "by"])[["probability", "delta"]].mean()
    return grouped.mean().to_numpy()


def cluster(frame, cols):
    keys = frame[cols].apply(tuple, axis=1)
    levels = keys.unique().tolist()
    def point(m):
        return summarize_groups(frame.loc[m])[0]
    own = np.array([point(keys.map(lambda x: x == v)) for v in levels])
    omit = [point(keys.map(lambda x: x != v)) for v in levels] if len(levels)>1 else []
    return {
        "positive": int((own > 0.5 + 1.e-12).sum()),
        "equal": int((np.abs(own-0.5) <= 1.e-12).sum()),
        "negative": int((own < 0.5 - 1.e-12).sum()),
        "omit_min": float(min(omit)) if omit else None,
        "omit_max": float(max(omit)) if omit else None,
    }


def rank_pair(a, b):
    va = a.R50.to_numpy(float)
    vb = b.R50.to_numpy(float)
    shared = np.intersect1d(a.cell, b.cell)
    shared_count = len(shared)
    n = len(a)*len(b) - shared_count
    if n == 0:
        return None
    s = np.sort(vb)
    wins = np.searchsorted(s, va, side="left").sum()
    ties = np.searchsorted(s, va, side="right").sum() - wins - shared_count
    ties, wins = int(ties), int(wins)
    delta = (len(b)*va.sum()-len(a)*vb.sum()) / n
    probability = (wins + .5 * ties)/n
    if len(a)*len(b) <= 250000:
        d = (va[:, None] - vb)[a.cell.to_numpy()[:,None]!=b.cell.to_numpy()]
        assert len(d) == n and np.isclose(d.mean(),delta,atol=1e-12)
        assert int((d > 0).sum()) == wins and int((d == 0).sum()) == ties
    aid = set(a.cell) if len(b) > 1 else set(a.cell) - set(shared)
    bid = set(b.cell) if len(a) > 1 else set(b.cell) - set(shared)
    return n, probability, delta, aid, bid, ties


def direct(data, key, region):
    d = data[data.species_key.isin([key, REF])].copy()
    d["cell"] = pd.factorize(pd.MultiIndex.from_frame(d[CELLS]))[0]
    d.R50 = pd.to_numeric(d.R50)
    rf = d[["cell", "R50"]].drop_duplicates().set_index("cell").R50
    assert rf.index.is_unique and np.isfinite(rf).all()
    rows, pooled, each = [], set(), {key: set(), REF: set()}
    for strata, obs in d.groupby(STRATA):
        v = obs.drop_duplicates(["species_key","cell"])
        a, b = v[v.species_key==key], v[v.species_key==REF]
        if a.empty or b.empty:
            continue
        result = rank_pair(a,b)
        if result is None:
            continue
        n, probability, delta, aid, bid, ties = result
        each[key].update(aid)
        each[REF].update(bid)
        pooled.update(aid | bid)
        rows.append(dict(zip(STRATA,strata)) |
                    {"n":n,"probability":probability,"delta":delta,"ties":ties})
    df = pd.DataFrame(rows)
    primary = {
        "region":region,"species":PARTNERS[key],"species_key":key,
        "partner_all_eligible_cells":int(d.loc[d.species_key==key,"cell"].nunique()),
        "auritus_all_eligible_cells":int(d.loc[d.species_key==REF,"cell"].nunique()),
        "partner_all_eligible_records":int(d.loc[d.species_key==key,"screened_records"].sum()),
        "auritus_all_eligible_records":int(d.loc[d.species_key==REF,"screened_records"].sum()),
        "complete_comparisons":sum(int(r["n"]) for r in rows),
        "exact_R50_ties":sum(int(r["ties"]) for r in rows),
        "strata":len(df),"blocks":len(df[["bx","by"]].drop_duplicates()) if len(df) else 0,
        "providers":int(df.dataset_key.nunique()) if len(df) else 0,
        "endpoint_cells":len(pooled),"partner_endpoint_cells":len(each[key]),
        "auritus_endpoint_cells":len(each[REF])}
    rr = rf.loc[sorted(pooled)].to_numpy(float)
    if rows:
        prob, delta = summarize_groups(df)
        nstrata = df.groupby(["bx","by"]).n.transform("size")
        sw = (1/(nstrata*primary["blocks"])).groupby(df.dataset_key).sum()
        assert np.isclose(sw.sum(),1)
        primary.update(probability=float(prob), mean_delta_R50=float(delta),
                       max_provider_weight=float(sw.max()))
        for name, cols in [("block",["bx","by"]),("provider",["dataset_key"])]:
            for k,v in cluster(df, cols).items():
                primary[f"{name}_{k}"] = v
        primary.update(dict(zip(["R50_min","R50_q05","R50_q50","R50_q95","R50_max"],
                                np.quantile(rr,[0,.05,.5,.95,1]).tolist())))
    return primary,rr


if __name__=="__main__":
    records = []
    source = regions()
    for key in PARTNERS:
        old, sr = direct(source["discovery"],key,"discovery")
        new, nr = direct(source["north"],key,"north")
        if len(nr) and len(sr):
            for lo, hi, k in [(sr.min(),sr.max(),"full"),
                              (*np.quantile(sr,[.05,.95]),"central90")]:
                inside = (nr>=lo)&(nr<=hi)
                new[f"n_inside_south_{k}"] = int(inside.sum())
                new[f"fraction_inside_south_{k}"] = float(inside.mean())
        records.extend([old,new])
    pd.DataFrame(records).to_csv(HERE/"direct_ranks.csv",index=False)
    (HERE/"direct_ranks.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")
    for a in records:
        print(a["species"],a["region"],a["complete_comparisons"],a["strata"],a["blocks"],
              a["providers"],a.get("probability"),a.get("mean_delta_R50"))
