"""Repeat the Myotis bands without requiring every nuisance taxon to appear.

Random draws, ten-species B2 parametrization, frozen scales and penalty stay the same.
Only the two Myotis contrasts within a sampled connected component are released.
When a nuisance species is missing, its pair rows are absent from the likelihood.
We do not output a coefficient for an absent species.
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from network import HERE, REF, TARGET, SEED, Model, input_data


def graph(mask, model):
    a, b = model.sa_group[mask], model.sb_group[mask]
    graph = csr_matrix((np.ones(len(a)), (a, b)), shape=(model.n, model.n))
    return connected_components(graph, directed=False)[1]


def one(task):
    region, scheme, it, leave = task
    model = MODELS[region]
    g = len(model.block_ids) if scheme == "block" else len(model.provider_ids)
    if leave:
        mult = np.ones(g, dtype=int)
        mult[it] = 0
    else:
        rng = np.random.default_rng(np.random.SeedSequence([SEED, region, int(scheme == "provider"), it, 1031]))
        mult = np.bincount(rng.choice(g, size=g, replace=True), minlength=g)
    group_unit = model.group_block if scheme == "block" else model.group_provider
    components = graph(mult[group_unit] > 0, model)
    live = components[FOCI] == components[REF_IDX]
    result = np.full(len(FOCI), np.nan)
    if np.any(live):
        sl, _, grad = model.fit(model.weights(scheme, mult))
        result[live] = sl[FOCI[live]] - sl[REF_IDX]
    return [it, *result]


def main(args):
    global MODELS, FOCI, REF_IDX
    data, trait = input_data()
    a, b = data["A"], data["B"]
    original = [data["ix"][k] for k in data["roster"]]
    keep = np.isin(b["sa"], original) & np.isin(b["sb"], original)
    ids = np.unique(np.r_[b["sa"][keep], b["sb"][keep]]).tolist()
    keys = [data["taxa"][i] for i in ids]
    FOCI = np.array([keys.index(k) for k in TARGET if k in keys])
    REF_IDX = keys.index(REF)
    old = np.isin(a["sa"], ids) & np.isin(a["sb"], ids)
    sd = a["raw"][np.unique(np.r_[a["ca"][old], a["cb"][old]])].std(axis=0)
    ar = trait.loc[keys, "AR"].to_numpy(float)
    az = (ar - ar.mean()) / ar.std()
    labels = [trait.loc[keys[i], "species"].replace("_", " ") for i in FOCI]
    assert labels == ["Myotis daubentonii","Myotis nattereri","Nyctalus leisleri"]
    MODELS = [Model(a, ids, old, az, sd), Model(b, ids, keep, az, sd)]
    points = []
    for model in MODELS:
        pt, model.full, _ = model.fit(model.weights("block", np.ones(len(model.block_ids))))
        points.append(pt[FOCI] - pt[REF_IDX])
    report = {}
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("fork")) as pool:
        for r, rn in enumerate(["europe","north"]):
            report[rn] = {}
            for sch in ["block","provider"]:
                cols = ["draw", *labels]
                primary = pd.read_csv(HERE / "result" / f"{rn}_{sch}_draws.csv")[cols]
                absent = primary.loc[primary[labels[0]].isna(), "draw"].to_list()
                additional = pd.DataFrame(list(pool.map(one, [(r,sch,j,False) for j in absent],chunksize=4)), columns=cols)
                full = primary.set_index("draw")
                if len(additional):
                    full.update(additional.set_index("draw"))
                full.to_csv(HERE / "result" / f"{rn}_{sch}_available_draws.csv")
                ci = {}
                for title, sublabels, point in [("myotis",labels[:2],points[r][:2]),("all",labels,points[r])]:
                    x = full[sublabels].dropna().to_numpy()
                    sd = x.std(axis=0,ddof=1)
                    crit = np.quantile(np.max(np.abs((x-point)/sd),axis=1),.95)
                    ci[title]={"labels":sublabels,"n_joint_draws":len(x),"joint_centered_95":np.column_stack([point-crit*sd,point+crit*sd]).tolist()}
                n = len(MODELS[r].block_ids) if sch=="block" else len(MODELS[r].provider_ids)
                omit = pd.DataFrame(list(pool.map(one,[(r,sch,j,True) for j in range(n)])),columns=cols)
                omit = omit.rename(columns={"draw":"omitted_index"})
                omit.to_csv(HERE / "result" / f"{rn}_{sch}_delete_one.csv", index=False)
                ci["delete_one"] = {k:{"available":int(omit[k].count()),"omissions":n,"min":float(omit[k].min()),"max":float(omit[k].max())} for k in labels}
                ci["n_pair_available"] = {k:int(full[k].count()) for k in labels}
                report[rn][sch] = ci
                print(rn,sch,json.dumps(ci),flush=True)
        (HERE / "result/support_sensitivity.json").write_text(json.dumps(report,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--workers",type=int,default=4)
    main(p.parse_args())
