"""Compare shared and regional R50 terms with crossed provider or physical-block holdouts."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT/"north/fit"))
sys.path.insert(0,str(ROOT/"crossed/input"))
from network import Model
from prepare import load_data
from validate import dense

RIDGE = .1
COLUMNS = ["no_R50","shared_R50","regional_R50"]
DELTAS = ["regional_minus_shared","shared_minus_no_R50","regional_minus_no_R50"]


def source_frame(a,b):
    sites = sorted(set(tuple(x) for x in a["block_keys"]) | set(tuple(x) for x in b["block_keys"]))
    blocks = {v:i for i,v in enumerate(sites)}
    frames = []
    for region,d in enumerate((a,b)):
        g = d["gi"]
        zone=np.array([blocks[tuple(k)] for k in d["block_keys"]])
        frames.append(pd.DataFrame({"region":region, "row":np.arange(len(g)), "group":g,
                 "provider":np.asarray(d["sources"])[g], "year":np.asarray(d["years"])[g],
                 "block":zone[d["block"]], "a":d["sa"], "b":d["sb"]}))
    return pd.concat(frames,ignore_index=True)


def match(rows):
    both = rows.groupby("cell",sort=False).region.transform("nunique") == 2
    return rows.loc[both].copy()


def largest_component(rows):
    edges = rows[["a","b"]].drop_duplicates().to_numpy()
    adj = defaultdict(set)
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    groups = []
    while adj:
        todo = [next(iter(adj))]
        reached = set()
        while todo:
            node = todo.pop()
            if node not in reached:
                reached.add(node)
                todo.extend(adj.pop(node, ()))
        groups.append(sorted(reached))
    return sorted(groups,key=lambda x:(-len(x),x))[0] if groups else []


def weight(rows):
    grouped=["cell","region"]
    providers=rows.provider.nunique()
    cells=rows.groupby("provider",sort=False).cell.transform("nunique")
    blocks=rows.groupby(grouped,sort=False).block.transform("nunique")
    groups=rows.groupby(grouped+["block"],sort=False).group.transform("nunique")
    counts=rows.groupby(["region","group"],sort=False).row.transform("size")
    w=1/(2.*providers*cells*blocks*groups*counts)
    assert np.isclose(w.sum(),1.) and np.allclose(w.groupby(rows.region).sum(),.5)
    return w.to_numpy()


def solve(objective, size):
    fit=minimize(objective,np.zeros(size),method="L-BFGS-B",jac=True,
                 options={"maxiter":400,"ftol":1e-13,"gtol":1e-8})
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x


def model_score(train, test, ids, audit=False, test_data=None):
    targets=DATA if test_data is None else test_data
    selected = [(train.loc[train.region==r,"row"].to_numpy(),
                 test.loc[test.region==r,"row"].to_numpy()) for r in (0,1)]
    endpoints = [d["raw"][np.unique(np.r_[d["ca"][ix],d["cb"][ix]])]
                 for d,(ix,_) in zip(DATA,selected)]
    sd=np.concatenate(endpoints).std(axis=0)
    ars=AR[ids]
    az=(ars-ars.mean())/ars.std() if ars.std()>1e-12 else np.zeros(len(ars))
    tr=[Model(d,ids,ix,az,sd) for d,(ix,_) in zip(DATA,selected)]
    te=[Model(d,ids,it,az,sd) if len(it) else None for d,(_,it) in zip(targets,selected)]
    wa=weight(train)
    # Conditional on a region, each provider receives equal mass. Each term in
    # the joint objective below uses weight which sums to 0.5 in that region.
    ws=[wa[train.region.to_numpy()==r] for r in (0,1)]
    n=len(ids)
    k=tr[0].dimension-n
    scores=np.empty((len(test),3))
    errors=[]
    for mode in range(3):
        def params(p,r):
            if mode==0:
                r50=np.zeros(n)
            elif mode==1:
                r50=p[2*k:2*k+n]
            else:
                r50=p[2*k:2*k+n]+(2*r-1)*p[2*k+n:]
            return np.r_[p[r*k:(r+1)*k],r50]

        def objective(p):
            # Average squared regional nuisance penalty, and unconstrained
            # shared/differential R50 penalties (= average per-domain penalty).
            loss=RIDGE*(.5*p[:2*k]@p[:2*k]+p[2*k:]@p[2*k:])
            gradient=RIDGE*np.r_[p[:2*k],2*p[2*k:]]
            for r,(m,w) in enumerate(zip(tr,ws)):
                h=m.X@m.features(params(p,r)).ravel()
                loss+=w@np.logaddexp(0,-h)
                g=(m.tX@(-w*expit(-h))).reshape(n,m.k)
                gradient[r*k:(r+1)*k]+=np.r_[(m.P.T@g[:,:-1]).ravel(),az@g[:,:-1]]
                if mode:
                    gradient[2*k:2*k+n]+=g[:,-1]
                if mode==2:
                    gradient[2*k+n:]+=(2*r-1)*g[:,-1]
            return loss,gradient
        params_opt=solve(objective,2*k+mode*n)
        for r,(m,w) in enumerate(zip(te,ws)):
            if m is None:
                continue
            pp=params(params_opt,r)
            h=m.X@m.features(pp).ravel()
            scores[test.region.to_numpy()==r,mode]=-np.logaddexp(0,-h)
            if audit:
                d=DATA[r]
                trix,teix=selected[r]
                xx=dense(d,ids,trix,az,sd)
                yy=dense(targets[r],ids,teix,az,sd)
                errors.append(float(np.max(np.abs(yy@pp-h))))
                if mode==2:
                    def reference(q):
                        hh=xx@q
                        return 2*w@np.logaddexp(0,-hh)+RIDGE*q@q, xx.T@(-2*w*expit(-hh))+2*RIDGE*q
                    q=solve(reference,k+n)
                    errors.append(float(np.max(np.abs(yy@q-h))))
    assert not errors or max(errors)<3e-4,errors
    return scores,max(errors,default=0.)


def one_fold(job):
    kind,key,index=job
    source=FULL
    # Provider IDs and block IDs are internal; outputs contain stable indices only.
    if kind=="provider_and_block":
        provider,block=key
        tr=match(source.loc[(source.provider!=provider)&(source.block!=block)])
        te=source.loc[(source.provider==provider)&(source.block==block)].copy()
    else:
        tr=match(source.loc[source[kind]!=key])
        te=source.loc[source[kind]==key].copy()
    if tr.empty:
        return None
    ids=largest_component(tr)
    if len(ids)<2:
        return None
    tr=tr[tr.a.isin(ids)&tr.b.isin(ids)]
    te=te[te.a.isin(ids)&te.b.isin(ids)]
    if te.empty:
        return None
    held_dimensions=("provider","block") if kind=="provider_and_block" else (kind,)
    assert all(set(tr[col]).isdisjoint(te[col]) for col in held_dimensions)
    scores,error=model_score(tr,te,ids,audit=(kind=="provider" and index==0))
    te[COLUMNS]=scores
    te["fold"]=index
    te["fixed"]=np.array_equal(ids,FULL_IDS)
    return te, {"fold":index,"train_n":len(tr),"test_n":len(te),"train_taxa":len(ids),
                "train_providers":int(tr.provider.nunique()),"train_blocks":int(tr.block.nunique()),
                "full_roster":bool(te.fixed.iloc[0]),"validation_max_logit_error":error}


def summarize(pred):
    rows=match(pred)
    if rows.empty:
        return {"status":"no provider-pair common to scored regions"}, []
    w=weight(rows)
    scores=rows[COLUMNS].to_numpy()
    gains=np.column_stack((scores[:,2]-scores[:,1],scores[:,1]-scores[:,0],scores[:,2]-scores[:,0]))
    rows[DELTAS]=gains
    by_region=rows.groupby("region",sort=True)
    rec={"n_by_region":[int(v) for v in by_region.size()], "n_providers":int(rows.provider.nunique()),
         "n_cells_matched":int(rows.cell.nunique()), "n_species_pairs":int(len(rows[["a","b"]].drop_duplicates())),
         "n_taxa":len(np.unique(rows[["a","b"]].to_numpy())), "n_physical_blocks":int(rows.block.nunique()),
         "n_blocks_by_region":by_region.block.nunique().astype(int).tolist(),
         "scores":dict(zip(COLUMNS,map(float,w@scores))),"gains":{}}
    # Independent calculation through literal aggregation, no row weights.
    by_group=rows.groupby(["provider","cell","region","block","group"])[DELTAS].mean()
    by_block=by_group.groupby(level=[0,1,2,3]).mean()
    by_cell_region=by_block.groupby(level=[0,1,2]).mean()
    by_source=by_cell_region.groupby(level=[0,1]).mean().groupby(level=0).mean()
    assert np.allclose(by_source.mean(),w@gains,atol=1e-13)
    for reg,z in by_region:
        rec["gains_region_"+str(reg)]=dict(zip(DELTAS,map(float,2*w[rows.region.to_numpy()==reg]@z[DELTAS].to_numpy())))
    rng=np.random.default_rng(2026112914)
    scores_per_provider=by_source.to_numpy()
    resamp=scores_per_provider[rng.integers(len(by_source),size=(9999,len(by_source)))].mean(axis=1)
    deleted=[]
    for block in np.unique(rows.block):
        keep=match(rows.loc[rows.block!=block])
        if len(keep): deleted.append(weight(keep)@keep[DELTAS].to_numpy())
    for j,col in enumerate(DELTAS):
        pp=scores_per_provider[:,j]
        rec["gains"][col]={"estimate":float(w@gains[:,j]),"positive_providers":int((pp>0).sum()),
                "provider_score_range":np.quantile(pp,[0,1]).tolist(),
                "conditional_provider_percentile95":np.quantile(resamp[:,j],[.025,.975]).tolist() if len(by_source)>=3 else None,
                "range_delete_test_block":np.quantile(np.asarray(deleted)[:,j],[0,1]).tolist() if deleted else None}
    return rec,by_source.reset_index(drop=True).assign(provider_index=np.arange(len(by_source))).to_dict("records")


def run():
    global DATA,AR,FULL,FULL_IDS
    a,b,roster,features=load_data()
    DATA=(a,b)
    AR=roster.AR.to_numpy()
    allrows=source_frame(a,b)
    output={"design_sha256":hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),"features":features,"settings":{}}
    source_scores=[]
    joint_only="--joint" in sys.argv
    if joint_only:
        output["joint_design_sha256"]=hashlib.sha256((HERE/"JOINT_DESIGN.md").read_bytes()).hexdigest()
    for year in (False,True):
        columns=["provider","a","b"]+(["year"] if year else [])
        allrows["cell"]=allrows.groupby(columns,sort=True).ngroup()
        FULL=match(allrows)
        FULL_IDS=largest_component(FULL)
        FULL=FULL[FULL.a.isin(FULL_IDS)&FULL.b.isin(FULL_IDS)].copy()
        label="provider_year_pair" if year else "provider_pair"
        details={"taxa":roster.iloc[FULL_IDS].species.tolist(),"n_by_region":FULL.groupby("region").size().tolist(),
                 "n_providers":int(FULL.provider.nunique()),"n_matched_cells":int(FULL.cell.nunique())}
        kinds=("provider_and_block",) if joint_only else ("provider","block")
        for kind in kinds:
            if joint_only:
                keys=sorted(set(FULL[["provider","block"]].itertuples(index=False,name=None)))
            else:
                keys=sorted(FULL[kind].unique())
            jobs=[(kind,k,i) for i,k in enumerate(keys)]
            with ProcessPoolExecutor(max_workers=3,mp_context=multiprocessing.get_context("fork")) as pool:
                results=[result for result in pool.map(one_fold,jobs,chunksize=2) if result is not None]
            if not results:
                details[kind]={"status":"no supported test fold"}; continue
            scored=pd.concat([r[0] for r in results]).sort_index()
            assert scored.index.is_unique
            part={"all_folds":len(jobs),"run_folds":len(results),"fold_support":[r[1] for r in results]}
            for mode,ro in [("fixed",scored[scored.fixed]),("fold_supported",scored)]:
                result, per_source=summarize(ro)
                part[mode]=result
                source_scores.extend([{**v,"match":label,"holdout":kind,"roster":mode} for v in per_source])
            details[kind]=part
            print(label,kind,[(m,part[m].get("gains",{}).get(DELTAS[0])) for m in ("fixed","fold_supported")], flush=True)
        output["settings"][label]=details
        outputs=("joint_results.json","joint_provider_scores.csv") if joint_only else ("results.json","provider_scores.csv")
        (HERE/outputs[0]).write_text(json.dumps(output,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
        pd.DataFrame(source_scores).to_csv(HERE/outputs[1],index=False)


if __name__=="__main__":
    run()
