"""Post hoc 1-25/1-10 support and nonidentical-coarse-cell diagnostics.

Original six-grain scores were known before this extra analysis. Never promote
these sensitivity calculations to preregistered ecological inference.
"""
import json
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scale_context import run as core

OUT=Path("scale_context_posthoc.json")
ORIGINAL={"B":-0.6489528286450801,"R1":-0.6455313488634792,
    "R2":-0.6448601736424993,"R5":-0.6488237040840173,
    "R10":-0.6506181272401386,"R25":-0.6494269661453529,
    "R50":-0.6492251443538751}

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("SCALE_POSTHOC_STAGE="+o["status"],flush=True)

def all_primary_scores(model,arrays,pair):
    levels=core.GRAINS
    names=["B"]+[f"R{g}" for g in levels]
    base=np.column_stack((model.raw[:,:-2],*[arrays[g][1] for g in levels if g>1]))
    scores=np.full((len(model.ca),len(names)),np.nan)
    for k in range(5):
        tr=pair&(model.spacefold!=k);te=pair&(model.spacefold==k)
        w=model.weights(("mask",None,tr))
        X=core.design(model,base,tr,te)
        v,_=core.fit_predict(X,tr,te,w);scores[te,0]=v
        for i,g in enumerate(levels,1):
            X=core.design(model,base,tr,te,arrays[g][0])
            v,_=core.fit_predict(X,tr,te,w);scores[te,i]=v
    assert np.isfinite(scores[pair]).all()
    w=model.weights(("mask",None,pair))
    got=w[pair]@scores[pair]
    drift={n:float(abs(got[i]-ORIGINAL[n])) for i,n in enumerate(names)}
    assert max(drift.values())<1e-10,drift
    return names,scores,drift

def conditional(model,pair,g,arrays,names,scores):
    same=np.all(arrays[g][2][model.ca]==arrays[g][2][model.cb],axis=1)
    q=pair&~same
    w=model.weights(("mask",None,q))
    ids=np.unique(model.block[q])
    bw=np.bincount(model.block[q],weights=w[q],minlength=model.block.max()+1)
    block=np.array([(w[q&(model.block==b)]/bw[b])@scores[q&(model.block==b)] for b in ids])
    folds={}
    for k in range(5):
        te=q&(model.spacefold==k)
        if not te.any():folds[str(k)]=None;continue
        wt=model.weights(("mask",None,te))
        folds[str(k)]={n:float(wt[te]@scores[te,names.index(n)]) for n in ("B","R1",f"R{g}")}
    rng=np.random.default_rng(20261202+g)
    draws=rng.integers(0,len(ids),size=(9999,len(ids)))
    def contrast(a,b):
        d=block[:,names.index(a)]-block[:,names.index(b)]
        omissions=(d.sum()-d)/(len(ids)-1)
        return dict(gain=float(d.mean()),positive_blocks=int((d>0).sum()),
            omit_one_range=[float(omissions.min()),float(omissions.max())],
            conditional_bootstrap95=np.quantile(d[draws].mean(1),[.025,.975]).tolist())
    return dict(pairs=int(q.sum()),retained_percent=100*float(q.sum()/pair.sum()),
        outer_blocks=len(ids),sources=int(len(set(model.provider[q]))),
        fold_blocks={str(k):int(len(set(model.block[q&(model.spacefold==k)]))) for k in range(5)},
        comparisons={"R1_minus_Rg":contrast("R1",f"R{g}"),
                     "Rg_minus_B":contrast(f"R{g}","B"),
                     "R1_minus_B":contrast("R1","B")},
        fold_absolute_scores=folds,
        support_adequate=bool(len(ids)>=20 and
                all(len(set(model.block[q&(model.spacefold==k)]))>=4 for k in range(5))))

def main():
    out={"status":"START", "post_hoc":True,
         "original_run":46821074090,
         "original_artifact_sha256":"037062835225029201209b9992318df80fc6aaffa80d10eeaf56cc38aa170d9e"}
    save(out)
    m=core.EuropeanModel()
    coords=core.fixed_cells(m)
    native=core.fetch_gvsm(coords,out)
    arrays=core.integrate(coords,native,out)
    out["native_1km_replay_error"]=float(np.max(np.abs(arrays[1][0]-m.raw[:,-2])))
    assert out["native_1km_replay_error"]<1e-5
    pair,info=core.support(m,coords,list(core.GRAINS),arrays)
    assert pair.sum()==6970 and info["outer_blocks"]==39 and info["species"]==14
    out["primary_support"]=info
    out["status"]="ORIGINAL_PREDICTION_REPLAY";save(out)
    names,scores,drift=all_primary_scores(m,arrays,pair)
    out["primary_score_replay_error"]=drift
    out["status"]="DISTINCT_CONTEXT_DIAGNOSTIC";save(out)
    out["distinct_cell"]={}
    for g in core.GRAINS[1:]:
        out["distinct_cell"][str(g)]=conditional(m,pair,g,arrays,names,scores)
        print("SCALE_POSTHOC_DISTINCT",g,out["distinct_cell"][str(g)]["pairs"],flush=True)
    out["status"]="SAMPLE_SUPPORT_SENSITIVITY";save(out)
    out["ladder_scores"]={}
    for levels in ([1,2,5,10,25],[1,2,5,10]):
        name="_".join(map(str,levels))
        selected,sp=core.support(m,coords,levels,arrays)
        if not sp["admitted"]:
            out["ladder_scores"][name]={"status":"support_stop","support":sp}
        else:
            result=core.score(m,arrays,selected,levels,{})
            out["ladder_scores"][name]={"status":"complete","support":sp,
                "absolute_scores":result["absolute_log_scores"],
                "comparisons":result["primary_comparisons"],
                "fit_diagnostics":result["fold_fit_diagnostics"]}
        save(out)
    out["status"]="COMPLETE";save(out)
    report={"status":out["status"],"post_hoc":True,
        "native_1km_replay_error":out["native_1km_replay_error"],
        "primary_score_replay_error_max":max(drift.values()),
        "distinct_cell":{k:{"pairs":v["pairs"],"blocks":v["outer_blocks"],"support_adequate":v["support_adequate"],
                            "contrasts":v["comparisons"]} for k,v in out["distinct_cell"].items()},
        "ladders":{k:{"status":z["status"],"pairs":z["support"]["comparisons"],
                         "blocks":z["support"]["outer_blocks"],
                         "scores":z.get("absolute_scores"),
                         "gains":{c:{"gain":e["gain_nats_per_pair"],
                                     "positive_blocks":e["positive_blocks"],
                                     "positive_folds":e["positive_folds"],
                                     "CI":e["conditional_block_bootstrap95"]}
                                  for c,e in z.get("comparisons",{}).items()}
                     } for k,z in out["ladder_scores"].items()}}
    print("SCALE_POSTHOC_FINAL="+json.dumps(report,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
