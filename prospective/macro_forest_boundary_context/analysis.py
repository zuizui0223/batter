"""Matched macro landscape boundary test; see frozen PROTOCOL.md."""
import json,math,pathlib
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from extract import setup,CLASSES,OPEN,WET
ROOT=pathlib.Path("prior/prospective/gedi_trait_macro_sdm")
OUT=pathlib.Path("prospective/macro_forest_boundary_context/results")
REPORT=OUT/"model_report.json"
report={"status":"START","endpoint":"conditional recorded label sorting, not occupancy or height"}
def save():
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("EDGE_MODEL_STATUS",report["status"],flush=True)
def require(c,m):
    if not c:raise RuntimeError(m)
def main():
    save();g=setup()
    ct,K=g["ct"],g["K"];valid=g["valid"].to_numpy(bool);mask0=g["mask"]
    raw,ca,cb,A,D,trait=[g[k] for k in ["raw","ca","cb","A","D","trait"]]
    block,fold,sf,src=[g[k] for k in ["block","fold","sf","src"]]
    weights,obj,taxa=g["weights"],g["objective"],g["taxa"]
    prior=json.loads((ROOT/"GEDI_STRICT_SOURCE_BLOCK_RECEIPT_V1.json").read_text())
    ordinary=json.loads((ROOT/"GEDI_AUTHENTICATED_MEASURED_RECEIPT_V1.json").read_text())
    expected=g["expected"];folds0=[];omitted=[]
    for k in range(5):folds0.append(("spatial",str(k+1),mask0&(fold!=k),mask0&(fold==k)))
    for k in range(5):
        for h in range(5):
            label=f"block{k+1}_source{h+1}"
            if label not in expected:continue
            oldte=(fold==k)&(sf==h)
            require((int(oldte.sum()),len(np.unique(block[oldte])),len(np.unique(src[oldte])))==(expected[label]["comparisons"],expected[label]["blocks"],expected[label]["sources"]),"original split")
            te=mask0&oldte;tr=mask0&(fold!=k)&(sf!=h)
            sp={"fold":label,"train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"train_blocks":int(np.unique(block[tr]).size),"test_blocks":int(np.unique(block[te]).size),"test_providers":int(np.unique(src[te]).size),"test_taxa":len(taxa(te)),"train_taxa":len(taxa(tr))}
            if tr.sum()<300 or te.sum()<10 or sp["train_blocks"]<10 or sp["test_blocks"]<3 or not taxa(te)<=taxa(tr):
                omitted.append(sp);continue
            folds0.append(("strict",label,tr,te))
    require(len(folds0)==18 and omitted==prior["omitted"],"legacy split gate")
    strict0=np.logical_or.reduce([te for kind,_,_,te in folds0 if kind=="strict"])
    require((int(strict0.sum()),len(set(block[strict0])),len(set(src[strict0])))==(20327,44,28),"legacy strict support")
    edge=pd.read_csv(OUT/"edge_cells.csv");require(len(edge)==1587 and edge.cell_index.is_unique,"source row identity")
    edge=ct[["cell_index"]].merge(edge,on="cell_index",how="left",validate="one_to_one")
    eligible=edge.support.eq(True).to_numpy()&valid
    mask=mask0&eligible[ca]&eligible[cb]
    E=edge.reindex(columns=["wet_edge","open_edge"]).to_numpy(float)
    require(np.isfinite(E[eligible]).all() and (E[eligible]>=0).all(),"edge values")
    folds=[]
    for kind,label,tr0,te0 in folds0:
        tr=tr0&mask;te=te0&mask
        if tr.sum()<300 or te.sum()<10 or len(set(block[tr]))<10 or len(set(block[te]))<3 or not taxa(te)<=taxa(tr):continue
        folds.append((kind,label,tr,te))
    spatial=np.logical_or.reduce([te for kind,_,_,te in folds if kind=="spatial"]) if any(x[0]=="spatial" for x in folds) else np.zeros_like(mask)
    strict=np.logical_or.reduce([te for kind,_,_,te in folds if kind=="strict"]) if any(x[0]=="strict" for x in folds) else np.zeros_like(mask)
    wet=(E[ca,0]>0)|(E[cb,0]>0)
    support={"cells":int(eligible.sum()),"spatial_pairs":int(spatial.sum()),"strict_pairs":int(strict.sum()),"strict_blocks":len(set(block[strict])),"strict_taxa":len(taxa(strict)),"strict_splits":sum(x[0]=="strict" for x in folds),"spatial_splits":sum(x[0]=="spatial" for x in folds),"wet_edge_cells":int((eligible&(E[:,0]>0)).sum()),"wet_edge_strict_blocks":len(set(block[strict&wet]))}
    report["support"]=support
    ok=support["cells"]>=math.ceil(.9*1587) and support["spatial_pairs"]>=math.ceil(.9*28284) and support["strict_pairs"]>=math.ceil(.9*20327) and support["strict_blocks"]>=40 and support["strict_taxa"]==14 and support["strict_splits"]>=12 and support["spatial_splits"]==5 and support["wet_edge_cells"]>=20 and support["wet_edge_strict_blocks"]>=10
    report.update(status="SUPPORT_READY" if ok else "STOP_INSUFFICIENT_GEOMETRY_SUPPORT")
    save();print("EDGE_MODEL_SUPPORT",json.dumps(support),flush=True)
    if not ok:return
    pilot=pd.read_csv(g["SRC"],low_memory=False)
    cols=[f"worldcover_class_{v}_fraction" for v in CLASSES]
    wc=pilot[K+cols].drop_duplicates();require(not wc.duplicated(K).any(),"landcover identity")
    wc=ct[K].merge(wc,on=K,how="left",validate="one_to_one")
    area=np.column_stack([wc[[f"worldcover_class_{v}_fraction" for v in cl]].sum(1,min_count=len(cl)) for cl in [WET,OPEN]])
    require(np.isfinite(area[eligible]).all(),"area support")
    full=bool(np.array_equal(spatial,mask0) and np.array_equal(strict,strict0))
    names=["neutral","B","S","A","E","C","I"]
    scores={kind:np.full((len(mask),len(names)),np.nan) for kind in ["spatial","strict"]};splits=[]
    for kind,label,tr,te in folds:
        require(not(set(block[tr])&set(block[te])),"block leakage")
        if kind=="strict":require(not(set(src[tr])&set(src[te])),"source leakage")
        used=np.unique(np.r_[ca[tr],cb[tr]])
        def stand(x):
            x=np.asarray(x,float);mu=x[used].mean(0);sd=x[used].std(0);zero=sd<=1e-12
            z=(x-mu)/np.where(zero,1,sd)
            return np.where(zero,0,z)
        def delta(x):return x[ca]-x[cb]
        z=stand(raw);b=delta(z)[:,:-2]
        B=np.column_stack([(D[:,:,None]*b[:,None,:]).reshape(len(b),-1),trait[:,None]*b])
        def additions(x):
            zz=delta(stand(x))
            if zz.ndim==1:zz=zz[:,None]
            return np.column_stack([A*zz[:,i,None] for i in range(zz.shape[1])])
        S=np.column_stack([B,additions(raw[:,-2:])])
        AA=np.column_stack([S,additions(area)])
        EE=np.column_stack([AA,additions(E)])
        C=np.column_stack([AA,additions(area**2)])
        II=np.column_stack([EE,additions(stand(E)*z[:,-1,None])])
        require(EE.shape==C.shape,"matched complexity")
        q=[np.full(int(te.sum()),-math.log(2))]
        for name,X in zip(names[1:],[B,S,AA,EE,C,II]):
            xt=np.ascontiguousarray(X[tr]);xe=np.ascontiguousarray(X[te]);require(np.isfinite(xt).all() and np.isfinite(xe).all(),"finite design")
            fit=minimize(obj,np.zeros(xt.shape[1]),args=(xt,weights(tr)),jac=True,method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
            if not fit.success:raise RuntimeError("optimizer "+kind+" "+label+" "+name)
            q.append(-np.logaddexp(0,-xe@fit.x))
        q=np.column_stack(q);require(not np.isfinite(scores[kind][te]).any(),"duplicate predictions")
        scores[kind][te]=q
        splits.append({"kind":kind,"fold":label,"train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"scores":dict(zip(names,map(float,weights(te)@q)))})
        if full and kind=="spatial":
            old=ordinary["fold_scores"][int(label)-1]
            for n,o in [("B","TLG"),("S","TLG+R50+PAVD")]:require(abs(splits[-1]["scores"][n]-old[o])<1e-7,"legacy fold")
        print("EDGE_MODEL_FOLD",kind,label,flush=True)
    for kind,usable in [("spatial",spatial),("strict",strict)]:
        X=scores[kind];require(np.array_equal(np.isfinite(X).all(1),usable),"score coverage")
        wt=weights(usable);bw=np.bincount(block[usable],weights=wt,minlength=len(g["blocks"]));bb=np.flatnonzero(bw>0)
        bs=np.column_stack([np.bincount(block[usable],weights=wt*X[usable,j],minlength=len(bw))[bb]/bw[bb] for j in range(len(names))])
        require(np.allclose(bs.mean(0),wt@X[usable]),"block weight")
        value=dict(zip(names,map(float,bs.mean(0))))
        if full:
            old=ordinary["scores"] if kind=="spatial" else prior["strict"]["scores"]
            for n,o in [("B","TLG"),("S","TLG+R50+PAVD")]:require(abs(value[n]-old[o])<1e-7,"legacy aggregate")
        boot=np.random.default_rng(20261207).integers(0,len(bb),(10000,len(bb)))
        con={}
        for n,o in [("A","S"),("E","A"),("E","C"),("E","S"),("I","E"),("C","A")]:
            v=bs[:,names.index(n)]-bs[:,names.index(o)];delete=(v.sum()-v)/(len(v)-1)
            sfold=[x["scores"][n]-x["scores"][o] for x in splits if x["kind"]==kind]
            con[n+"-"+o]={"gain":float(v.mean()),"positive_blocks":int((v>0).sum()),"positive_splits":int(sum(x>0 for x in sfold)),"interval":np.quantile(v[boot].mean(1),[.025,.975]).tolist(),"delete_one_range":[float(delete.min()),float(delete.max())],"block_gains":v.tolist()}
        report[kind]={"scores":value,"contrasts":con,"blocks":len(bb),"comparisons":int(usable.sum()),"splits":[x for x in splits if x["kind"]==kind]}
    def gate(k):
        q=report["strict"]["contrasts"][k]
        return q["gain"]>0 and q["positive_blocks"]>=math.ceil(.6*support["strict_blocks"]) and q["positive_splits"]>=math.ceil(.8*support["strict_splits"]) and q["interval"][0]>0 and q["delete_one_range"][0]>0 and report["spatial"]["contrasts"][k]["gain"]>0
    report.update(status="COMPLETE",full_legacy_support=full,gates={"E_minus_A":gate("E-A"),"E_minus_C":gate("E-C")})
    report["promotion"]=all(report["gates"].values());save()
    for kind in ["spatial","strict"]:
        print("EDGE_MODEL_SCORES",kind,json.dumps(report[kind]["scores"]),flush=True)
        for k,v in report[kind]["contrasts"].items():print("EDGE_MODEL_CONTRAST",kind,k,json.dumps({a:b for a,b in v.items() if a!="block_gains"}),flush=True)
    print("EDGE_MODEL_DECISION",json.dumps({"gates":report["gates"],"promotion":report["promotion"]}),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        report.update(status="STOP",error=type(e).__name__+": "+str(e));save();raise
