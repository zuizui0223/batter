"""Macro water-context extension on frozen original source/block pairs."""
import hashlib,json,math,pathlib,runpy,sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
ROOT=pathlib.Path("prior/prospective/gedi_trait_macro_sdm")
OUT=pathlib.Path("prospective/macro_water_structure_context/results");OUT.mkdir(exist_ok=True)
REPORT=OUT/"report.json"
report={"status":"START","endpoint":"conditional recorded-species-label sorting, not occupancy or vertical activity"}
def save():
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("CONTEXT_STATUS",report["status"],flush=True)
def require(cond,msg):
    if not cond:raise RuntimeError(msg)
def main():
    save()
    # Exact legacy source setup, pair construction, masks and fold definitions.
    # Execute only the prefix before legacy fitting; refit B and S below and check
    # against pinned results, avoiding redundant legacy intermediate fits.
    p=ROOT/"gedi_strict_source_block_v1.py"
    source=p.read_text()
    marker="# Replay all ordinary folds, and extract relative species slopes per 0.1 raw predictor unit."
    require(source.count(marker)==1,"legacy script marker")
    g={"__file__":str(p),"__name__":"legacy_setup"}
    exec(compile(source.split(marker)[0],str(p),"exec"),g)
    ct,K=g["ct"],g["K"];mask=g["mask"];valid=g["valid"].to_numpy(bool)
    raw,ca,cb,A,D,trait=[g[k] for k in ["raw","ca","cb","A","D","trait"]]
    block,fold,sf,src=[g[k] for k in ["block","fold","sf","src"]]
    weights,obj=g["weights"],g["objective"]
    require((int(valid.sum()),int(mask.sum()),len(set(block[mask])),g["nsp"])==(1587,28284,48,14),"legacy support")
    prior=json.loads((ROOT/"GEDI_STRICT_SOURCE_BLOCK_RECEIPT_V1.json").read_text())
    ordinary=json.loads((ROOT/"GEDI_AUTHENTICATED_MEASURED_RECEIPT_V1.json").read_text())
    expected=g["expected"];taxa=g["taxa"]
    folds=[]
    for k in range(5):
        tr=mask&(fold!=k);te=mask&(fold==k)
        folds.append(("spatial",str(k+1),tr,te))
    omitted=[]
    for k in range(5):
        for h in range(5):
            label=f"block{k+1}_source{h+1}"
            if label not in expected:continue
            oldte=(fold==k)&(sf==h)
            require((int(oldte.sum()),len(np.unique(block[oldte])),len(np.unique(src[oldte])))==(expected[label]["comparisons"],expected[label]["blocks"],expected[label]["sources"]),"original split")
            te=mask&oldte;tr=mask&(fold!=k)&(sf!=h)
            sp={"fold":label,"train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"train_blocks":int(np.unique(block[tr]).size),"test_blocks":int(np.unique(block[te]).size),"test_providers":int(np.unique(src[te]).size),"test_taxa":len(taxa(te)),"train_taxa":len(taxa(tr))}
            if tr.sum()<300 or te.sum()<10 or sp["train_blocks"]<10 or sp["test_blocks"]<3 or not taxa(te)<=taxa(tr):
                omitted.append(sp);continue
            folds.append(("strict",label,tr,te))
    require(len(folds)==18 and omitted==prior["omitted"],"strict fold support")
    strict=np.logical_or.reduce([te for kind,_,_,te in folds if kind=="strict"])
    require((int(strict.sum()),len(set(block[strict])),len(set(src[strict])),len(taxa(strict)))==(20327,44,28,14),"strict support")
    pilot=pd.read_csv(g["SRC"],low_memory=False)
    cols=["worldcover_class_80_fraction","worldcover_class_90_fraction"]
    require(set(cols)<=set(pilot.columns),"water/wetland fields absent from pinned pilot")
    wc=pilot[K+cols].drop_duplicates()
    require(not wc.duplicated(K).any(),"nonunique landcover cells")
    wc=ct[K].merge(wc,on=K,how="left",validate="one_to_one")
    require(wc[K].equals(ct[K]),"cell order")
    w=wc[cols].to_numpy(float)
    require(np.isfinite(w[valid]).all() and ((w[valid]>=0)&(w[valid]<=1)).all() and (w[valid].sum(1)<=1.000001).all(),"invalid W")
    W=w.sum(1)
    v=pd.read_csv("gedi_grid/cell_gedi_profiles.csv.gz")
    bins=["pavd-0-5","pavd-5-10"]
    vv=ct[K].merge(v[K+bins],on=K,validate="one_to_one")
    low=vv[bins].to_numpy(float).mean(1)
    require(np.isfinite(low[valid]).all() and (low[valid]>=0).all(),"missing low PAVD")
    threshold={str(t):int((W[valid]>=t).sum()) for t in [.01,.05,.1]}
    wet=(W[ca]>=.01)|(W[cb]>=.01)
    wet_blocks=len(set(block[strict&wet]))
    report.update(status="SUPPORT_READY",support={"cells":int(valid.sum()),"nonzero_water":int((w[valid,0]>0).sum()),"nonzero_wetland":int((w[valid,1]>0).sum()),"nonzero_W":int((W[valid]>0).sum()),"W_thresholds":threshold,"W_range":[float(W[valid].min()),float(W[valid].max())],"strict_wet_blocks":wet_blocks,"strict_wet_pairs":int((strict&wet).sum()),"strict_comparisons":int(strict.sum())})
    save()
    print("CONTEXT_SUPPORT="+json.dumps(report["support"]),flush=True)
    names=["neutral","B","S","W0","SW","I","control"]
    scores={k:np.full((len(mask),len(names)),np.nan) for k in ["spatial","strict"]}
    splitrows=[];train_variable=0
    for kind,label,tr,te in folds:
        require(not np.any(tr&te) and not(set(block[tr])&set(block[te])),"block leak")
        if kind=="strict":require(not(set(src[tr])&set(src[te])),"provider leak")
        used=np.unique(np.r_[ca[tr],cb[tr]])
        def stand(x):
            x=np.asarray(x,float)
            mu=x[used].mean(0);sd=x[used].std(0)
            zero=sd<=1e-12
            z=(x-mu)/np.where(zero,1,sd)
            if x.ndim==1:return np.where(zero,0,z)
            z[:,zero]=0
            return z
        def delta(x):return x[ca]-x[cb]
        z=stand(raw);b=delta(z)[:,:-2]
        Y=np.column_stack([(D[:,:,None]*b[:,None,:]).reshape(len(b),-1),trait[:,None]*b])
        rs=A*delta(z[:,-2])[:,None];ps=A*delta(z[:,-1])[:,None]
        wz=stand(W);ws=A*delta(wz)[:,None]
        if kind=="strict" and np.std(W[used])>1e-12:train_variable+=1
        ir=A*delta(stand(wz*z[:,-2]))[:,None]
        ip=A*delta(stand(wz*z[:,-1]))[:,None]
        c1=A*delta(stand(W**2))[:,None];c2=A*delta(stand(low))[:,None]
        S=np.column_stack([Y,rs,ps]);SW=np.column_stack([S,ws])
        models=[Y,S,np.column_stack([Y,ws]),SW,np.column_stack([SW,ir,ip]),np.column_stack([SW,c1,c2])]
        require(models[-1].shape==models[-2].shape,"matched flexibility")
        q=[np.full(int(te.sum()),-math.log(2))]
        for name,X in zip(names[1:],models):
            xt=np.ascontiguousarray(X[tr]);xe=np.ascontiguousarray(X[te])
            require(np.isfinite(xt).all() and np.isfinite(xe).all(),"nonfinite design")
            fit=minimize(obj,np.zeros(xt.shape[1]),args=(xt,weights(tr)),jac=True,method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
            if not fit.success:raise RuntimeError(f"optimizer {kind} {label} {name}: {fit.message}")
            q.append(-np.logaddexp(0,-xe@fit.x))
        zq=np.column_stack(q)
        require(not np.isfinite(scores[kind][te]).any(),"duplicate predictions")
        scores[kind][te]=zq
        splitrows.append({"kind":kind,"fold":label,"train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"scores":dict(zip(names,map(float,weights(te)@zq)))})
        if kind=="spatial":
            check=ordinary["fold_scores"][int(label)-1]
            for new,old in [("B","TLG"),("S","TLG+R50+PAVD")]:
                require(abs(splitrows[-1]["scores"][new]-check[old])<1e-7,"legacy spatial score")
        print("CONTEXT_FOLD",kind,label,flush=True)
    comparisons=[("W0","B"),("SW","S"),("I","SW"),("I","S"),("I","control"),("control","SW")]
    for kind,usable in [("spatial",mask),("strict",strict)]:
        X=scores[kind]
        require(np.array_equal(np.isfinite(X).all(1),usable),"matched scoring coverage")
        wt=weights(usable);bw=np.bincount(block[usable],weights=wt,minlength=len(g["blocks"]))
        bb=np.flatnonzero(bw>0)
        bs=np.column_stack([np.bincount(block[usable],weights=wt*X[usable,j],minlength=len(bw))[bb]/bw[bb] for j in range(len(names))])
        require(np.allclose(bs.mean(0),wt@X[usable]),"block weight")
        value=dict(zip(names,map(float,bs.mean(0))))
        prior_scores=ordinary["scores"] if kind=="spatial" else prior["strict"]["scores"]
        for new,old in [("B","TLG"),("S","TLG+R50+PAVD")]:require(abs(value[new]-prior_scores[old])<1e-7,"legacy aggregate mismatch")
        boot=np.random.default_rng(20261207).integers(0,len(bb),(10000,len(bb)))
        con={}
        for new,old in comparisons:
            x=bs[:,names.index(new)]-bs[:,names.index(old)]
            omit=(x.sum()-x)/(len(x)-1)
            spl=[a["scores"][new]-a["scores"][old] for a in splitrows if a["kind"]==kind]
            con[new+"-"+old]={"gain":float(x.mean()),"positive_blocks":int((x>0).sum()),"positive_splits":int(sum(x>0 for x in spl)),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"delete_one_range":[float(omit.min()),float(omit.max())],"block_gains":x.tolist()}
        report[kind]={"scores":value,"contrasts":con,"blocks":len(bb),"comparisons":int(usable.sum()),"splits":[a for a in splitrows if a["kind"]==kind]}
    report["support"]["strict_variable_training_splits"]=train_variable
    support=threshold["0.01"]>=20 and wet_blocks>=10 and train_variable>=10
    def gate(k):
        q=report["strict"]["contrasts"][k]
        return q["gain"]>0 and q["positive_blocks"]>=27 and q["positive_splits"]>=10 and q["interval"][0]>0 and q["delete_one_range"][0]>0 and report["spatial"]["contrasts"][k]["gain"]>0
    report.update(status="COMPLETE",legacy_replay=True,gates={"support":support,"I_minus_SW":gate("I-SW"),"I_minus_control":gate("I-control")})
    report["promotion"]=all(report["gates"].values())
    save()
    print("CONTEXT_RESULT="+json.dumps({k:report[k] for k in ["support","gates","promotion"]}),flush=True)
    for kind in ["spatial","strict"]:
        print("CONTEXT_SCORES",kind,json.dumps(report[kind]["scores"]),flush=True)
        for name,q in report[kind]["contrasts"].items():print("CONTEXT_CONTRAST",kind,name,json.dumps({k:v for k,v in q.items() if k!="block_gains"}),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        report.update(status="STOP",error=type(e).__name__+": "+str(e));save();raise
