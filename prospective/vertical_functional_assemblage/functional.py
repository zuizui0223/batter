#!/usr/bin/env python3
"""Measured-trait layer functional contrasts from forest-held, cold-start allocations."""
import argparse,json,hashlib,math
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
REG=json.loads((HERE/"sources.json").read_text())
MODELS=["N","M","P","W0","W"]
AXES=["log_mass","log_AR","log_WL"]
def need(x,m):
    if not x:raise ValueError(m)
def source(k,r):
    p=ROOT/REG["paths"][k];b=p.read_bytes()
    h=hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
    need(h==REG["blobs"][k],"source blob "+k)
    r[k]={"git_blob":h,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
    return p
def prep(r):
    sr={};r["sources"]=sr
    f=pd.read_csv(source("field",sr));t=pd.read_csv(source("traits",sr));a=np.load(source("tree",sr),allow_pickle=False)
    need(not f.duplicated(["forest","method","species"]).any() and not t.species.duplicated().any(),"unique keys")
    need(f[["low","high"]].ge(0).all().all() and f.effort_ratio.gt(0).all(),"counts/effort")
    ages=a["ages_ma"];names=a["names"].astype(str)
    need(ages.ndim==3 and ages.shape[0]==20 and ages.shape[1:]==(len(names),len(names)) and len(set(names))==len(names),"tree dimensions")
    crown=ages.max(axis=(1,2))[:,None,None]
    bm=(1-ages/crown).mean(0);K=.5*bm+.5*np.eye(len(names))
    need(np.max(abs(K-K.T))<1e-10 and np.max(abs(np.diag(K)-1))<1e-10 and np.linalg.eigvalsh(K).min()>0,"BM blend")
    t=t[["species","analysis_mass_g","AR","WL_N_m2"]].copy()
    for k,c in zip(AXES,["analysis_mass_g","AR","WL_N_m2"]):t[k]=np.log(pd.to_numeric(t[c],errors="coerce").where(lambda x:x>0))
    t["tip"]=t.species.map(dict(zip(names,range(len(names)))))
    d=f.merge(t,on="species",how="left",validate="many_to_one")
    need((d.low+d.high>=5).sum()==217,"archived field count")
    r["source_rows"]=len(d);r["tree_tips"]=len(names);r["tree_min_eigenvalue"]=float(np.linalg.eigvalsh(K).min())
    return d,K
def weights(f):
    w=1/f.groupby("forest").forest.transform("size").to_numpy(float);return w*len(f)/w.sum()
def fit(tr,te,K,model):
    if model=="N":return np.full(len(te),.5),0.
    cols=AXES if model in ["W0","W"] else AXES[:1]
    x=tr[cols].to_numpy();mu=x.mean(0);sd=x.std(0);sd[sd<1e-8]=1
    phy=model in ["P","W"];tips=np.sort(tr.tip.astype(int).unique())
    L=np.linalg.cholesky(K[np.ix_(tips,tips)])
    def design(f):
        a=np.column_stack([np.ones(len(f)),np.clip((f[cols].to_numpy()-mu)/sd,-4,4)])
        if phy:a=np.column_stack([a,np.linalg.solve(L,K[np.ix_(f.tip.astype(int).to_numpy(),tips)].T).T])
        return a
    X=design(tr);y=(tr.high/(tr.low+tr.high)).to_numpy();off=np.log(tr.effort_ratio.to_numpy());w=weights(tr)
    def fun(b):
        e=X@b+off;p=b.copy();p[0]=0
        return float(w@(np.logaddexp(0,e)-y*e)+.5*(p@p)),X.T@(w*(expit(e)-y))+p
    opt=minimize(fun,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-8,"maxiter":1500})
    err=float(np.max(abs(fun(opt.x)[1])))
    need(opt.success and err<1e-3,"fit convergence")
    return expit(design(te)@opt.x),err
def composition(q,Z):
    q=np.asarray(q);u=q/q.sum();l=(1-q)/(1-q).sum()
    a=u@Z;b=l@Z
    Q=np.array([2*np.sum(w[:,None]*(Z-m)**2)/Z.shape[1] for w,m in [(u,a),(l,b)]])
    # exact pairwise Rao verification
    D=((Z[:,None,:]-Z[None,:,:])**2).mean(2)
    need(np.max(abs(Q-[u@D@u,l@D@l]))<1e-10,"Rao identity")
    return u,l,a-b,Q
def metrics(q,obs,Z,te):
    u,l,c,Q=composition(q,Z);uo,lo,co,Qo=composition(obs,Z)
    q0=np.clip(q,1e-12,1-1e-12);eta=np.log(q0/(1-q0))+np.log(te.effort_ratio.to_numpy())
    y=(te.high/(te.low+te.high)).to_numpy()
    return {"cwm_mse":float(np.mean((c-co)**2)),"rao_mse":float(np.mean((Q-Qo)**2)),"rao_contrast_mse":float((np.diff(Q)[0]-np.diff(Qo)[0])**2),"composition_tv":float((abs(u-uo).sum()+abs(l-lo).sum())/4),"q_mae":float(np.mean(abs(q-obs))),"recorded_nll":float(np.mean(np.logaddexp(0,eta)-y*eta)),"predicted_cwm_contrast":c.tolist(),"observed_cwm_contrast":co.tolist(),"predicted_rao":Q.tolist(),"observed_rao":Qo.tolist()}
def evaluate(d,K,cut):
    a=d[(d.low+d.high>=cut)&d[AXES+["tip"]].notna().all(axis=1)].copy()
    a=a[np.isfinite(a[AXES]).all(axis=1)]
    result={};pred=[]
    for method,g0 in a.groupby("method"):
        n0=g0.groupby("forest").size();g=g0[g0.forest.isin(n0[n0>=4].index)].copy();result[method]={"roster":g.groupby("forest").size().to_dict(),"taxa":g.species.nunique(),"settings":{}}
        for split in ["forest","cold"]:
            rows=[];stops=[]
            for f,te in g.groupby("forest"):
                tr=g[g.forest!=f].copy()
                if split=="cold":tr=tr[~tr.species.isin(te.species)]
                if tr.forest.nunique()<3 or tr.species.nunique()<8:stops.append({"forest":f,"reason":"support","train_forests":tr.forest.nunique(),"train_species":tr.species.nunique()});continue
                need(not (tr.forest==f).any() and (split!="cold" or not set(tr.species)&set(te.species)),"leak")
                z=tr[AXES].to_numpy();mu=z.mean(0);sd=z.std(0);sd[sd<1e-8]=1;Z=(te[AXES].to_numpy()-mu)/sd
                obs=expit(np.log((te.high+.5)/(te.low+.5))-np.log(te.effort_ratio)).to_numpy() if hasattr(expit(np.log((te.high+.5)/(te.low+.5))-np.log(te.effort_ratio)),"to_numpy") else np.asarray(expit(np.log((te.high+.5)/(te.low+.5))-np.log(te.effort_ratio)))
                scores={};qq={};grad={}
                try:
                    for m in MODELS:
                        q,err=fit(tr,te,K,m);scores[m]=metrics(q,obs,Z,te);qq[m]=q;grad[m]=err
                except ValueError as e:stops.append({"forest":f,"reason":str(e)});continue
                rows.append({"forest":f,"held_species":len(te),"train_forests":tr.forest.nunique(),"train_species":tr.species.nunique(),"max_gradient":max(grad.values()),"scores":scores})
                for j,(_,r) in enumerate(te.iterrows()):pred.append({"cutoff":cut,"method":method,"split":split,"forest":f,"species":r.species,"observed":float(obs[j]),**{m:float(q[j]) for m,q in qq.items()}})
            out={"target_forests":len(n0[n0>=4]),"scored_forests":len(rows),"stops":stops,"folds":rows,"gate":False}
            if rows:
                metrics0=["cwm_mse","rao_mse","rao_contrast_mse","composition_tv","q_mae","recorded_nll"]
                rng=np.random.default_rng(20261204);boot=rng.integers(len(rows),size=(1999,len(rows)))
                stats={}
                for k in metrics0:
                    x=np.array([[r["scores"][m][k] for m in MODELS] for r in rows]);gs={}
                    for A,B in [("N","W"),("P","W"),("W0","W"),("N","P"),("M","P")]:
                        v=x[:,MODELS.index(A)]-x[:,MODELS.index(B)]
                        gs[A+"_minus_"+B]={"gain":float(v.mean()),"interval":np.quantile(v[boot].mean(1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"forests":len(v)}
                    stats[k]={"loss":dict(zip(MODELS,x.mean(0).tolist())),"gains":gs}
                def pos(c):return c["gain"]>0 and c["interval"][0]>0 and c["positive"]>=math.ceil(.8*len(rows))
                out["scores"]=stats;out["gate"]=bool(len(rows)>=5 and not stops and pos(stats["cwm_mse"]["gains"]["N_minus_W"]) and pos(stats["cwm_mse"]["gains"]["P_minus_W"]) and stats["rao_contrast_mse"]["gains"]["N_minus_W"]["gain"]>0)
            result[method]["settings"][split]=out
    return result,pred
def selftest():
    z=np.array([[-1.,0.,1.],[0.,1.,0.],[1.,-1.,0.]])
    u,l,c,Q=composition(np.full(3,.5),z);need(np.max(abs(c))<1e-12 and Q[0]==Q[1],"uniform null")
    q=np.array([.1,.4,.8]);_,_,a,b=composition(q,z);_,_,c,d=composition(1-q,z)
    need(np.max(abs(a+c))<1e-12 and np.max(abs(b-d[::-1]))<1e-12,"layer reversal")
    return {"rao_identity":True,"uniform_null":True,"layer_reversal":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START","estimand":"equal-species conditional detected-layer functional contrasts"}
    try:
        r["synthetic"]=selftest();d,K=prep(r);r["settings"]={};rows=[]
        for cut in [5,10]:
            z,p=evaluate(d,K,cut);r["settings"][str(cut)]=z;rows+=p
        pd.DataFrame(rows).to_csv(a.out/"held_predictions.csv",index=False,float_format="%.12g")
        r["status"]="FUNCTIONAL_PREDICTION_COMPLETE"
    except Exception as e:r.update(status="QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n")
    print("M1_FUNCTIONAL_RESULT "+payload,flush=True)
if __name__=="__main__":main()
