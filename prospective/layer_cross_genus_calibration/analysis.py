"""Cross-genus calibration of stored held forest forecasts; no refits."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from scipy.special import logit,expit,xlogy,xlog1py
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
KEY=["holdout","forest","condition","species"]
MODELS=["phylogeny","joint","joint_context"]
def ce(y,p):
    p=np.clip(p,1e-12,1-1e-12)
    return -xlogy(y,p)-xlog1py(1-y,-p)
def weights(x):
    w=1/x.groupby("species").species.transform("size").to_numpy()/x.species.nunique()
    assert np.isclose(w.sum(),1)
    return w
def main(path):
    out=HERE/"results";out.mkdir(exist_ok=True)
    raw=pd.read_csv(path).query("roster=='joint11' and model in @MODELS").copy()
    assert not raw.duplicated(KEY+["model"]).any()
    d=raw[raw.model=="phylogeny"][KEY+["high","low","records"]].set_index(KEY).join(raw.pivot(index=KEY,columns="model",values="p")).reset_index()
    assert len(d)==len(raw)//3 and d[MODELS].notna().all().all()
    d["genus"]=d.species.str.split("_").str[0];d["obs"]=d.high/d.records
    rows=[];coverage=[]
    for (hold,forest),g in d.groupby(["holdout","forest"]):
        for genus,t in g.groupby("genus"):
            a=g[g.genus!=genus]
            eligible=a.species.nunique()>=2 and a.genus.nunique()>=2
            coverage.append(dict(holdout=hold,forest=forest,genus=genus,target_rows=len(t),target_species=t.species.nunique(),anchor_species=a.species.nunique(),anchor_genera=a.genus.nunique(),eligible=eligible))
            if not eligible:continue
            assert not set(a.species)&set(t.species)
            w=weights(a)
            for model in MODELS:
                e=logit(np.clip(a[model].to_numpy(),1e-12,1-1e-12))
                y=a.obs.to_numpy()
                z=logit(np.clip(t[model].to_numpy(),1e-12,1-1e-12))
                for v in (.25,1.,4.,np.inf):
                    n=a.species.nunique()
                    pen=0 if np.isinf(v) else 1/(v*n)
                    grad=lambda s: w@(expit(e+s)-y)+pen*s
                    if grad(-40)>=0:shift=-40.
                    elif grad(40)<=0:shift=40.
                    else:shift=brentq(grad,-40,40)
                    p=expit(z+shift)
                    q=t[KEY+["genus","obs","records"]].copy()
                    q["model"]=model;q["variance"]=v;q["n_anchor_species"]=n;q["n_anchor_genera"]=a.genus.nunique();q["shift"]=shift
                    q["p_raw"]=t[model].to_numpy();q["p_calibrated"]=p
                    q["loss_raw"]=ce(t.obs.to_numpy(),q.p_raw.to_numpy())
                    q["loss_calibrated"]=ce(t.obs.to_numpy(),p)
                    rows.append(q)
    a=pd.concat(rows,ignore_index=True)
    cov=pd.DataFrame(coverage)
    cov.to_csv(out/"coverage.csv",index=False)
    a.to_csv(out/"held_rows.csv",index=False)
    assert not a.duplicated(KEY+["model","variance"]).any()
    for _,q in a.groupby(["holdout","forest","model","variance"]): assert q.genus.nunique()>=3
    f=a.groupby(["holdout","forest","model","variance","species"])[["loss_raw","loss_calibrated"]].mean().groupby(["holdout","forest","model","variance"]).mean().reset_index()
    f["gain"]=f.loss_raw-f.loss_calibrated
    f.to_csv(out/"forests.csv",index=False)
    ss=f.groupby(["holdout","model","variance"]).agg(forests=("forest","size"),raw=("loss_raw","mean"),calibrated=("loss_calibrated","mean"),gain=("gain","mean"),wins=("gain",lambda x:int((x>0).sum()))).reset_index()
    ss.to_csv(out/"summary.csv",index=False)
    print("COVERAGE");print(cov.groupby("holdout").agg(target_rows=("target_rows","sum"),eligible_rows=("eligible",lambda x:int(x.sum()))).to_string())
    print("ELIGIBLE FOREST/SPECIES");print(a.query("model=='joint_context' and variance==1").groupby("holdout").agg(forests=("forest","nunique"),species=("species","nunique"),rows=("species","size")).to_string())
    print("SUMMARY");print(ss.to_string(index=False))
    print("PRIMARY SITE RESULTS");print(f.query("variance==1").to_string(index=False))
    print("FOCAL SHIFTS");print(a.query("variance==1 and model=='joint_context' and holdout=='one_forest' and forest in ['RioDoce','Paranapiacaba']")[["forest","species","n_anchor_species","shift","obs","p_raw","p_calibrated","loss_raw","loss_calibrated"]].to_string(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("held_rows",type=Path);args=p.parse_args();main(args.held_rows)
