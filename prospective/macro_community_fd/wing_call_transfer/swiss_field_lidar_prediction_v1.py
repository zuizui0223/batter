"""Frozen Swiss roost-holdout activity mean prediction; no raw records exported."""
import hashlib,io,json,pathlib,re,sys
import numpy as np
import pandas as pd
import requests
from scipy.optimize import minimize
from scipy.special import gammaln

OUT=pathlib.Path("swiss_field_lidar_prediction");OUT.mkdir(exist_ok=True)
REPORT=OUT/"report.json"
BASE="https://www.envidat.ch/dataset/b64e697c-bef8-455f-a2ca-96e269fdfd1c/resource/"
RESOURCES={
 "field":("8b121238-5319-4a48-ad15-a0382e8e37f8/download/fielddata_2020-02-14_guilds.csv","99b130491725ceca7c5ec0cc02f2a2c38ad4ae35938e068f385e003ceb7452cb"),
 "dictionary":("121b2a4d-d2a0-416e-bd23-3a744cb57b1b/download/variable-description_20220411.csv","a568649eabaf442adb44832a44357659613aa36b7054cf5b311bc8731ac7e170"),
 "code":("50bc0f40-a3ab-49d6-82bb-35ffe03d387f/download/r_script_publication_20220405.r","920407a16d86adfc2e97a9ff1a385d0dc4bebc94ae10b636b2891a7b4dfc50fc")}
B=["Krone","var1_fm","var4_fm","müM","Neig","WaldGrProz","DistRoost","AnzahlB","DOY","LTemp","LFeucht","NiedSchl","WindGesch"]
MODELS={"B":B,"F":B+["Flugh"],"L":B+["var2_fm"],"FL":B+["Flugh","var2_fm"]}
ENDPOINTS=["Myotis myotis","LRE","MRE","SRE-MMY"]
report={"status":"START","protocol_commit":"8e9da137a4bd3abea2e7a37072bb4a94884c4676","doi":"10.16904/envidat.306","stage_A":"FAIL","stage_B":"NOT_RUN","stage_C":"SOURCE_STOP","estimand":"withheld-roost recorded nightly count prediction, not flight height or occupancy","sources":{}}
def save():
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False,ensure_ascii=False)+"\n",encoding="utf-8")
def require(ok,msg):
    if not bool(ok): raise ValueError(msg)
def numeric(col):
    # Only strict decimal tokens, dot OR comma, optionally scientific exponent.
    # No thousands-separator guesses, silent coercion or missing-value replacement.
    s=col.astype("string").str.strip()
    valid=s.str.fullmatch(r"[+-]?(?:[0-9]+(?:[.,][0-9]*)?|[.,][0-9]+)(?:[eE][+-]?[0-9]+)?").fillna(False)
    require(valid.all(),"non-numeric token in "+str(col.name)+" count="+str(int((~valid).sum())))
    a=pd.to_numeric(s.str.replace(",",".",regex=False),errors="raise").astype(float)
    require(np.isfinite(a).all(),"nonfinite "+str(col.name))
    return a
def weights(d):
    # Each roost, site within roost, and night within site receives equal weight.
    g=d.groupby("Stao")["StaoNr"].transform("nunique").to_numpy(float)
    n=d.groupby(["Stao","StaoNr"])["IDNr"].transform("size").to_numpy(float)
    w=1/(d.Stao.nunique()*g*n)
    require(np.isclose(w.sum(),1.,atol=1e-12),"weights do not sum to one")
    return w
def fit(train,test,cols,target):
    w=weights(train);wt=weights(test)
    a=train[cols].to_numpy(float);b=test[cols].to_numpy(float)
    mu=w@a;sd=np.sqrt(w@((a-mu)**2));zero=sd<=1e-12;sd[zero]=1
    a=(a-mu)/sd;b=(b-mu)/sd;a[:,zero]=0;b[:,zero]=0
    X=np.column_stack([np.ones(len(a)),a]);Z=np.column_stack([np.ones(len(b)),b])
    y=train[target].to_numpy(float);z=test[target].to_numpy(float)
    h=train.hNacht.to_numpy(float);ht=test.hNacht.to_numpy(float)
    off=np.log(h);offt=np.log(ht)
    require(w@y>0,"all-zero training response")
    def objective(beta):
        eta=off+X@beta
        # Training design is standardized. Fail rather than use a clipped mean.
        if not np.isfinite(eta).all() or np.max(eta)>650:
            return np.inf,np.zeros_like(beta)
        lam=np.exp(eta)
        loss=float(w@(lam-y*eta)+.05*np.sum(beta[1:]**2))
        grad=X.T@(w*(lam-y));grad[1:]+=.1*beta[1:]
        return loss,grad
    start=np.zeros(X.shape[1]);start[0]=np.log((w@y)/(w@h))
    require(abs(start[0])<20,"initial intercept outside numerical gate")
    sol=minimize(objective,start,jac=True,method="L-BFGS-B",bounds=[(-20,20)]*len(start),
                 options={"maxiter":2000,"gtol":1e-8,"ftol":1e-12,"maxls":50})
    grad=objective(sol.x)[1];gmax=float(np.max(np.abs(grad)))
    require(bool(sol.success) and gmax<=1e-5 and np.max(np.abs(sol.x))<20-1e-7,
            "optimizer gate failed for "+target+" "+str(cols[-1])+" gradient="+str(gmax))
    eta=offt+Z@sol.x
    require(np.isfinite(eta).all() and np.max(eta)<650,"nonfinite held-out predictions")
    pred=np.exp(eta);score=z*eta-pred-gammaln(z+1)
    require(np.isfinite(score).all(),"nonfinite held-out score")
    return {"score":float(wt@score),"predicted_count":float(wt@pred),
            "observed_count":float(wt@z),"gradient_max":gmax,
            "iterations":int(sol.nit),"added_slope":float(sol.x[-1]) if len(cols)>len(B) else None}
def contrast(x):
    x=np.asarray(x,float);n=len(x);require(n==18,"roost contrast size")
    idx=np.random.default_rng(20261201).integers(0,n,size=(10000,n))
    ci=np.quantile(x[idx].mean(axis=1),[.025,.975]);omit=(x.sum()-x)/(n-1)
    gates={"mean_positive":bool(x.mean()>0),"positive_roosts":bool((x>0).sum()>=12),
           "bootstrap_lower_positive":bool(ci[0]>0),"delete_one_positive":bool(omit.min()>0)}
    return {"gain":float(x.mean()),"positive_roost_count":int((x>0).sum()),
            "conditional_bootstrap_95":ci.tolist(),"delete_one_roost_range":[float(omit.min()),float(omit.max())],
            "unkeyed_sorted_gains":sorted(x.tolist()),"gates":gates,"screen":all(gates.values())}
def self_test():
    x=pd.Series(["1,25","-0.5","1e2","+2"],name="test")
    require(np.allclose(numeric(x),[1.25,-.5,100,2]),"decimal parser")
    for bad in ["1,2.3","NA","--1",""]:
        try: numeric(pd.Series([bad],name="test"))
        except ValueError: pass
        else: raise AssertionError("bad token admitted")
    toy=pd.DataFrame({"Stao":["a","a","a","b"],"StaoNr":[1,1,2,3],"IDNr":[1,2,3,4]})
    require(np.allclose(weights(toy),[.125,.125,.25,.5]),"nested weights")
    require(contrast(np.ones(18))["screen"],"constant positive screen")
    require(not contrast(-np.ones(18))["screen"],"constant negative screen")
    # Synthetic count model: withheld site rows, known constant hourly rate.
    tr=pd.DataFrame({"Stao":["a","a","b","b"],"StaoNr":[1,1,2,2],"IDNr":[1,2,3,4],"hNacht":[2.,4.,2.,4.],"target":[6.,12.,6.,12.],"x":[0.,0.,0.,0.]})
    te=pd.DataFrame({"Stao":["c","c"],"StaoNr":[3,3],"IDNr":[5,6],"hNacht":[2.,4.],"target":[6.,12.],"x":[0.,0.]})
    r=fit(tr,te,["x"],"target")
    require(abs(r["predicted_count"]-9)<1e-6,"effort offset synthetic")
    print("SWISS_SELF_TEST_OK",flush=True)
def main():
    self_test()
    for k,(url,pin) in RESOURCES.items():
        r=requests.get(BASE+url,timeout=(15,45),headers={"User-Agent":"Public ecological data source audit (batter repository)"})
        r.raise_for_status();raw=r.content
        sha=hashlib.sha256(raw).hexdigest();require(sha==pin,"source hash mismatch "+k)
        report["sources"][k]={"sha256":sha,"bytes":len(raw)}
        if k=="field":field=raw
        if k=="dictionary":dictionary=raw
    defs=pd.read_csv(io.StringIO(dictionary.decode("utf-8-sig")),sep=None,engine="python")
    require(set(defs.columns)=={"Var-name","Explanation"} and len(defs)==49,"dictionary schema")
    d=pd.read_csv(io.StringIO(field.decode("cp1252")),sep=None,engine="python")
    cols=list(dict.fromkeys(B+["Flugh","var2_fm","hNacht","Activity"]+ENDPOINTS))
    required=cols+["Stao","StaoNr","IDNr","ID"]
    require(set(required)<=set(d.columns),"required source fields missing")
    require(len(d)==748 and d.IDNr.nunique()==748 and d.ID.nunique()==748,"row or night ID support changed")
    require(d.Stao.nunique()==18 and d.StaoNr.nunique()==201,"roost/site counts changed")
    require(d[required].notna().all().all(),"missing fixed inputs")
    require(d.groupby("StaoNr").Stao.nunique().eq(1).all(),"site not nested in roost")
    require(d.groupby("Stao").StaoNr.nunique().ge(3).all() and d.groupby("Stao").size().ge(6).all(),"held-out support")
    for c in cols:d[c]=numeric(d[c])
    require(d.hNacht.gt(0).all(),"nonpositive effort")
    for c in ENDPOINTS+["Activity"]:
        require(d[c].ge(0).all() and np.equal(d[c],np.floor(d[c])).all(),"invalid counts "+c)
    for c in ["Krone","var1_fm","var4_fm","Flugh","var2_fm"]:
        require(d.groupby("StaoNr")[c].nunique().eq(1).all(),"nonconstant site structure "+c)
    report.update(status="SOURCE_ADMITTED",support={"nights":748,"sites":201,"roosts":18,
        "recording_hours_sum":float(d.hNacht.sum()),"recording_hours_range":[float(d.hNacht.min()),float(d.hNacht.max())],
        "activity_matches_myotis":bool((d.Activity==d["Myotis myotis"]).all()),
        "site_count_range_per_roost":[int(d.groupby("Stao").StaoNr.nunique().min()),int(d.groupby("Stao").StaoNr.nunique().max())],
        "counts":{c:{"sum":int(d[c].sum()),"zero_nights":int((d[c]==0).sum())} for c in ENDPOINTS}})
    save()
    results={}
    roosts=sorted(d.Stao.unique())
    for target in ENDPOINTS:
        fits={m:[] for m in MODELS}
        for roost in roosts:
            train=d[d.Stao!=roost];test=d[d.Stao==roost]
            require(train.Stao.nunique()>=15 and train.StaoNr.nunique()>=100,"training support")
            require(not(set(train.StaoNr)&set(test.StaoNr)),"site leakage")
            for m,features in MODELS.items(): fits[m].append(fit(train,test,features,target))
        model_summary={m:{"mean_log_score":float(np.mean([r["score"] for r in rows])),
                          "mean_predicted_count":float(np.mean([r["predicted_count"] for r in rows])),
                          "mean_observed_count":float(np.mean([r["observed_count"] for r in rows])),
                          "max_gradient":float(max(r["gradient_max"] for r in rows))}
                       for m,rows in fits.items()}
        contrasts={a+"-"+b:contrast([u["score"]-v["score"] for u,v in zip(fits[a],fits[b])])
                   for a,b in [("L","B"),("F","B"),("L","F"),("FL","B"),("FL","L"),("FL","F")]}
        results[target]={"models":model_summary,"contrasts":contrasts}
        print("SWISS_ENDPOINT="+json.dumps({"target":target,"models":model_summary,
                    "contrasts":{k:{a:b for a,b in v.items() if a!="unkeyed_sorted_gains"} for k,v in contrasts.items()}},allow_nan=False),flush=True)
    primary=results["Myotis myotis"]["contrasts"]
    report.update(status="COMPLETE_EXPLORATORY",results=results,
                  decision={"lidar_screen":primary["L-B"]["screen"],"field_screen":primary["F-B"]["screen"],
                            "primary":"Myotis myotis L-B","scope":"same-study held-out roost recorded activity; not 3D or causal"})
    save()
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:
        save()
        try:main()
        except Exception as e:
            report.update(status="STOP",error=type(e).__name__+": "+str(e),ecological_fit="not reported")
            save();print("SWISS_STOP="+json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True);raise
