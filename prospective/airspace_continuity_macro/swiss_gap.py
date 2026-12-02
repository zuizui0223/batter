"""Frozen Swiss local vertical gap benchmark; no raw locations or roost names exported."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
import requests
OUT=Path("swiss_gap_result");OUT.mkdir(exist_ok=True)
report={"status":"START","source":"10.16904/envidat.306","files":[]}
def save(): (OUT/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
FILES=[
("Fielddata_2020-02-14_Guilds.csv","8b121238-5319-4a48-ad15-a0382e8e37f8","fielddata_2020-02-14_guilds.csv","99b130491725ceca7c5ec0cc02f2a2c38ad4ae35938e068f385e003ceb7452cb"),
("Variable description_20220411.csv","121b2a4d-d2a0-416e-bd23-3a744cb57b1b","variable-description_20220411.csv","a568649eabaf442adb44832a44357659613aa36b7054cf5b311bc8731ac7e170"),
("R_Script_Publication_20220405.R","50bc0f40-a3ab-49d6-82bb-35ffe03d387f","r_script_publication_20220405.r","920407a16d86adfc2e97a9ff1a385d0dc4bebc94ae10b636b2891a7b4dfc50fc")]
BASE="https://www.envidat.ch/dataset/b64e697c-bef8-455f-a2ca-96e269fdfd1c/resource/"
field=["Krone","Strauch","Kraut"]
als=["var1_fm","var2a_fm","var2b_fm"]
common=["var4_fm","Neig","müM","WaldGrProz","DistRoost","AnzahlB","LTemp","LFeucht","NiedSchl","WindGesch","DOY","hNacht"]
cats=["WStruk","WEntwi"]
endpoints=[("MMY_otherSRE","Myotis myotis","SRE-MMY"),("otherSRE_LRE","SRE-MMY","LRE"),("MRE_LRE","MRE","LRE")]
def get():
    # Documentation was retrieved and rehashed in source audit 46785110600.
    # Only the numeric source is needed for the fixed analysis. Do not re-request
    # ancillary documents after a transient 502; preserve their pinned provenance.
    report["prior_documentation"]={"run_id":46785110600,"artifact_id":15559121552,
        "artifact_zip_sha256":"4eeb7cc0918555946f8badcbf3951564b5053cb91ff990a249f8551a571aec18",
        "verified":[{"name":name,"sha256":sha} for name,uid,fn,sha in FILES[1:]]}
    for name,uid,fn,sha in FILES[:1]:
        u=BASE+uid+"/download/"+fn
        with requests.get(u,stream=True,timeout=(15,40)) as r:
            item={"name":name,"status":r.status_code,"url":u}
            report["files"].append(item);save();r.raise_for_status()
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>1000000:raise ValueError("byte cap")
        item.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        if item["sha256"]!=sha:raise ValueError("source mismatch "+name)
        (OUT/name).write_bytes(b);save()
def wts(d):
    a=d.groupby(["Stao","StaoNr"]).IDNr.transform("size").to_numpy(float)
    n=d[["Stao","StaoNr"]].drop_duplicates().groupby("Stao").size()
    w=np.array([1/(a[i]*n[g]) for i,g in enumerate(d.Stao)])
    return w/w.sum()
def model(tr,te,cols):
    w=wts(tr);y=tr.y.to_numpy()
    X=[np.ones(len(tr))];Z=[np.ones(len(te))]
    for c in cols:
        if c in cats:
            for k in sorted(tr[c].astype(str).unique())[1:]:
                X.append((tr[c].astype(str)==k).to_numpy(float))
                Z.append((te[c].astype(str)==k).to_numpy(float))
        else:
            a=tr[c].to_numpy(float);b=te[c].to_numpy(float)
            if c=="DistRoost":a=np.log1p(a);b=np.log1p(b)
            mu=np.dot(w,a);sd=np.sqrt(np.dot(w,(a-mu)**2))
            if sd<1e-10:continue
            X.append((a-mu)/sd);Z.append((b-mu)/sd)
    X=np.column_stack(X);Z=np.column_stack(Z)
    def obj(b):
        z=X@b;f=np.dot(w,np.logaddexp(0,z)-y*z)+.05*np.dot(b[1:],b[1:])
        grad=X.T@(w*(expit(z)-y));grad[1:]+=.1*b[1:]
        return f,grad
    opt=minimize(obj,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"gtol":1e-9,"ftol":1e-13,"maxiter":1500})
    err=float(np.max(np.abs(obj(opt.x)[1])))
    if err>1e-5:raise ValueError("fit convergence")
    z=Z@opt.x;return te.y.to_numpy()*z-np.logaddexp(0,z),err
def main():
    get()
    d=pd.read_csv(OUT/FILES[0][0],sep=None,engine="python",encoding="cp1252")
    assert (len(d),d.StaoNr.nunique(),d.Stao.nunique())==(748,201,18)
    assert not d.IDNr.duplicated().any()
    assert d.groupby("StaoNr").Stao.nunique().max()==1
    cols=field+als+common+["Flugh","var3_fm","Myotis myotis","SRE-MMY","LRE","MRE","SRE","Fledermäuse"]
    for c in cols:
        d[c]=pd.to_numeric(d[c].astype(str).str.replace(",",".",regex=False),errors="coerce")
    report["attrition_numeric"]={c:int(d[c].isna().sum()) for c in cols}
    if d[cols].isna().any().any():raise ValueError("non-numeric source values; inspect")
    a=d["Myotis myotis"]+d["SRE-MMY"]
    report["count_checks"]={"SRE_equals_MMY_plus_other_rows":int((d.SRE==a).sum()),"total_equals_four_rows":int((d["Fledermäuse"]==a+d.MRE+d.LRE).sum()),"positive_hours":int((d.hNacht>0).sum()),"nonnegative_counts":bool((d[["Myotis myotis","SRE-MMY","MRE","LRE"]]>=0).all().all())}
    if not report["count_checks"]["nonnegative_counts"] or (d.hNacht<=0).any() or (d.DistRoost<0).any():raise ValueError("invalid counts/exposure")
    if report["count_checks"]["SRE_equals_MMY_plus_other_rows"]!=len(d):raise ValueError("SRE identity mismatch")
    static=field+als+["Flugh","var3_fm"]
    report["static_variation"]={c:int((d.groupby("StaoNr")[c].nunique()>1).sum()) for c in static}
    if any(report["static_variation"].values()):raise ValueError("site predictors vary unexpectedly")
    sites=d.drop_duplicates("StaoNr")
    report["proxy_agreement"]={"n_sites":len(sites),"pearson":float(sites.Flugh.corr(sites.var3_fm)),"spearman":float(sites.Flugh.corr(sites.var3_fm,method="spearman"))}
    report["support"]={"rows":len(d),"sites":len(sites),"roosts":d.Stao.nunique()}
    report["endpoints"]={}
    rng=np.random.default_rng(20261202)
    for label,u,v in endpoints:
        z=d[(d[u]+d[v])>0].copy()
        z["y"]=z[u]/(z[u]+z[v])
        valid=[]
        for g,q in z.groupby("Stao"):
            if q.StaoNr.nunique()>=5 and q[u].sum()>0 and q[v].sum()>0:valid.append(g)
        z=z[z.Stao.isin(valid)].copy()
        support={"rows":len(z),"sites":z.StaoNr.nunique(),"roosts":len(valid)}
        if len(valid)<12:report["endpoints"][label]={"status":"STOP_SUPPORT","support":support};continue
        result={"status":"COMPLETE","support":support,"panels":{}}
        for panel,base,add in [
          ("joint",field+als+common+cats,{"F":["Flugh"],"R":["var3_fm"],"FR":["Flugh","var3_fm"]}),
          ("field",field+common+cats,{"F":["Flugh"]}),
          ("ALS",als+common+cats,{"R":["var3_fm"]})]:
            mods={"B":base,**{k:base+c for k,c in add.items()}}
            fold=[];err=0.
            for g in sorted(valid):
                tr=z[z.Stao!=g];te=z[z.Stao==g]
                if tr[u].sum()<=0 or tr[v].sum()<=0:raise ValueError("training guild absent")
                w=wts(te);f={}
                for k,c in mods.items():
                    sc,e=model(tr,te,c);err=max(err,e);f[k]=float(np.dot(w,sc))
                fold.append(f)
            scores={k:float(np.mean([a[k] for a in fold])) for k in mods}
            contrast={}
            for a,b in [("F","B"),("R","B"),("FR","B"),("FR","F"),("FR","R")]:
                if a not in mods or b not in mods:continue
                v0=np.array([r[a]-r[b] for r in fold]);bs=rng.choice(v0,size=(9999,len(v0)),replace=True).mean(axis=1)
                contrast[a+"_vs_"+b]={"gain_nats":float(v0.mean()),"positive_roosts":int((v0>0).sum()),"conditional_bootstrap_95":np.quantile(bs,[.025,.975]).tolist()}
            result["panels"][panel]={"scores":scores,"contrasts":contrast,"anonymous_fold_scores":fold,"max_gradient":err}
        report["endpoints"][label]=result;save()
    report["status"]="COMPLETE_SECONDARY_BENCHMARK";save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:report.update(status="STOP",error=type(e).__name__+": "+str(e)[:300]);save()
    print(json.dumps({"status":report["status"],"support":report.get("support"),"error":report.get("error"),"endpoint_status":{k:v.get("status") for k,v in report.get("endpoints",{}).items()}},allow_nan=False))
