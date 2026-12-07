"""IPS7B fixed held-liana resource prediction. Public Zenodo data, no raw outputs."""
import collections
import concurrent.futures
import hashlib
import io
import json
import math
import pathlib
import re
import urllib.parse
import urllib.request
import zipfile

import numpy as np
import openpyxl
from scipy.optimize import minimize
from scipy.special import logsumexp

PINS = {
    "Mist-netting_bats.xlsx": ("777acca28e0f59fc0103aac35daef92a", "9c5e402cc7cc6cd95b0e4ab1f5a306b0cc821905cd0ec27c619ca4b6af90b780"),
    "CameraTraps.xlsx": ("473bb5273b8f2e5369b4bfca0385b829", "b96a6c13e6826c284a32457cd680382cd855ad5bf34959e5695b7a2cfae84d1a"),
    "Nectar measurements_Strata.xlsx": ("85e2a40e1a61421e19f86219fff87f9a", "29eb9197c9c28b8083c2a646ed5e3389bffa764566a6fdc8c673e6c0f43647cc"),
    "Anthesis_CameraTraps.xlsx": ("57b404fbaa622d368436a4c7155042cc", "42a854fdd58668372cfa63882e98dafd6100f11d379555780f4232d24b6b2c26"),
}
def get(name):
    url = "https://zenodo.org/records/10527420/files/"+urllib.parse.quote(name,safe="")+"?download=1"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic dataset audit Python urllib"}),timeout=35) as f:
        raw=f.read(2_000_001)
    assert raw[:2]==b"PK" and len(raw)<=2_000_000
    assert (hashlib.md5(raw).hexdigest(),hashlib.sha256(raw).hexdigest())==PINS[name]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
    return name,openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)

def records(wb, sheet, required):
    a=list(wb[sheet].iter_rows(values_only=True))
    h=list(a[0])
    assert len(h)==len(set(h)) and set(required)<=set(h), (sheet,h)
    return [dict(zip(h,r)) for r in a[1:] if any(x is not None for x in r)]

def number(v):
    if isinstance(v,bool): return None
    if isinstance(v,(int,float)): x=float(v)
    elif isinstance(v,str) and re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)",v.strip()): x=float(v)
    else: return None
    return x if math.isfinite(x) else None

def label(x): return str(x).strip()
def norm(x): return label(x).casefold()
def integer_id(x):
    s=label(x)
    return str(int(float(s))) if re.fullmatch(r"[+-]?\d+(?:\.0+)?",s) else s

def summary(x):
    if not x: return None
    return {"n":len(x),"min":min(x),"max":max(x),"median":float(np.median(x)),"mean":float(np.mean(x))}

def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        books=dict(ex.map(get,PINS))
    camera=records(books["CameraTraps.xlsx"],"Data",["ML_ID","Taxa","Inflorescences","Stratum","Abundance","Hours","Capture_rate"])
    mist=records(books["Mist-netting_bats.xlsx"],"Mist-netting",["Date","ML_ID","Type","Species","Net","Height","Feeding_guild"])
    nectar=records(books["Nectar measurements_Strata.xlsx"],"Nectar measurements",["Year","ML_ID","Height","Stratum","Nect_quant_mean","sugar_con_mean"])
    anth=records(books["Anthesis_CameraTraps.xlsx"],"Anthesis_NocturnalVisitation",["ML_ID","Infl_ID","Days_of_anth","Abundance","Hours","Visitation_Rate"])
    tax=collections.Counter(label(r["Taxa"]) for r in camera)
    candidates=[t for t in tax if norm(t) in {"bat","bats","chiroptera"}]
    report={"protocol":"731ded7aa6839945d85278a7c05ed7cf424ebbb9","source":"10.5281/zenodo.10527420","verified_pins":PINS,"camera_taxa":dict(tax),"data_dictionary":{}}
    for name,wb in books.items():
        report["data_dictionary"][name]=[[str(x) if x is not None else None for x in row] for row in wb["Explanation"].iter_rows(values_only=True)]
    if len(candidates)!=1:
        report["status"]="bat_group_admission_stop"
        return report
    bat=[r for r in camera if label(r["Taxa"])==candidates[0]]
    labels=sorted({label(r["Stratum"]) for r in bat})
    assert len(labels)==3, labels
    keys=[(label(r["ML_ID"]),label(r["Stratum"])) for r in bat]
    assert len(keys)==len(set(keys)), "duplicate plant-stratum key"
    valid=[]; omitted=collections.Counter(); badtokens=collections.defaultdict(set); rate_errors=[]
    for r in bat:
        n=number(r["Abundance"]); h=number(r["Hours"]); f=number(r["Inflorescences"])
        reasons=[]
        if n is None or n<0 or not n.is_integer(): reasons.append("invalid_count")
        if h is None or h<=0: reasons.append("invalid_hours")
        if f is None or f<0: reasons.append("invalid_flowers")
        for col in ["Abundance","Hours","Inflorescences"]:
            if number(r[col]) is None: badtokens[col].add(str(r[col]))
        if reasons:
            omitted["+".join(reasons)]+=1
            continue
        rr=number(r["Capture_rate"])
        if rr is not None: rate_errors.append(abs(rr-n/h))
        valid.append({"id":label(r["ML_ID"]),"layer":label(r["Stratum"]),"n":n,"h":h,"f":f})
    numeric_counts=[number(r["Abundance"]) for r in bat]
    report["camera_admission"]={"bat_label":candidates[0],"rows":len(bat),"unique_ids":len(set(k[0] for k in keys)),"layers":labels,"valid_rows":len(valid),"omitted":dict(omitted),"nonnumeric_tokens":{k:sorted(v) for k,v in badtokens.items()},"numeric_count_total":sum(x for x in numeric_counts if x is not None),"admitted_visits":sum(r["n"] for r in valid),"published_visits":7946,"valid_zero_visit_rows":sum(r["n"]==0 for r in valid),"positive_visits_zero_flowers":sum(r["f"]==0 and r["n"]>0 for r in valid),"rate_numeric_max_abs_error":max(rate_errors) if rate_errors else None}
    by=collections.defaultdict(list)
    for r in valid: by[r["id"]].append(r)
    report["camera_admission"]["valid_plant_count"]=len(by)
    report["camera_admission"]["valid_layers_per_plant"]=dict(collections.Counter(len(v) for v in by.values()))
    report["camera_admission"]["by_layer"]={s:{"cells":sum(r["layer"]==s for r in valid),"hours":sum(r["h"] for r in valid if r["layer"]==s),"visits":sum(r["n"] for r in valid if r["layer"]==s)} for s in labels}
    def compare(visit_min,three):
        groups=[(k,sorted(v,key=lambda r:r["layer"])) for k,v in sorted(by.items()) if len(v)>=(3 if three else 2) and sum(r["n"] for r in v)>=visit_min]
        out={"plants":len(groups),"cells":sum(len(v) for k,v in groups),"visits":sum(r["n"] for k,v in groups for r in v),"layers_per_plant":dict(collections.Counter(len(v) for k,v in groups))}
        if len(groups)<6: return dict(out,status="support_stop")
        for k,v in groups:
            train=[x for i,x in groups if i!=k]
            if len(train)<4 or {r["layer"] for rows in train for r in rows}!=set(labels):
                return dict(out,status="training_stratum_support_stop")
        def fold(test,train,lam):
            logf=np.array([math.log1p(r["f"]) for rows in train for r in rows])
            mu=float(logf.mean()); sd=max(float(logf.std()),1e-8)
            def design(rows,model):
                one=np.array([[float(r["layer"]==s) for s in labels] for r in rows])
                z=np.array([(math.log1p(r["f"])-mu)/sd for r in rows])[:,None]
                return {"H":one,"R":z,"HR":np.hstack((one,z))}[model]
            def target(rows):
                n=np.array([r["n"] for r in rows])
                return n/n.sum()
            def hours(rows): return np.log([r["h"] for r in rows])
            result={}
            for model in ["E","F","H","R","HR"]:
                if model in {"E","F"}:
                    u=hours(test)+(np.log1p([r["f"] for r in test]) if model=="F" else 0)
                    grad=0.; coeff=[]; elasticity=None
                else:
                    ts=[(design(rows,model),hours(rows),target(rows)) for rows in train]
                    def objective(b):
                        val=lam*np.dot(b,b)/2
                        g=lam*b.copy()
                        for X,o,y in ts:
                            u=o+X@b
                            l=u-logsumexp(u)
                            val-=np.dot(y,l)/len(ts)
                            g+=X.T@(np.exp(l)-y)/len(ts)
                        return val,g
                    opt=minimize(objective,np.zeros(ts[0][0].shape[1]),jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":1000})
                    b=opt.x; grad=float(np.max(np.abs(objective(b)[1])))
                    if not np.isfinite(grad) or grad>1e-6: raise RuntimeError("optimization gradient gate: "+str(grad))
                    u=hours(test)+design(test,model)@b
                    coeff=b.tolist()
                    elasticity=float(b[-1]/sd) if model in {"R","HR"} else None
                l=u-logsumexp(u); y=target(test)
                result[model]={"ce":float(-y@l),"tv":float(np.sum(np.abs(y-np.exp(l)))/2),"grad":grad,"elasticity":elasticity}
            return result
        out["status"]="scored"; out["penalties"]={}
        for lam in [.1,.01,1.]:
            folds=[]
            for i,(k,test) in enumerate(groups):
                train=[v for j,v in groups if j!=k]
                folds.append(fold(test,train,lam))
            models={m:{"mean_ce":float(np.mean([f[m]["ce"] for f in folds])),"mean_tv":float(np.mean([f[m]["tv"] for f in folds])),"max_grad":max(f[m]["grad"] for f in folds),"elasticity":summary([f[m]["elasticity"] for f in folds if f[m]["elasticity"] is not None])} for m in ["E","F","H","R","HR"]}
            contrasts={}
            for a,b in [("H","HR"),("E","F"),("E","R"),("R","HR")]:
                d=np.array([f[a]["ce"]-f[b]["ce"] for f in folds])
                leave=(d.sum()-d)/(len(d)-1)
                contrasts[a+"-"+b]={"mean_gain":float(d.mean()),"positive_plants":int((d>0).sum()),"n":len(d),"min_leave_one_score_mean":float(leave.min()),"max_leave_one_score_mean":float(leave.max()),"fold_gains":d.tolist()}
            out["penalties"][str(lam)]={"models":models,"contrasts":contrasts}
        return out
    report["held_liana"]={name:compare(n,t) for name,n,t in [("primary",1,False),("visit10",10,False),("all_three",1,True)]}
    # Distinct, non-inferential metadata and aggregate checks.
    mg=collections.defaultdict(list); ms=collections.defaultdict(list)
    for r in mist:
        h=number(r["Height"])
        assert h is not None and h>=0
        mg[(label(r["Type"]),label(r["Feeding_guild"]))].append(h)
        ms[(label(r["Type"]),label(r["Species"]))].append(h)
    report["mist_summary"]={"records":len(mist),"unique_dates":len({str(r["Date"]) for r in mist}),"type_ids":{k:len({label(r["ML_ID"]) for r in mist if label(r["Type"])==k}) for k in sorted({label(r["Type"]) for r in mist})},"by_type_guild":[{"type":a,"guild":b,**summary(v)} for (a,b),v in sorted(mg.items())],"by_type_species":[{"type":a,"species":b,**summary(v)} for (a,b),v in sorted(ms.items())],"has_effort_column":False,"net_height":summary([number(r["Height"]) for r in mist])}
    report["join_audit"]={}
    for name,fun in [("literal",label),("integer_only",integer_id)]:
        A={(fun(r["ML_ID"]),label(r["Stratum"])) for r in bat}
        B={(fun(r["ML_ID"]),label(r["Stratum"])) for r in nectar}
        V={(fun(r["id"]),r["layer"]) for r in valid}
        report["join_audit"][name]={"camera_keys":len(A),"valid_camera_keys":len(V),"nectar_keys":len(B),"camera_nectar_overlap":len(A&B),"valid_camera_nectar_overlap":len(V&B),"overlap_plant_ids":len({k[0] for k in V&B}),"temporal_link":False}
    report["anthesis_audit"]={"rows":len(anth),"has_taxa_column":"Taxa" in anth[0],"has_stratum_column":"Stratum" in anth[0]}
    report["status"]="completed_no_species_level_inference"
    return report

if __name__=="__main__":
    try:
        report=main()
    except Exception as e:
        report={"status":"source_or_analysis_stop","error":type(e).__name__+": "+str(e)[:400]}
    pathlib.Path("ips7b-report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False))
    print("IPS7B_REPORT="+json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)
