"""Public data acquisition and fixed held-region predictive diagnostic."""
import hashlib,json,math,sys,urllib.parse
from pathlib import Path
import requests
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
OUT=Path("continuity_results")
OUT.mkdir(exist_ok=True)
R={"status":"START","sources":{}}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
def get(url,rec,cap=5000000):
    with requests.get(url,stream=True,timeout=(12,35)) as r:
        rec.setdefault("requests",[]).append({"url":url,"status":r.status_code})
        save()
        r.raise_for_status()
        if urllib.parse.urlparse(r.url).scheme!="https": raise ValueError("non HTTPS")
        b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap: raise ValueError("size cap")
        return bytes(b)
def dryad(rec):
    doi="doi:10.5061/dryad.9s4mw6mvz"
    base="https://datadryad.org"
    j=json.loads(get(base+"/api/v2/datasets/"+urllib.parse.quote(doi,safe=""),rec))
    assert j["identifier"]==doi
    rec["doi"]=doi
    rec["title"]=j["title"]
    rec["license"]=j.get("license")
    versions=json.loads(get(urllib.parse.urljoin(base,j["_links"]["stash:versions"]["href"]),rec))["_embedded"]["stash:versions"]
    if "hedgerow" not in j["title"].lower(): raise ValueError("title mismatch")
    if not any(x in str(rec["license"]).lower() for x in ["cc0","cc-zero","publicdomain","cc-by-4.0","creativecommons.org/licenses/by/4.0"]): raise ValueError("license not admitted")
    names=["Dataset_hegderow_bat_activity_2025.csv","README.md"]
    rec["versions"]=[]
    candidates=[]
    if len(versions)>12: raise ValueError("too many versions")
    for v in versions:
        info={k:v.get(k) for k in ["id","versionNumber","publicationDate","published","created","lastModificationDate","versionDate","status"]}
        rec["versions"].append(info)
        files=json.loads(get(urllib.parse.urljoin(base,v["_links"]["stash:files"]["href"]),rec))["_embedded"]["stash:files"]
        info["inventory"]=[{k:f.get(k) for k in ["path","size","digest","digestType"]} for f in files]
        by={f["path"]:f for f in files}
        # Published page reports 691.95 KB and 12.74 KB; accept either display convention.
        def matches_size(n,display):
            return any(abs(n/u-display)<0.011 for u in (1000,1024))
        if set(by)==set(names) and matches_size(by[names[0]]["size"],691.95) and matches_size(by[names[1]]["size"],12.74):
            candidates.append((v,files))
        save()
    if not candidates: raise ValueError("no inventory matches published page")
    # Both catalogued versions have the identical data CSV; the latest README is used.
    data_hashes={next(f["digest"] for f in ff if f["path"]==names[0]) for _,ff in candidates}
    if data_hashes!={"694b87568735087a0e73ddcfae8e47d821be46eeb269414d15eed4bfab94d52e"}: raise ValueError("data version mismatch")
    vv=[(v,ff) for v,ff in candidates if v.get("versionNumber")==7 and v.get("lastModificationDate")=="2025-10-31"]
    if len(vv)!=1: raise ValueError("latest documentation version not uniquely verified")
    v,files=vv[0]
    if next(f["digest"] for f in files if f["path"]=="README.md")!="8acd35c7d72f18d0df3e6719beac5932f15717741ebb0d49aa0f20b394872be6": raise ValueError("README version mismatch")
    rec["version_decision"]="v6/v7 data hash identical; v7 updated documentation pinned"
    rec["version"]=v.get("versionNumber")
    rec["version_id"]=v.get("id")
    rec["inventory"]=[{k:f.get(k) for k in ["path","size","digest","digestType"]} for f in files]
    for name in names:
        matches=[f for f in files if f["path"]==name]
        assert len(matches)==1,"unexpected file list"
        f=matches[0]; href=f["_links"]["stash:download"]["href"]
        b=get(urllib.parse.urljoin(base,href),rec,int(f["size"]))
        assert len(b)==f["size"]
        alg=f["digestType"].replace("-","").lower()
        assert hashlib.new(alg,b).hexdigest().lower()==f["digest"].lower()
        (OUT/name).write_bytes(b)
        rec.setdefault("verified",[]).append({"name":name,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)})
    rec["status"]="BYTES_VERIFIED"
def envidat(rec):
    j=json.loads(get("https://www.envidat.ch/api/action/package_show?id=b64e697c-bef8-455f-a2ca-96e269fdfd1c",rec))
    assert j["success"]
    x=j["result"]
    rec["title"]=x["title"];rec["license"]=x.get("license_id")
    rec["resources"]=[{k:r.get(k) for k in ["name","format","size","url","hash"]} for r in x["resources"]]
    # Source schema only: do not export raw data or coordinates, fit after semantics review.
    expected=["Fielddata_2020-02-14_Guilds.csv","Variable description_20220411.csv","R_Script_Publication_20220405.R"]
    rec["verified"]=[]
    for name in expected:
        rr=[r for r in x["resources"] if r["name"]==name]
        if len(rr)!=1: raise ValueError("missing expected resource "+name)
        r=rr[0]
        b=get(r["url"],rec,max(500000,int(r.get("size") or 0)))
        if len(b)!=int(r["size"]): raise ValueError("advertised byte count mismatch "+name)
        if b.lstrip().lower().startswith((b"<html",b"<!doctype html")):raise ValueError("HTML response")
        (OUT/name).write_bytes(b)
        rec["verified"].append({"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"provider_checksum":r.get("hash") or None})
    # European source includes German umlauts; preserve original bytes.
    def read_source(name):
        p=OUT/name
        try:
            d=pd.read_csv(p,sep=None,engine="python",encoding="utf-8-sig")
            encoding="utf-8-sig"
        except UnicodeDecodeError:
            d=pd.read_csv(p,sep=None,engine="python",encoding="cp1252")
            encoding="cp1252"
        rec.setdefault("encodings",{})[name]=encoding
        return d
    d=read_source(expected[0])
    rec["schema"]={"rows":len(d),"columns":[{"column":str(c),"nonmissing":int(d[c].notna().sum()),"distinct":int(d[c].nunique())} for c in d.columns]}
    vd=read_source(expected[1])
    rec["variable_description"]={"columns":list(vd.columns),"rows":vd.fillna("").astype(str).to_dict("records")}
    rec["status"]="SCHEMA_READY_REVIEW_REQUIRED"
def tcu(rec):
    x=json.loads(get("https://repository.tcu.edu/server/api/core/items/af115ad5-6a18-425e-849e-c3d44ffe4f35",rec))
    rec["name"]=x.get("name")
    bu=x["_links"]["bundles"]["href"]
    b=json.loads(get(bu,rec))["_embedded"]["bundles"]
    rec["bundles"]=[{"name":a.get("name"),"uuid":a.get("uuid")} for a in b]
    for a in b:
        if a.get("name")=="ORIGINAL":
            bb=json.loads(get(a["_links"]["bitstreams"]["href"],rec))
            rec["files"]=[{k:f.get(k) for k in ["name","uuid","sizeBytes","checkSum"]} for f in bb["_embedded"]["bitstreams"]]
    rec["status"]="METADATA_ONLY"
CAT=["height","width","foliage_density","trimming_method","woody_plant_diversity","device_type"]
NUM=["forest_cover_1000m","hedgerow_density_1000m","crop_cover_1000m","grassland_cover_1000m","river_density_1000m","dist_nearest_water_point_m","dist_nearest_forest_m","min_temperature","mean_wind_speed","cumulated_rainfall","julian_day","recording_duration"]
KEY=["study_region","cluster_ID_3km","hedgerow_ID","date"]
def weights(d, region=True):
    keys=["study_region","cluster_ID_3km","hedgerow_ID"]
    # equal region -> cluster -> hedge -> night
    a=d.groupby(keys,dropna=False)["date"].transform("size").to_numpy(float)
    h=d[keys].drop_duplicates().groupby(keys[:2]).size()
    c=d[keys[:2]].drop_duplicates().groupby(keys[:1]).size()
    w=np.array([1/(a[i]*h[(r.study_region,r.cluster_ID_3km)]*c[r.study_region]) for i,r in enumerate(d.itertuples(index=False))])
    return w/w.sum()
def design(tr,te,cols):
    aa=[np.ones(len(tr))];bb=[np.ones(len(te))]
    for c in cols:
        if c in CAT or c=="connectivity":
            vals=sorted(tr[c].astype(str).unique())
            for v in vals[1:]:
                aa.append((tr[c].astype(str)==v).to_numpy(float))
                bb.append((te[c].astype(str)==v).to_numpy(float))
        else:
            a=tr[c].to_numpy(float); b=te[c].to_numpy(float)
            if c.startswith("dist_"):a=np.log1p(a);b=np.log1p(b)
            m=a.mean();s=a.std()
            if s<=1e-12:continue
            aa.append((a-m)/s);bb.append((b-m)/s)
    return np.column_stack(aa),np.column_stack(bb)
def fit(tr,te,cols):
    X,Z=design(tr,te,cols)
    w=weights(tr);y=tr["y"].to_numpy(float)
    def objective(b):
        z=X@b
        val=np.dot(w,np.logaddexp(0,z)-y*z)+.5*np.dot(b[1:],b[1:])
        grad=X.T@(w*(expit(z)-y));grad[1:]+=b[1:]
        return val,grad
    opt=minimize(objective,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-9,"maxiter":2000})
    if np.max(np.abs(objective(opt.x)[1]))>1e-5:raise ValueError("optimization did not converge")
    z=Z@opt.x
    return te["y"].to_numpy()*z-np.logaddexp(0,z)
def analyze():
    raw=pd.read_csv(OUT/"Dataset_hegderow_bat_activity_2025.csv",sep=None,engine="python")
    R["schema"]={"rows":len(raw),"columns":list(raw.columns)}
    save()
    allout={}
    for t in ["90","50"]:
        sre="SRE_activity_"+t;lre="LRE_activity_"+t
        cols=KEY+CAT+NUM+["connectivity",sre,lre]
        missing=[c for c in cols if c not in raw.columns]
        if missing:allout[t]={"status":"STOP_SCHEMA","missing":missing};continue
        d=raw[cols].copy()
        for c in NUM+[sre,lre]:d[c]=pd.to_numeric(d[c],errors="coerce")
        d=d.dropna().copy()
        if d.duplicated(KEY).any():allout[t]={"status":"STOP_DUPLICATE_KEYS"};continue
        d=d[(d[sre]>=0)&(d[lre]>=0)&(d[sre]+d[lre]>0)&(d.recording_duration>0)&(d.dist_nearest_water_point_m>=0)&(d.dist_nearest_forest_m>=0)].copy()
        d["connectivity"]=d.connectivity.astype(str).str.replace(r"\.0$","",regex=True)
        if not set(d.connectivity.unique()).issubset({"0","1","2"}):allout[t]={"status":"STOP_CONNECTIVITY_LABELS","labels":sorted(d.connectivity.unique())};continue
        d["y"]=d[sre]/(d[sre]+d[lre])
        sup={}
        for g,x in d.groupby("study_region"):
            sup[str(g)]={"hedges":int(x.hedgerow_ID.nunique()),"clusters":int(x.cluster_ID_3km.nunique()),"nights":len(x),"positive_SRE_hedges":int(x.loc[x[sre]>0,"hedgerow_ID"].nunique()),"positive_LRE_hedges":int(x.loc[x[lre]>0,"hedgerow_ID"].nunique()),"connectivity":sorted(x.connectivity.unique())}
        if len(sup)!=3 or any(z["hedges"]<50 or z["clusters"]<5 or min(z["positive_SRE_hedges"],z["positive_LRE_hedges"])<20 for z in sup.values()):
            allout[t]={"status":"STOP_SUPPORT","support":sup};continue
        folds=[]
        for g in sorted(sup):
            tr=d[d.study_region!=g];te=d[d.study_region==g].copy()
            if set(tr.connectivity)!={"0","1","2"}:raise ValueError("training connectivity absent")
            for name,columns in [("N",[]),("B",CAT+NUM),("C",CAT+NUM+["connectivity"])]:
                te[name]=fit(tr,te,columns)
            w=weights(te)
            scores={name:float(np.dot(w,te[name])) for name in ["N","B","C"]}
            te["gain"]=te.C-te.B
            cluster=te.groupby(["cluster_ID_3km","hedgerow_ID"]).gain.mean().groupby(level=0).mean().tolist()
            folds.append({"held_region":g,"scores":scores,"gain":scores["C"]-scores["B"],"cluster_gains":cluster})
        rg=np.random.default_rng(20261202)
        bs=np.mean([rg.choice(a["cluster_gains"],size=(9999,len(a["cluster_gains"])),replace=True).mean(axis=1) for a in folds],axis=0)
        allout[t]={"status":"COMPLETE","support":sup,"folds":folds,"equal_region_gain":float(np.mean([a["gain"] for a in folds])),"conditional_cluster_bootstrap_95":np.quantile(bs,[.025,.975]).tolist()}
    R["fits"]=allout
if __name__=="__main__":
    for k,fn in [("hedgerow",dryad),("swiss_lidar",envidat)]:
        a={"status":"START"};R["sources"][k]=a;save()
        try:fn(a)
        except Exception as e:a.update(status="SOURCE_STOP",error=type(e).__name__+": "+str(e)[:250])
        save()
    if R["sources"]["hedgerow"]["status"]=="BYTES_VERIFIED":
        try:analyze()
        except Exception as e:R["fit_error"]=type(e).__name__+": "+str(e)[:300]
    R["status"]="COMPLETE_AUDIT";save()
    print(json.dumps({"sources":{k:v["status"] for k,v in R["sources"].items()},"fits":{k:v.get("status") for k,v in R.get("fits",{}).items()},"fit_error":R.get("fit_error")}))
