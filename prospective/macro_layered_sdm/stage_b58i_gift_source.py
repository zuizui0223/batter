"""B58I GIFT v3.2 documented plant-height API intake, source-only."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import requests
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
R={"stage":"B58I GIFT source gate","effect_scoring":False,"version":"3.2","timestamp_utc":datetime.now(timezone.utc).isoformat(),"status":"START","pages":[]}
def save():(OUT/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def require(x,m):
    if not bool(x):raise ValueError(m)
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def sha(x):return hashlib.sha256(x).hexdigest()
def get(p,filename,cap=50*1024**2):
    with requests.get("https://gift.uni-goettingen.de/api/extended/index3.2.php",params=p,timeout=(15,90),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(1024*1024):
            if c:b.extend(c)
            require(len(b)<=cap,"page size cap")
        a=json.loads(b)
        require(isinstance(a,list),"list response")
        (OUT/filename).write_bytes(b)
        R["pages"].append({"file":filename,"parameters":p,"rows":len(a),"sha256":sha(b),"bytes":len(b)});save()
        return a
def main():
    raw=(ROOT/"b58f.zip").read_bytes();require(sha(raw)=="467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e","B58F source hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,"B58F CRC")
        n=[p for p in z.namelist() if p.endswith("plant_name_resolution.csv")];require(len(n)==1,"unique name member")
        P=pd.read_csv(io.BytesIO(z.read(n[0])),dtype=str,keep_default_na=False)
        n=[p for p in z.namelist() if p.endswith("resource_source_ledger.csv")];require(len(n)==1,"unique ledger")
        L=pd.read_csv(io.BytesIO(z.read(n[0])),dtype=str,keep_default_na=False)
    P=P[P.status=="matched"];require(P.accepted_id.nunique()==367,"accepted roster")
    alias={}
    for p in P.itertuples():
        for n in {norm(p.accepted_name),norm(p.input_plant)}:alias.setdefault(n,set()).add(p.accepted_id)
    lookup={k:next(iter(v)) for k,v in alias.items() if len(v)==1}
    R["status"]="METADATA";save();meta=pd.DataFrame(get({"query":"traits_meta"},"metadata.json"))
    h=meta[meta.Lvl3.astype(str).eq("1.6.2")]
    require(len(h)==1 and h.Trait2.iloc[0]=="Plant_height_max" and h.Units.iloc[0]=="m" and h.type.iloc[0]=="numeric","height trait semantics")
    count=int(h["count"].iloc[0]);R["metadata_height"]=h.iloc[0].to_dict();require(0<count<200000,"metadata count bound")
    rows=[]
    R["status"]="TRAITS";save()
    for off in range(0,10000*((count+9999)//10000),10000):
        a=get({"query":"traits","traitid":"1.6.2","biasref":0,"biasderiv":0,"startat":off},f"height_{off}.json")
        require(len(a)<=10000,"trait page size");rows.extend(a)
        if len(a)<10000:break
    T=pd.DataFrame(rows)
    require({"work_ID","trait_value","n","coeff_var","references"}<=set(T.columns) and len(T)>0,"height schema")
    T["work_ID"]=T.work_ID.astype(str);require(T.work_ID.is_unique,"unique aggregated trait")
    T["height_m"]=pd.to_numeric(T.trait_value,errors="coerce")
    ids=set(T.work_ID);sp=[];all_ids=set()
    R["status"]="SPECIES";save()
    # Published GIFT_species retrieves six pages of 100000; preserve full metadata.
    for off in range(0,600000,100000):
        a=get({"query":"species","startat":off},f"species_{off}.json")
        require(len(a)<=100000,"species page size")
        if not a:break
        q=pd.DataFrame(a);require({"work_ID","work_species"}<=set(q),"species schema")
        q["work_ID"]=q.work_ID.astype(str);require(q.work_ID.is_unique and not set(q.work_ID)&all_ids,"unique species pages")
        all_ids.update(q.work_ID);q["name_key"]=q.work_species.map(norm)
        sp.append(q[q.name_key.isin(lookup)].copy())
        if len(a)<100000:break
    require(ids<=all_ids,"all trait IDs join species roster")
    p=pd.concat(sp,ignore_index=True);p["accepted_id"]=p.name_key.map(lookup)
    M=p.merge(T,on="work_ID",how="inner",validate="one_to_one")
    M=M[np.isfinite(M.height_m)&(M.height_m>0)].copy()
    # If different work_IDs resolve to one WCVP ID, quarantine rather than choose height.
    f=M.groupby("accepted_id").work_ID.nunique();bad=set(f[f>1].index)
    Q=M[~M.accepted_id.isin(bad)].copy()
    Q.to_csv(OUT/"gift_resource_heights.csv",index=False)
    M.to_csv(OUT/"gift_resource_all_candidates.csv",index=False)
    counts={}
    for typ,g in L[L.status=="matched"].groupby("Interaction"):
        plants=set(g.accepted_id);counts[typ]={"plants":len(plants),"height_plants":len(plants&set(Q.accepted_id))}
    R.update(status="PASS",total_height_rows=len(T),species_roster=len(all_ids),resource_height_plants=Q.accepted_id.nunique(),
             ambiguous_resource_ids=sorted(bad),mode_coverage=counts,limits="GIFT aggregated maximum vegetative height; not measured fruit/flower position or individual tree height.")
    save()
    print("B58I_GIFT",json.dumps({k:v for k,v in R.items() if k!="pages"},default=str),flush=True)
try:main()
except Exception as e:
    R["failed_at"]=R["status"];R["status"]="SOURCE_STOP";R["error_type"]=type(e).__name__
    if isinstance(e,requests.HTTPError) and e.response is not None:R["http_status"]=e.response.status_code
    elif isinstance(e,ValueError):R["validation"]=str(e)[:200]
    save();print("B58I_GIFT_STOP",R["failed_at"],R["error_type"],R.get("http_status"),R.get("validation"),flush=True)
