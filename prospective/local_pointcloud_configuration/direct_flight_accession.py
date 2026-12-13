"""Bounded public source acquisition. No performance fitting."""
import csv, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse
import requests
import h5py
from scipy.io import whosmat, loadmat
from openpyxl import load_workbook

HERE=Path(__file__).resolve().parent
M=json.loads((HERE/"direct_flight_source_manifest.json").read_text())
OUT=Path("direct_flight_accession_output"); OUT.mkdir(exist_ok=True)
R={"status":"START","sources":{},"scope":"source inventory only; tasks not pooled; no MND or digit model"}
S=requests.Session()
S.headers["User-Agent"]="Public scientific source accession (bounded data audit)"
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    short={}
    for k,v in R["sources"].items():
        short[k]={a:b for a,b in v.items() if a not in ("files","members")}
        if "files" in v:
            short[k]["file_count"]=len(v["files"])
            short[k]["file_receipts"]=[{a:x.get(a) for a in ("path","size","sha256","format")} for x in v["files"]]
            if v["files"]:short[k]["example_schema"]=v["files"][0]
        if "members" in v:
            short[k]["member_paths"]=[{"path":m["path"],"size":m["size"],"members":[s["path"] for s in m.get("members",[])],"sheets":m.get("sheets")} for m in v["members"]]
    print("DIRECT_FLIGHT "+json.dumps({"status":R["status"],"sources":short},allow_nan=False),flush=True)
def get(url,cap=20_000_000):
    with S.get(url,stream=True,timeout=(20,60)) as x:
        x.raise_for_status()
        b=bytearray()
        for c in x.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError("byte cap")
        return bytes(b)
def meta(url):return json.loads(get(url,5_000_000))
def sha(b):return hashlib.sha256(b).hexdigest()
def walkzip(b,depth=0,budget=None):
    if budget is None:budget=[100_000_000]
    assert depth<=2
    out=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for f in z.infolist():
            if f.is_dir():continue
            budget[0]-=f.file_size
            if budget[0]<0:raise ValueError("expanded cap")
            v=z.read(f)
            row={"path":f.filename,"size":len(v),"sha256":sha(v)}
            ext=Path(f.filename).suffix.lower()
            if ext==".zip" and depth<2:row["members"]=walkzip(v,depth+1,budget)
            elif ext==".mat":
                try:row["mat_variables"]=[{"name":n,"shape":list(s),"type":t} for n,s,t in whosmat(io.BytesIO(v))]
                except Exception as e:row["schema_stop"]=str(e)[:160]
            elif ext==".xlsx":
                w=load_workbook(io.BytesIO(v),read_only=True,data_only=True)
                row["sheets"]=[{"sheet":s.title,"rows":s.max_row,"cols":s.max_column,"first_row":[str(x)[:150] for x in next(s.values,())][:25]} for s in w.worksheets]
                w.close()
            elif ext in (".txt",".csv",".dat",".tsv") and len(v)<5_000_000:
                t=v.decode("utf-8",errors="replace")
                row["text_lines"]=len(t.splitlines())
                row["first_lines"]=[x[:300] for x in t.splitlines()[:3]]
            out.append(row)
    return out
def save_bytes(name,b):
    p=OUT/name
    p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
def tunnel():
    r={"tree":M["tree"],"files":[]}
    R["sources"]["Eveland2026"]=r
    prefix="https://raw.githubusercontent.com/00keveland/Tunnel_2026/"+M["tree"]+"/"
    for x in M["files"]:
        b=get(prefix+quote(x["path"],safe="/"),1_000_000)
        assert len(b)==x["size"]
        assert hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()==x["sha"]
        q={"path":x["path"],"size":len(b),"sha256":sha(b)}
        local=OUT/"tunnel"/Path(x["path"]).name
        save_bytes("tunnel/"+Path(x["path"]).name,b)
        if h5py.is_hdf5(local):
            q["format"]="MATLAB_v7.3_HDF5"
            with h5py.File(local,"r") as f:
                q["variables"]=sorted(k for k in f if not k.startswith("#"))
                schema=[]
                def visit(n,o):
                    if n.startswith("#"):return
                    if isinstance(o,h5py.Dataset):
                        schema.append({"path":n,"shape":list(o.shape),"dtype":str(o.dtype)})
                f.visititems(visit)
                q["dataset_schema"]=schema
                assert schema,"missing HDF datasets"
        else:
            q["format"]="MATLAB_pre7.3"
            q["variables"]=[{"name":n,"shape":list(s),"type":t} for n,s,t in whosmat(io.BytesIO(b))]
            d=loadmat(io.BytesIO(b),simplify_cells=True)
            if isinstance(d.get("RESULTS"),dict):
                q["result_fields"]=sorted(d["RESULTS"])
                q["nested_fields"]={k:sorted(v) for k,v in d["RESULTS"].items() if isinstance(v,dict)}
                q["array_shapes"]={k:list(v.shape) for k,v in d["RESULTS"].items() if hasattr(v,"shape")}
        r["files"].append(q)
        save_bytes("tunnel/"+Path(x["path"]).name,b)
    r["n_trials"]=len(r["files"])
    r["candidate_individual_ids"]=sorted({Path(x["path"]).name.split("_")[0] for x in r["files"]})
    r["exact_name_CT_match"]=[x for x in M["ct_roster"] if x["species"]=="carollia_perspicillata"]
    r["status"]="ACQUIRED_CAROLLIA_ONLY"
def dryad(src):
    name=src["name"];r={"doi":src["doi"],"candidate_species":src["candidate_species"]}
    R["sources"][name]=r
    base="https://datadryad.org"
    def href(x,k):return urljoin(base,x["_links"][k]["href"])
    m=meta(base+"/api/v2/datasets/doi%3A"+quote(src["doi"],safe=""))
    r["title"]=m.get("title")
    vv=meta(href(m,"stash:versions"))["_embedded"]["stash:versions"]
    v=max([v for v in vv if v.get("publicationDate")],key=lambda x:int(x["versionNumber"]))
    r["version"]=v["versionNumber"]
    ff=meta(href(v,"stash:files"))["_embedded"]["stash:files"]
    r["manifest"]=[{k:f.get(k) for k in ("path","size","digest","digestType")} for f in ff]
    assert sum(int(f["size"]) for f in ff)<=20_000_000
    b=get(href(v,"stash:download"),22_000_000)
    r["archive_sha256"]=sha(b)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(f.file_size for f in z.infolist())<=100_000_000
        assert z.testzip() is None
        for f in ff:
            n=f["path"];matches=[x for x in z.namelist() if x==n or x.endswith("/"+n)]
            assert len(matches)==1,(n,matches)
            c=z.read(matches[0]);assert len(c)==int(f["size"])
            if f.get("digest"):
                assert hashlib.new(f["digestType"].replace("-","").lower(),c).hexdigest().lower()==f["digest"].lower()
    r["members"]=walkzip(b)
    save_bytes(name+".zip",b)
    r["exact_name_CT_candidates"]=[x for x in M["ct_roster"] if x["species"] in src["candidate_species"]]
    r["status"]="ACQUIRED_SCHEMA_INVENTORY"
for name,fn in [("Eveland2026",tunnel)]+[(s["name"],lambda s=s:dryad(s)) for s in M["sources"]]:
    try:fn()
    except Exception as e:R["sources"].setdefault(name,{}).update(status="SOURCE_OR_SCHEMA_STOP",error_type=type(e).__name__,error=str(e)[:400])
    save()
R["status"]="ACCESSION_FINISHED";save()
