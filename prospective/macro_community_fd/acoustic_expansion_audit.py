"""Support-only expansion: source retrieval, gap census, exact candidate pair coverage."""
import collections as C, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse
import numpy as np, pandas as pd, requests
from bs4 import BeautifulSoup
import acoustic_sister_census as s
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges, wing
from macro_fd_v10_phylo import tree_source, INDICES
from macro_fd_v19_acoustic_sources import table, norm
OUT=Path("acoustic_expansion_audit.json")
SESSION=requests.Session()
SESSION.headers["User-Agent"]="batter-research-data-audit/1.0 (public published datasets)"
DRYAD="https://datadryad.org"
DNAME="conenna_et_al_2021_trait_data_csv.csv"
DREADME="README.txt"
DHASH={DNAME:"5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023",
DREADME:"270f8c49a35f843e0361ece18fee5bbcb7f65b9f8f31f499cc167cb5864725df"}
FRONT="https://www.frontiersin.org"
DOI="10.3389/fevo.2022.934876"
TITLE="atmospheric humidity affects global variation of bat echolocation via indirect effects"
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("EXPANSION_STAGE",o["status"],flush=True)
def get(url,cap,rec,key):
    assert url.startswith("https://")
    with SESSION.get(url,stream=True,timeout=(15,30)) as r:
        rec[key]={"http":r.status_code,"url":url,"final_host":urlparse(r.url).hostname}
        r.raise_for_status()
        b=bytearray()
        for chunk in r.iter_content(65536):
            b.extend(chunk)
            if len(b)>cap:raise ValueError("download size cap")
    b=bytes(b)
    rec[key].update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=hashlib.md5(b).hexdigest())
    return b
def pos(v):
    x=pd.to_numeric(v,errors="coerce")
    return np.isfinite(x)&x.gt(0)
def bn(x):
    return str(x).strip().casefold().replace("_"," ").split()
def names(x):
    return x.astype(str).map(norm)
def counts(pairs,roster,geo):
    c=C.Counter(geo[p] for p in pairs if set(p)<=roster)
    return {"pairs":sum(c.values()),"allopatric":c["allopatric"],"partial":c["partial"],"sympatric":c["sympatric"]}
def gaps(pairs,roster,geo):
    g={}
    for p in pairs:
        n=2-len(set(p)&roster)
        if n not in g:g[n]=C.Counter()
        g[n][geo[p]]+=1
    return {str(n):{"pairs":sum(v.values()),**dict(v)} for n,v in sorted(g.items())}
def candidate(d,rec,pairs,geo,mapped,ac,w):
    # Inventory only: possible name and trait fields, no source semantic inference.
    d=d.copy()
    d.columns=[str(v) for v in d.columns]
    rec["rows"]=len(d);rec["columns"]=list(d.columns)
    if d.columns.duplicated().any():return
    name_options=[]
    for k in d.columns:
        x=names(d[k])
        valid=x.str.fullmatch(r"[a-z]+_[a-z]+")
        matched=set(x[valid])&mapped
        if len(matched)>=5:
            name_options.append((len(matched),k,x))
    rec["name_candidates"]=[{"column":k,"mapped":n} for n,k,x in sorted(name_options,key=lambda z:(-z[0],z[1]))]
    rec["positive_candidate_fields"]={}
    for _,ncol,nm in name_options:
        for k in d.columns:
            if not re.search(r"freq|peak|fmax|fme|fmaxe|pf$|duration|bandwidth|mass|bodyweight|aspect|wing.?load|^ar$|^wl$|^bm$|forearm",k,re.I):continue
            if not pos(d[k]).any():continue
            r=set(nm[pos(d[k])])&mapped
            rec["positive_candidate_fields"][ncol+" | "+k]={
                "mapped_species":len(r),"new_relative_to_Castro":len(r-ac),
                "candidate_alone":counts(pairs,r,geo),
                "candidate_union_acoustic":counts(pairs,r|ac,geo),
                "candidate_union_joint_if_acoustic":counts(pairs,(r|ac)&w,geo),
                "candidate_union_joint_if_wing":counts(pairs,ac&(r|w),geo)}
def workbook(b,rec,*args):
    if not b.startswith(b"PK"):raise ValueError("not xlsx archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(x.file_size for x in z.infolist())<=100*1024**2
    x=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
    rec["sheets"]={}
    for k in x.sheet_names:
        f={};rec["sheets"][k]=f
        candidate(x.parse(k,dtype=str,keep_default_na=False),f,*args)
        f["note"]="Sheet eligibility and measurement provenance unadjudicated"
def dryad(rec,*args):
    try:
        u=DRYAD+"/dataset/doi:10.5061/dryad.tmpg4f4xm"
        b=get(u,4*1024**2,rec,"landing")
        soup=BeautifulSoup(b,"html.parser")
        links=[]
        for a in soup.select("a[href]"):
            href=urljoin(u,a["href"]);label=" ".join(a.stripped_strings)
            if urlparse(href).hostname!="datadryad.org":continue
            if re.search(r"file_stream|download",href,re.I):
                links.append((label[:200],href))
        rec["public_download_links"]=links[:50]
        for n,sha in DHASH.items():
            hits={h for label,h in links if n in label or n in h}
            if len(hits)!=1:
                rec[n]={"status":"NO_UNIQUE_ADVERTISED_LINK"};continue
            f={};rec[n]=f
            try:
                raw=get(hits.pop(),2*1024**2,f,"download")
                assert hashlib.sha256(raw).hexdigest()==sha,"original hash mismatch"
                if n==DNAME:candidate(table(raw),f,*args)
                else:
                    t=raw.decode("utf-8",errors="replace")
                    f["definition_lines"]=[line[:350] for line in t.splitlines() if re.search(r"imput|FMAXE|frequency|wing|aspect|observ|measur",line,re.I)][:35]
                f["status"]="VERIFIED_ORIGINAL"
            except Exception as e:f["status"]="STOP";f["error"]=type(e).__name__+": "+str(e)[:120]
    except Exception as e:rec["status"]="STOP";rec["error"]=type(e).__name__+": "+str(e)[:120]
def kotila(rec,*args):
    try:
        u=FRONT+"/journals/ecology-and-evolution/articles/"+DOI+"/full"
        b=get(u,12*1024**2,rec,"landing")
        soup=BeautifulSoup(b,"html.parser")
        assert TITLE in soup.get_text(" ",strip=True).casefold()
        links=set()
        for a in soup.select("a[href]"):
            h=urljoin(u,a["href"]);lab=" ".join(a.stripped_strings)
            host=urlparse(h).hostname or ""
            if host in {"www.frontiersin.org","frontiersin.org","public-pages-files-2025.frontiersin.org","public-pages-files-2024.frontiersin.org","frontiersin.figshare.com","figshare.com"} or host.endswith(".frontiersin.org"):
                if re.search(r"\.xlsx(?:$|\?)|\.csv(?:$|\?)|\.zip(?:$|\?)|/file[s]?/|/supplementary-material",h,re.I) and re.search("934876|supplement|data",h+" "+lab,re.I):
                    links.add((lab[:140],h))
        rec["advertised_links"]=sorted(links)[:30]
        for lab,h in sorted(links)[:8]:
            if not re.search(r"\.(xlsx|csv|zip)(?:$|\?)|/files?/",h,re.I):continue
            f={};rec.setdefault("files",{})[h]=f
            try:
                raw=get(h,25*1024**2,f,"download")
                if raw.startswith(b"PK"):
                    with zipfile.ZipFile(io.BytesIO(raw)) as z:
                        if "[Content_Types].xml" in z.namelist():workbook(raw,f,*args)
                        else:
                            assert sum(x.file_size for x in z.infolist())<=100*1024**2
                            f["members"]={}
                            for n in z.namelist():
                                if n.endswith((".xlsx",".csv")):
                                    d={};f["members"][n]=d
                                    if n.endswith(".xlsx"):workbook(z.read(n),d,*args)
                                    else:candidate(table(z.read(n)),d,*args)
                elif ".csv" in h:candidate(table(raw),f,*args)
                else:f["note"]="download not admitted as tabular source"
            except Exception as e:f["error"]=type(e).__name__+": "+str(e)[:120]
        if not rec.get("files"):
            # Public repository index discovery by exact title; don't guess a file URL.
            response=SESSION.post("https://api.figshare.com/v2/articles/search",json={"search_for":TITLE,"limit":20},timeout=(15,30))
            rec["figshare_search_http"]=response.status_code
            if response.ok:
                rec["figshare_title_candidates"]=[{"id":v.get("id"),"title":v.get("title"),"doi":v.get("doi"),"url":v.get("url_public_html")} for v in response.json() if TITLE in str(v.get("title","")).casefold()]
    except Exception as e:rec["status"]="STOP";rec["error"]=type(e).__name__+": "+str(e)[:120]
def euro(rec,pairs,geo,mapped,ac,w):
    try:
        j=json.loads(get("https://api.figshare.com/v2/articles/21777161/versions/2",2*1024**2,rec,"metadata"))
        assert j["doi"]=="10.6084/m9.figshare.21777161.v2"
        rec["files"]={}
        for name in ("04_acoustic_signature.csv","03_morphology.csv","Trait_description.csv"):
            v=[x for x in j["files"] if x["name"]==name];assert len(v)==1
            v=v[0];f={};rec["files"][name]=f
            b=get(v.get("downloadUrl") or v.get("download_url"),3*1024**2,f,"download")
            assert len(b)==v["size"] and hashlib.md5(b).hexdigest()==v["computed_md5"]
            d=table(b)
            if name=="Trait_description.csv":
                f["definitions"]=d[d["Name"].isin(["CallPeakFrequency","BodyMass","AspectRatioIndex","WingLoadingIndex"])].to_dict("records")
                continue
            assert {"verbatimScientificName","verbatimTraitName","verbatimTraitValue","verbatimTraitValueType","verbatimTraitUnit"}<=set(d.columns)
            f["traits"]={}
            for trait in ("CallPeakFrequency","BodyMass","AspectRatioIndex","WingLoadingIndex"):
                t=d[d.verbatimTraitName.eq(trait)].copy()
                if t.empty:continue
                f["traits"][trait]={"rows":len(t),"units":t.verbatimTraitUnit.value_counts().to_dict(),"value_types":t.verbatimTraitValueType.value_counts().to_dict()}
                if "verbatimTraitMethod" in t:f["traits"][trait]["methods"]=t.verbatimTraitMethod.value_counts().to_dict()
                p=set(names(t.verbatimScientificName[pos(t.verbatimTraitValue)]))&mapped
                f["traits"][trait].update(mapped_positive=len(p),candidate_alone=counts(pairs,p,geo),candidate_union_acoustic=counts(pairs,p|ac,geo),candidate_joint_if_acoustic=counts(pairs,(p|ac)&w,geo),candidate_joint_if_wing_index=counts(pairs,ac&(p|w),geo))
    except Exception as e:rec["status"]="STOP";rec["error"]=type(e).__name__+": "+str(e)[:120]
def main():
    o={"stage":"acoustic and wing source expansion support audit","status":"START","limits":["candidate coverage only; no trait outcomes; no new traits admitted","exact names, no imputation or taxonomic substitutions"]}
    try:
        a=source(o);ns,X,*_=read_ranges(o);w=wing(o)
        mapped=set(ns);ac=mapped&set(a.index);wn=mapped&set(w.index)
        trees=tree_source(o);assert o["tree_source"]["release_sha256"]=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
        c=C.Counter()
        for t in trees:
            tips,ch=s.full_cherries(t)
            assert len(tips)==5831 and mapped<=tips
            c.update(p for p in ch if set(p)<=mapped)
        pairs={p for p,n in c.items() if n>=s.MIN_STABILITY}
        ix={n:i for i,n in enumerate(ns)}
        geo={p:s.geography(X[ix[p[0]]],X[ix[p[1]]])[0] for p in pairs}
        assert (len(pairs),counts(pairs,ac,geo)["pairs"],counts(pairs,ac&wn,geo)["pairs"])==(158,14,3)
        o["gap_census"]={k:gaps(pairs,v,geo) for k,v in {"acoustic":ac,"wing":wn,"joint":ac&wn}.items()}
        o["joint_missing_species_trait_slots"]={}
        for p in pairs:
            if set(p)<=ac&wn:continue
            n=(2-len(set(p)&ac),2-len(set(p)&wn))
            key=f"acoustic_missing_{n[0]}_wing_missing_{n[1]}"
            o["joint_missing_species_trait_slots"][key]=o["joint_missing_species_trait_slots"].get(key,0)+1
        o["status"]="BASELINE_REPLAYED";save(o)
        print("EXPANSION_GAPS",json.dumps({"gaps":o["gap_census"],"slots":o["joint_missing_species_trait_slots"]}),flush=True)
        o["sources"]={}
        args=(pairs,geo,mapped,ac,wn)
        for key,fun in (("conenna",dryad),("kotila",kotila),("eurobatrait",euro)):
            rec={};o["sources"][key]=rec
            fun(rec,*args);o["status"]="SOURCE_"+key;save(o)
        o["status"]="COMPLETE_CANDIDATE_AUDIT";save(o)
        print("EXPANSION_SOURCE_SUMMARY",json.dumps(o["sources"],allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
