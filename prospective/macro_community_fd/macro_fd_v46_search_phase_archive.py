"""V46 fixed public search-phase source audit, aggregate only."""
from pathlib import Path
from collections import Counter
import hashlib,io,json,re,zipfile
import numpy as np,pandas as pd,requests
OUT=Path("macro_fd_v46_result.json")
SOURCES={"mexican_calls":(4979853,"Data-All-Classifiers.xlsx","f1e690be01a8d7ec79f3734e871158bf"),"sonozotz":(3877572,"Metadata_Sonozotz.xlsx","9b5e714992197976aae4d376fa01b9cd")}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V46_STAGE",o["status"],flush=True)
def key(s):return re.sub(r"[^a-z0-9]","",str(s).casefold())
def column(d,opts):
    x=[c for c in d if key(c) in opts];return x[0] if len(x)==1 else None
def text(x):return x.astype(str).str.strip()
def missing(x):return text(x).str.casefold().isin(["","na","n/a","nan","none","null","unknown","not available"])
def norm(s):return "_".join(str(s).strip().casefold().replace("_"," ").split())
def fetch(url,cap,r):
    assert url.startswith("https://zenodo.org/")
    with requests.get(url,stream=True,timeout=(20,90)) as a:
        r["http"]=a.status_code
        a.raise_for_status();b=bytearray()
        for z in a.iter_content(65536):
            b.extend(z)
            if len(b)>cap:raise ValueError("byte cap")
    r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=hashlib.md5(b).hexdigest());return bytes(b)
def names(d):
    return {k:column(d,v) for k,v in {
        "individual":{"individualid","individual","individualnumber","batid","bat","idindividual"},
        "recording":{"recordingid","recording","recordingnumber","sequenceid","sequence","sequencenumber","fileid","filename","file","wavfile","soundfile","sampleid"},
        "species":{"species","scientificname","speciesname","binomial","taxon","taxonname","spp","sp"},
        "genus":{"genus"},"family":{"family"},
        "technique":{"recordingtechnique","recordingmethod","recordingmode","method","technique"},
        "environment":{"recordingenvironment","environment","habitat","recordinghabitat"},
        "height":{"flightheightm","flightheight"},
        "date":{"date","recordingdate","day"},"month":{"month"},"year":{"year"},
        "locality":{"locality","site","recordingsite","localityname"},"state":{"state"},"municipality":{"municipality"},
        "fold":{"fold"},"duration":{"duration","callduration","durationms","dur","calldurationms"},
        "peak":{"peakfrequency","peakfrequencykhz","callpeakfrequency","pf","fmaxe","freqmaxe","frequencyofmaximumenergy","maxenergyfrequency"},
    }.items()}
def sheet_profile(d):
    r={"rows":len(d),"columns":[str(c) for c in d],"exact_duplicate_rows":int(d.duplicated().sum()),"fields":names(d)}
    r["missing_counts"]={str(c):int(missing(d[c]).sum()) for c in d}
    for k,c in r["fields"].items():
        if c:
            x=text(d[c]);v=x.loc[~missing(x)]
            r[k+"_unique_nonmissing"]=int(v.nunique())
            if k in ("environment","technique","fold","family") and v.nunique()<=100:
                r[k+"_counts"]=v.value_counts().astype(int).to_dict()
    r["candidate_acoustic_columns"]=[str(c) for c in d if re.search(r"freq|durat|dur$|bandwidth|slope|fmax|fmin|freq|period|interval",str(c),re.I)]
    return r
def sonozotz(d,r):
    f=r["fields"];essential=["individual","recording","species","genus","technique","environment","height","date","month","year","locality"]
    if not all(f[k] is not None for k in essential):return {"status":"UNRESOLVED_SCHEMA"}
    a=pd.DataFrame({k:text(d[c]) for k,c in f.items() if c is not None})
    a["species_key"]=(a.genus+" "+a.species).map(norm)
    a["exact"]=a.species_key.str.fullmatch(r"[a-z][a-z-]+_[a-z][a-z-]+")&~a.species.str.casefold().isin(["sp","spp","cf","aff","unknown","indet"])
    valid=~missing(a.individual)&~missing(a.recording)&a.exact
    x=a.loc[valid].copy()
    s={"status":"COMPLETE_CONTEXT_CENSUS","valid_records":len(x),"unique_recording_ids":int(x.recording.nunique()),"individual_ids":int(x.individual.nunique()),"species":int(x.species_key.nunique()),"duplicated_recording_id_rows":int(x.recording.duplicated(keep=False).sum()),"individual_ids_with_multiple_species":int(x.groupby("individual").species_key.nunique().gt(1).sum())}
    s["environment_counts"]=x.environment.value_counts().astype(int).to_dict()
    s["technique_counts"]=x.technique.value_counts().astype(int).to_dict()
    s["technique_environment_records"]=[{"technique":str(k[0]),"environment":str(k[1]),"records":len(v),"individuals":int(v.individual.nunique()),"species":int(v.species_key.nunique())} for k,v in x.groupby(["technique","environment"],sort=True)]
    # Exact documented English context labels only; no guessed mapping.
    x["ctx"]=x.environment.str.casefold().str.strip()
    envs=["open","closed","edge"]
    known=x[x.ctx.isin(envs)]
    k=["individual","species_key","technique","date","month","year","locality"]
    same=known.loc[~known[k].apply(missing).any(axis=1)].copy()
    ids=set(x.groupby("individual").species_key.nunique().loc[lambda v:v>1].index)
    same=same.loc[~same.individual.isin(ids)]
    s["cross_context_pairs"]={}
    for i,j in [("open","closed"),("open","edge"),("edge","closed")]:
        def count(g):
            keys=[v for _,v in g.groupby(k,sort=False) if {i,j}<=set(v.ctx)]
            return {"matched_contexts":len(keys),"individuals":len({str(v.individual.iloc[0]) for v in keys}),"species":len({str(v.species_key.iloc[0]) for v in keys})}
        s["cross_context_pairs"][i+"|"+j]=count(same)
    h=pd.to_numeric(x.height.str.replace(",",".",regex=False),errors="coerce")
    ok=np.isfinite(h)&h.ge(0)&h.ne(9999)
    s["height"]={"sentinel_9999":int(h.eq(9999).sum()),"valid_nonnegative_non_sentinel":int(ok.sum()),"missing_or_invalid":int((~ok&h.ne(9999)).sum()),"quantiles":np.quantile(h[ok],[0,.25,.5,.75,1]).tolist() if ok.any() else None}
    s["height_by_technique"]=[{"technique":str(k),"records":len(v),"valid_height_records":int(ok.loc[v.index].sum()),"height_quantiles":np.quantile(h.loc[v.index][ok.loc[v.index]],[0,.25,.5,.75,1]).tolist() if ok.loc[v.index].any() else None} for k,v in x.groupby("technique")]
    s["actual_acoustic_fields_present"]=bool(r["fields"]["duration"] and r["fields"]["peak"])
    return s
def main():
    o={"status":"START","sources":{},"limits":["source admission only","recording protocol height is not free-living height","separate archives not joined","no individual identifiers or raw observations exported"]}
    for label,(rid,fn,md) in SOURCES.items():
        r={"status":"START","record":rid,"filename":fn};o["sources"][label]=r
        try:
            cat=json.loads(fetch(f"https://zenodo.org/api/records/{rid}",4*1024**2,r.setdefault("catalog",{})))
            assert int(cat["id"])==rid
            r["title"]=cat["metadata"]["title"];r["doi"]=cat["doi"];r["license"]=cat["metadata"].get("license");r["access"]=cat.get("access",{})
            f=[x for x in cat["files"] if x["key"]==fn];assert len(f)==1;f=f[0]
            assert f["checksum"]=="md5:"+md and f["size"]<=25*1024**2
            raw=fetch(f["links"].get("content") or f["links"]["self"],25*1024**2,r.setdefault("file_receipt",{}))
            assert len(raw)==int(f["size"]) and hashlib.md5(raw).hexdigest()==md
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                assert z.testzip() is None and sum(x.file_size for x in z.infolist())<=250*1024**2
            book=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl");r["sheet_names"]=book.sheet_names;r["sheets"]={}
            for name in book.sheet_names:
                d=book.parse(name,dtype=str,keep_default_na=False)
                t=sheet_profile(d);r["sheets"][name]=t
                if label=="sonozotz":t["context_support"]=sonozotz(d,t)
            r["status"]="COMPLETE_SCHEMA_AUDIT"
        except Exception as e:
            r["status"]="STOP";r["error_type"]=type(e).__name__
            if isinstance(e,(AssertionError,ValueError,KeyError)):r["validation"]=str(e)[:180]
        o["status"]="AUDIT_"+label;save(o)
        print("V46_SOURCE",label,json.dumps(r,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
    o["status"]="COMPLETE_SOURCE_AUDIT";save(o)
if __name__=="__main__":main()
