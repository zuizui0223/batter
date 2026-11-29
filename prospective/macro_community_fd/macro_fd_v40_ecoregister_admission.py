"""V40 bounded independent empirical assemblage source admission; no fit."""
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
import collections as C,hashlib,io,json,os,re
import numpy as np,pandas as pd
import macro_fd_v38_biotime_admission as b
from macro_fd_v19_acoustic_sources import get,api
from macro_fd_v34_global_sensory_geography import source as acoustic
from macro_fd_v4_global_ranges import wing
OUT=Path("macro_fd_v40_result.json")
DOI="10.5061/dryad.zw3r228gw"
BASE="https://datadryad.org"
NAMES=["README.md","bat_register.txt","bat_samples.txt","bat_species.txt","bat_references.txt"]
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V40_STAGE",o["status"],flush=True)
def href(obj,key):
    h=obj.get("_links",{}).get(key,{}).get("href")
    if not h:raise ValueError("missing official catalog link "+key)
    u=urljoin(BASE,h)
    assert urlparse(u).scheme=="https" and urlparse(u).netloc=="datadryad.org"
    return u
def key(s):return re.sub("[^a-z0-9]","",str(s).lower())
def table(raw):
    for enc in ("utf-8-sig","cp1252"):
        try:s=raw.decode(enc)
        except UnicodeError:continue
        for sep in ("\t",",",";"):
            try:
                import csv
                rows=list(csv.reader(io.StringIO(s),delimiter=sep))
                rows=[r for r in rows if any(v.strip() for v in r)]
                if len(rows)<2 or len(rows[0])<2 or len(set(rows[0]))!=len(rows[0]):continue
                if not all(len(r)==len(rows[0]) for r in rows):continue
                d=pd.DataFrame(rows[1:],columns=[c.strip() for c in rows[0]])
                if not d.columns.is_unique:continue
                return d,repr(sep)
            except (csv.Error,ValueError):continue
    raise ValueError("unresolved exact table schema")
def column(d,opts):
    c=[k for k in d if key(k) in opts]
    return c[0] if len(c)==1 else None
def main():
    o={"status":"START","doi":DOI,"stage":"new empirical spatial assemblage source admission","files":{},"limits":["no ecological fit","candidate published compilation, not established independent studies","no raw records exported"]}
    try:
        catalog=api(BASE+"/api/v2/datasets/"+quote("doi:"+DOI,safe=""),o,"dataset")
        assert catalog.get("identifier") in ("doi:"+DOI,DOI)
        if "stash:version" in catalog.get("_links",{}):
            ver=api(href(catalog,"stash:version"),o,"version")
        else:
            versions=api(href(catalog,"stash:versions"),o,"versions")
            a=versions.get("_embedded",{}).get("stash:versions",[])
            ver=max(a,key=lambda v:int(v.get("versionNumber",v.get("id",0))))
        o["version"]={k:ver.get(k) for k in ("versionNumber","id","publicationDate","license") if k in ver}
        inventory=api(href(ver,"stash:files"),o,"file_inventory")
        files=inventory.get("_embedded",{}).get("stash:files",[])
        o["inventory"]=[{k:f.get(k) for k in ("path","size","digest","digestType")} for f in files]
        o["status"]="CATALOG_VERIFIED";save(o)
        tabs={}
        for name in NAMES:
            r={};o["files"][name]=r
            try:
                match=[f for f in files if Path(f.get("path","")).name==name]
                assert len(match)==1
                f=match[0]
                raw=get(href(f,"stash:download"),2*1024**2,r,"download",int(f["size"]))
                h=f.get("digest");dt=str(f.get("digestType","")).lower().replace("-","")
                if h and dt in ("md5","sha1","sha256"):assert hashlib.new(dt,raw).hexdigest()==h
                if name.endswith(".txt"):
                    d,sep=table(raw);tabs[name]=d
                    r["rows"]=len(d);r["columns"]=d.columns.tolist();r["delimiter"]=sep
                    r["candidate_key_counts"]={k:{"unique":int(d[k].nunique()),"empty":int(d[k].str.strip().eq("").sum())} for k in d if re.search(r"(sample|species|reference|record).*(no|num|id)$",key(k))}
                else:
                    txt=raw.decode("utf-8-sig",errors="strict")
                    r["documentation_flags"]={s:bool(re.search(s,txt,re.I)) for s in ["abundance","mist.?net","acoustic","sampling effort","capture","sample no","species no","reference no","disturbance"]}
                r["status"]="VERIFIED"
            except Exception as e:
                r["status"]="STOP";r["error_type"]=type(e).__name__
                if isinstance(e,ValueError):r["error"]=str(e)[:200]
            save(o)
        if not all(o["files"][name]["status"]=="VERIFIED" for name in NAMES):
            o["status"]="SOURCE_OR_SCHEMA_STOP";save(o);return
        b.TMP.mkdir(exist_ok=True)
        joint,ranges=b.roster(o)
        aa=acoustic(o);ww=wing(o);joint2=set(aa.index)&set(ww.index)&ranges
        assert len(joint2)==161
        d=tabs["bat_species.txt"]
        name=column(d,{"species","scientificname","binomial","speciesname","taxon","taxonname"})
        if not name:
            g=column(d,{"genus"});s=column(d,{"specificepithet","specificname","speciesepithet"})
            if g and s:vals=(d[g]+" "+d[s]).map(b.norm);name=g+" + "+s
            else:vals=None
        else:vals=d[name].map(b.norm)
        if vals is None:
            o["status"]="TAXON_SCHEMA_REVIEW";save(o);return
        exact=vals.str.fullmatch(r"[a-z]+_[a-z-]+")&~vals.str.split("_").str[-1].isin(["sp","spp","cf","aff","unknown","indet"])
        names=set(vals[exact]);o["species_census"]={"name_field":name,"exact_labels":len(names),"joint_four":len(names&joint),"joint_wing_acoustic":len(names&joint2),"range":len(names&ranges),"wing":len(names&set(ww.index)),"acoustic":len(names&set(aa.index))}
        # The README and source protocol must be interpreted before any site eligibility.
        # No positive occurrence, sample grain or effort inferred from uncertain fields.
        o["status"]="COMPLETE_SCHEMA_CENSUS_PENDING_METHOD_REVIEW";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):o["error"]=str(e)[:180]
        save(o)
if __name__=="__main__":main()
