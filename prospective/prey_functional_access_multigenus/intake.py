"""B2 source admission. No ecological slope, frequency inference, or missing-as-zero."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode, quote, urlparse
import io, json, hashlib, re, sys, zipfile, xml.etree.ElementTree as ET
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access"))
from intake import get, checksum, schema

OUT=Path("prey-multigenus-intake")
ROSTER=["Eptesicus serotinus","Myotis nattereri","Myotis myotis","Myotis daubentonii",
"Myotis emarginatus","Vespertilio murinus","Rhinolophus hipposideros","Rhinolophus ferrumequinum",
"Pipistrellus kuhlii","Pipistrellus nathusii","Plecotus auritus","Nyctalus leisleri","Nyctalus noctula","Myotis mystacinus"]
PINS={"micro":"30b1d67ce2821c63ac8c74bc5efcfcc9a543e1cfa2efcffef8313113ef7e01a2","macro":"a9a5f5ac7862ae9a9bc4ac1e8dbd8bc61440a701211b0545475468c70aa1cced"}

def unique_binomials():
    b,_,_=get("https://data-package.ceh.ac.uk/data/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip")
    allnames=set()
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for k,h in PINS.items():
            n="data/"+k+"moth_traits_landspaes_2023.csv"
            assert z.getinfo(n).file_size<1000000
            v=z.read(n)
            assert hashlib.sha256(v).hexdigest()==h
            d=pd.read_csv(io.BytesIO(v),encoding="cp1252",dtype=str)
            allnames.update(d.Scientific_name.str.strip())
    assert len(allnames)==1013
    return allnames

def extract_docx(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        info=z.getinfo("word/document.xml")
        if info.file_size>2*1024*1024: raise ValueError("docx XML cap")
        root=ET.fromstring(z.read(info))
    ns="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    paras=["".join(x.text or "" for x in p.iter(ns+"t")) for p in root.iter(ns+"p")]
    return "\n".join(paras)

def zip_inventory(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        if sum(x.file_size for x in z.infolist())>24*1024*1024: raise ValueError("archive expansion cap")
        rows=[]
        for x in z.infolist():
            n=x.filename
            r={"name":n,"size":x.file_size}
            if n.lower().endswith((".xlsx",".csv",".tab",".tsv")):
                v=z.read(x);r.update(checksum(v))
                try:r["schema"]=schema(v,n)
                except Exception as e:r["schema_error"]=str(e)
            elif n.lower().endswith((".docx",".txt",".md")):
                v=z.read(x);r.update(checksum(v))
                try:
                    t=extract_docx(v) if n.lower().endswith(".docx") else v.decode("utf-8")
                    # Include only relevant excerpts (bounded) and adjacent paragraphs.
                    l=t.splitlines()
                    ix={j for i,s in enumerate(l) if re.search(r"blank|absen|missing|nocturnal|diurnal|LandSpAES_record|forewing|activity period|presence",s,re.I)
                        for j in range(max(0,i-1),min(len(l),i+2))}
                    r["relevant_excerpts"]="\n".join(l[j] for j in sorted(ix))[:18000]
                except Exception as e:r["text_error"]=str(e)
            rows.append(r)
    return rows

def codebook():
    url="https://data-package.ceh.ac.uk/sd/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip"
    b,final,_=get(url)
    return {"url":final,**checksum(b),"members":zip_inventory(b)}

def walk_files(obj):
    if isinstance(obj,dict):
        if isinstance(obj.get("path"),str) and "size" in obj: yield obj
        for x in obj.values(): yield from walk_files(x)
    elif isinstance(obj,list):
        for x in obj: yield from walk_files(x)

def biostudies(acc):
    base="https://www.ebi.ac.uk/biostudies/api/v1/studies/"+acc
    b,_,_=get(base,2*1024*1024);j=json.loads(b)
    inf,_,_=get(base+"/info",2*1024*1024);info=json.loads(inf)
    files={x["path"]:x for x in walk_files(j)}
    ftp=info.get("ftpLink","")
    u=urlparse(ftp)
    if u.scheme not in ("ftp","https") or u.netloc!="ftp.ebi.ac.uk": raise ValueError("unrecognized published file root")
    root="https://"+u.netloc+u.path.rstrip("/")+"/Files/"
    out=[]
    for name,f in sorted(files.items()):
        r={"name":name,"size":f.get("size"),"type":f.get("type")}
        if name.lower().endswith((".csv",".tsv",".xlsx",".xls",".txt",".tab",".zip")) and ".." not in Path(name).parts:
            try:
                size=int(f.get("size",0))
                if 0<size<=12*1024*1024 and len([x for x in out if "sha256" in x])<8:
                    v,url,_=get(root+quote(name,safe="/"))
                    r.update({"url":url,**checksum(v)})
                    if name.lower().endswith(".zip"):
                        r["members"]=zip_inventory(v)
                    else:
                        r["schema"]=schema(v,name)
            except Exception as e:r["error"]=str(e)[:600]
        out.append(r)
    return {"accession":acc,"metadata":checksum(b),"root":root,"files":out}

def globi():
    moth=unique_binomials()
    fields=["source_taxon_name","target_taxon_name","target_taxon_path","interaction_type","study_citation","study_external_id","study_source_citation"]
    params=[("sourceTaxon",s) for s in ROSTER]+[("targetTaxon","Lepidoptera"),("interactionType","eats"),("interactionType","preysOn")]+[("field",s) for s in fields]+[("type","csv"),("includeObservations","t"),("limit","10000")]
    url="https://api.globalbioticinteractions.org/interaction?"+urlencode(params)
    b,final,_=get(url)
    d=pd.read_csv(io.BytesIO(b),dtype=str)
    # Header labels are checked against the documented field names, not inferred.
    if not set(fields).issubset(d.columns):
        return {"status":"STOP_SCHEMA","url":final,**checksum(b),"columns":list(d.columns),"rows":len(d)}
    d=d.fillna("")
    d=d[d.source_taxon_name.isin(ROSTER)&d.study_citation.str.strip().ne("")].copy()
    d=d[d.target_taxon_path.str.contains(r"(?i)(?:^|[|;])\s*Lepidoptera\s*(?:[|;]|$)",regex=True)|d.target_taxon_name.isin(moth)].copy()
    d["match"]=d.target_taxon_name.isin(moth)
    d=d.drop_duplicates(["source_taxon_name","target_taxon_name","study_citation"])
    groups=[]
    for sp in ROSTER:
        sub=d[d.source_taxon_name.eq(sp)]
        ms=sub[sub.match]
        groups.append({"predator":sp,"links":len(sub),"cited_studies":sub.study_citation.nunique(),
                       "matched_unique_moths":ms.target_taxon_name.nunique(),"matched_study_links":len(ms),
                       "matched_studies":ms.study_citation.nunique()})
    # Store link names and citations only, not underlying individual records.
    keep=d[["source_taxon_name","target_taxon_name","study_citation","study_external_id","study_source_citation","match"]]
    keep.to_csv(OUT/"globi_cited_links.csv",index=False)
    return {"url":final,**checksum(b),"rows":len(pd.read_csv(io.BytesIO(b))),"limit":10000,
            "groups":groups,"sources":[{"citation":k,"links":len(v),"predators":v.source_taxon_name.nunique(),
                "matched_moths":v.loc[v.match,"target_taxon_name"].nunique()} for k,v in d.groupby("study_citation")],
            "interpretation":"cited links only; not standardized diet incidences"}

SOURCES={"eidc_codebook":codebook,"mata_biostudies":lambda:biostudies("S-BSST634"),
         "madeira_biostudies":lambda:biostudies("S-EPMC11130527"),"globi_link_support":globi}
def run(k):
    try:
        r=SOURCES[k]()
        return k,{"status":r.get("status","ACQUIRED"),"receipt":r}
    except Exception as ex:return k,{"status":"STOP_SOURCE","error":str(ex)[:1000]}
if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        result=dict(pool.map(run,SOURCES))
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,default=str))
    # Avoid giant schemas/source citations in public job logs; full receipts retained.
    for k,v in result.items():
        r=v.get("receipt",{})
        if k=="globi_link_support":
            r={x:y for x,y in r.items() if x!="sources"}
        print(k,json.dumps({"status":v["status"],"error":v.get("error"),"receipt":r},ensure_ascii=False,default=str)[:22000],flush=True)
