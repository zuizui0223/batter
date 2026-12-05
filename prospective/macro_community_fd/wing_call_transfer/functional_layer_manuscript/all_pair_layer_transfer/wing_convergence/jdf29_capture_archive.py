"""JDF29-E2: acquire and audit exact Dryad original archives, no ecological fit."""
import urllib.request,urllib.parse,hashlib,zipfile,io,json,csv,re,collections,math
from pathlib import Path
from openpyxl import load_workbook
OUT=Path("jdf29_capture_archive");OUT.mkdir(exist_ok=True)
HERE=Path(__file__).resolve().parent
roster={r["species"] for r in json.loads((HERE/"JDF29_INPUT_20261205.json").read_text())["traits"]}
base="https://datadryad.org"
sha=lambda b:hashlib.sha256(b).hexdigest()
norm=lambda s:"_".join(str(s).strip().casefold().split())
rx=re.compile(r"height|layer|strat|canopy|understor|subcanopy|net|trap|effort|station|plot|transect|site|location|habitat|veg|foliage|lidar|coord|lat|lon|date|time|species|taxon|count|individual|abundance|pais|local|altura|estrato|captura",re.I)
def fetch(r,key,url,cap):
    rec={"url":url};r.setdefault("requests",{})[key]=rec
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public-data verification","Accept":"*/*"}),timeout=60) as f:
            b=f.read(cap+1)
            if len(b)>cap:raise ValueError("bounded file size exceeded")
            rec.update(http=f.status,bytes=len(b),sha256=sha(b));return b
    except Exception as e:
        rec["error"]=type(e).__name__+": "+str(e)[:200]
        return b""
def obj(r,k,url):
    b=fetch(r,k,url,4*1024**2);return json.loads(b) if b else {}
def href(j,k):
    u=j.get("_links",{}).get(k,{}).get("href","")
    return urllib.parse.urljoin(base,u) if u else ""
def safe_summary(vals,allow_values):
    f=collections.Counter(str(v).strip() for v in vals if v is not None and str(v).strip())
    o={"nonempty":sum(f.values()),"unique_nonempty":len(f)}
    if allow_values and len(f)<=60:o["levels"]=dict(f)
    return o
def csv_audit(raw,name):
    text=raw.decode("utf-8-sig")
    dia=csv.Sniffer().sniff(text[:18000],delimiters=",;\t")
    it=csv.DictReader(io.StringIO(text),dialect=dia)
    rr=list(it);h=it.fieldnames
    assert h and not any(None in r for r in rr)
    # Do not emit individual locations, coordinates, identifiers or arbitrary free text.
    keys={c:safe_summary((x[c] for x in rr),bool(re.search(r"species|sonotype|habitat|strat|layer|season|height|sampling.protocol",c,re.I)) and not bool(re.search(r"id|file|remark|name",c,re.I))) for c in h if rx.search(c)}
    result={"rows":len(rr),"columns":h,"key_census":keys,"blank_counts":{c:sum(not str(x[c] or "").strip() for x in rr) for c in h},"exact_species_columns":{}}
    for c in h:
        if re.search(r"species|scientific.?name|binomial|taxon",c,re.I):
            result["exact_species_columns"][c]=dict(collections.Counter(norm(x[c]) for x in rr if norm(x[c]) in roster))
    return result
def excel_audit(raw):
    wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    out={}
    for s in wb:
        rr=[r for r in s.values if any(v is not None and str(v).strip() for v in r)]
        if not rr:out[s.title]={"rows":0};continue
        # Expose only the first few prospective header rows, replacing numeric and date cells by type.
        # Avoid actual record IDs, latitudes, longitudes, dates and cell contents.
        headers=[]
        for row in rr[:5]:
            headers.append([v if isinstance(v,str) and len(v)<100 and rx.search(v) else (type(v).__name__ if v is not None else None) for v in row[:120]])
        h=[str(x).strip() if x is not None else "" for x in rr[0]]
        fields={}
        for i,c in enumerate(h):
            if not c:continue
            vals=[x[i] if i<len(x) else None for x in rr[1:]]
            fields[str(i)+":"+c]=safe_summary(vals,bool(re.search(r"species|habitat|strat|layer|season|height|landscape|country|forest",c,re.I)) and not bool(re.search(r"id|name|remark",c,re.I)))
        # Count exact taxa across all cells (this is not abundance).
        matches=collections.Counter(norm(x) for row in rr for x in row if isinstance(x,str) and norm(x) in roster)
        out[s.title]={"nonempty_rows_including_header":len(rr),"max_columns":max(map(len,rr)),"header":h,"header_candidates_masked":headers,"columns":fields,"exact_roster_text_cell_counts":dict(matches)}
    return out
def audit(doi,label):
    r={"doi":doi,"label":label}
    try:
        m=obj(r,"metadata",base+"/api/v2/datasets/doi%3A"+urllib.parse.quote(doi,safe=""))
        if not m:r["status"]="METADATA_STOP";return r
        r["metadata"]={k:m.get(k) for k in ["title","identifier","publicationDate","license","versionNumber"]}
        u=href(m,"stash:versions");assert u.startswith(base+"/api/")
        vv=obj(r,"versions",u).get("_embedded",{}).get("stash:versions",[])
        vv=[x for x in vv if x.get("versionNumber") is not None and x.get("publicationDate")]
        v=max(vv,key=lambda x:int(x["versionNumber"]))
        vid=v.get("id") or href(v,"self").rsplit("/",1)[-1]
        r["version"]={"id":vid,"number":v["versionNumber"],"publicationDate":v["publicationDate"]}
        u=href(v,"stash:files") or base+"/api/v2/versions/"+str(vid)+"/files"
        assert u.startswith(base+"/api/")
        j=obj(r,"manifest",u);ff=j.get("_embedded",{}).get("stash:files",[])
        assert ff and len(ff)==int(j.get("total",len(ff)))
        r["manifest"]=[{k:f.get(k) for k in ["path","size","digest","digestType"]} for f in ff]
        assert sum(int(x["size"]) for x in ff)<=100*1024**2
        u=href(v,"stash:download") or base+"/api/v2/versions/"+str(vid)+"/download"
        assert u.startswith(base+"/api/")
        b=fetch(r,"archive",u,65*1024**2)
        if not zipfile.is_zipfile(io.BytesIO(b)):r["status"]="ARCHIVE_STOP";return r
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            zz=[x for x in z.infolist() if not x.is_dir()]
            assert sum(x.file_size for x in zz)<=100*1024**2 and z.testzip() is None
            mf={Path(x["path"]).name:x for x in ff}
            assert len(mf)==len(ff)==len(zz) and set(mf)=={Path(x.filename).name for x in zz}
            r["members"]={};r["tables"]={}
            for x in zz:
                n=Path(x.filename).name;raw=z.read(x);f=mf[n];alg=str(f["digestType"]).lower().replace("-","")
                assert len(raw)==int(f["size"]) and hashlib.new(alg,raw).hexdigest()==str(f["digest"]).lower()
                r["members"][n]={"sha256":sha(raw),"size":len(raw),"official_digest_verified":True}
                if n.lower().endswith(".xlsx"):
                    r["tables"][n]=excel_audit(raw)
                elif n.lower().endswith(".csv"):
                    try:r["tables"][n]=csv_audit(raw,n)
                    except Exception as e:r["tables"][n]={"parse_stop":type(e).__name__+": "+str(e)[:150]}
                elif n.lower().startswith("readme"):
                    r.setdefault("readme",{})[n]=raw.decode("utf-8-sig",errors="replace")[:14000]
                # Archive original hashes and censuses, not original individual records or coordinates.
        r["status"]="ORIGINAL_ARCHIVE_AUDITED"
    except Exception as e:
        r["status"]="STOP";r["error"]=type(e).__name__+": "+str(e)[:250]
    return r
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(max_workers=2) as pool:
    r=list(pool.map(lambda a:audit(*a),[("10.5061/dryad.f735q5p","Farneda_Panama_Brazil"),("10.5061/dryad.0vt4b8h2d","Yoh_2024_updated")]))
o={"sources":r,"status":"SCHEMA_CENSUS_ONLY"}
(OUT/"receipt.json").write_text(json.dumps(o,indent=2,ensure_ascii=False,default=str))
print("JDF29_CAPTURE_ARCHIVE_RESULT",json.dumps(o,ensure_ascii=False,default=str),flush=True)
