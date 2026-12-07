"""IPS11 public source intake. No ecological outcome scoring."""
import concurrent.futures,hashlib,io,json,pathlib,re,urllib.request,urllib.parse,zipfile
from collections import Counter
import openpyxl
BASE="https://datadryad.org"
CAP=20*1024**2
FOCUS={"piper","vismia","cecropia","ficus"}
def fetch(url,cap=CAP):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public-data provenance audit","Accept":"*/*"}),timeout=40) as f:
        raw=f.read(cap+1)
    if len(raw)>cap: raise ValueError("bounded file size exceeded")
    return raw
def obj(url): return json.loads(fetch(url,4*1024**2))
def href(o,k): return urllib.parse.urljoin(BASE,o.get("_links",{}).get(k,{}).get("href","")) if o.get("_links",{}).get(k,{}).get("href") else ""
def empty(v): return v is None or isinstance(v,str) and not v.strip()
def sha(b): return hashlib.sha256(b).hexdigest()
def inspect_xlsx(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z: assert z.testzip() is None
    wb=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    out=[]
    for ws in wb:
        if ws.max_row>200000 or ws.max_column>500: raise ValueError("sheet cap")
        rows=[r for r in ws.iter_rows(values_only=True) if any(not empty(v) for v in r)]
        head=[]
        for r in rows[:5]:
            head.append([str(v)[:180] if isinstance(v,str) else (type(v).__name__ if v is not None else None) for v in r[:80]])
        h=rows[0] if rows else []
        columns=[]
        for i,v in enumerate(h):
            a=[r[i] for r in rows[1:] if i<len(r) and not empty(r[i])]
            d={"index":i+1,"header":str(v) if not empty(v) else None,"nonempty":len(a),"unique":len(set(map(str,a))),"types":dict(Counter(type(x).__name__ for x in a))}
            if isinstance(v,str) and re.search(r"species|especie|espécie|taxon|scientific|esp\.?$|phenophase|fenofase|stage|fase",v,re.I):
                c=Counter(str(x).strip() for x in a)
                if len(c)<=100:d["levels"]=dict(c)
            columns.append(d)
        matches=Counter(str(x).strip() for r in rows for x in r if isinstance(x,str) and len(x.split())==2 and x.split()[0].lower() in FOCUS)
        out.append({"sheet":ws.title,"dimensions":[ws.max_row,ws.max_column],"nonempty_rows":len(rows),"first_rows_masked":head,"columns":columns,"focus_binomial_text_cell_counts":dict(matches)})
    wb.close()
    return out
def dryad(item):
    doi,label=item
    report={"doi":doi,"label":label}
    try:
        m=obj(BASE+"/api/v2/datasets/doi%3A"+urllib.parse.quote(doi,safe=""))
        report["metadata"]={k:m.get(k) for k in ["title","identifier","publicationDate","license","versionNumber"]}
        assert doi in m["identifier"]
        vv=obj(href(m,"stash:versions"))["_embedded"]["stash:versions"]
        v=max((x for x in vv if x.get("publicationDate")),key=lambda x:int(x["versionNumber"]))
        vid=v.get("id") or href(v,"self").rsplit("/",1)[-1]
        report["version"]={"id":vid,"number":v["versionNumber"]}
        fs=obj(href(v,"stash:files") or BASE+"/api/v2/versions/"+str(vid)+"/files")
        files=fs["_embedded"]["stash:files"]
        assert len(files)==fs.get("total",len(files))
        report["manifest"]=[{k:f.get(k) for k in ["path","size","digest","digestType"]} for f in files]
        if sum(int(f["size"]) for f in files)>CAP:
            report["status"]="archive_size_stop";return report
        u=href(v,"stash:download") or BASE+"/api/v2/versions/"+str(vid)+"/download"
        raw=fetch(u);report["archive"]={"url":u,"size":len(raw),"sha256":sha(raw)}
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert z.testzip() is None
            members=[x for x in z.infolist() if not x.is_dir()]
            fdict={pathlib.Path(f["path"]).name:f for f in files}
            assert len(fdict)==len(files)==len(members)
            report["members"]={}
            for item in members:
                n=pathlib.Path(item.filename).name;b=z.read(item);f=fdict[n]
                assert len(b)==int(f["size"]) and hashlib.new(f["digestType"].lower().replace("-",""),b).hexdigest()==f["digest"].lower()
                rr={"bytes":len(b),"sha256":sha(b),"official_digest_verified":True}
                if n.lower().endswith(".xlsx"):
                    rr["sheets"]=inspect_xlsx(b)
                elif n.lower().startswith("readme"):
                    rr["documentation"]=b.decode("utf-8-sig",errors="replace")[:10000]
                elif n.lower().endswith((".csv",".txt",".tsv")):
                    rr["first_header"]=b.decode("utf-8-sig",errors="replace").splitlines()[0][:2000]
                report["members"][n]=rr
        report["status"]="verified_schema"
    except Exception as e:report.update(status="source_stop",error=type(e).__name__+": "+str(e)[:300])
    return report
def smithsonian():
    ident="ddbb93bf-a1c5-4066-8907-1372922e57c9"
    base="https://repository.si.edu"
    r={"item":ident,"label":"Nouragues seedfall"}
    try:
        j=obj(base+"/server/api/core/items/"+ident+"/bundles?size=100")
        b=[x for x in j["_embedded"]["bundles"] if x.get("name")=="ORIGINAL"]
        assert len(b)==1
        q=obj(base+"/server/api/core/bundles/"+b[0]["uuid"]+"/bitstreams?size=100")
        fs=q["_embedded"]["bitstreams"]
        f=[x for x in fs if x["name"]=="nourages.seedfall.txt"]
        assert len(f)==1
        f=f[0];url=base+"/server/api/core/bitstreams/"+f["uuid"]+"/content"
        raw=fetch(url,2*1024**2);alg=f.get("checkSum",{}).get("checkSumAlgorithm");digest=f.get("checkSum",{}).get("value")
        if alg and digest: assert hashlib.new(alg.lower().replace("-",""),raw).hexdigest()==digest.lower()
        r.update(file=f["name"],url=url,bytes=len(raw),sha256=sha(raw),published_checksum=bool(alg and digest))
        lines=raw.decode("utf-8-sig").splitlines()
        r["header"]=lines[0];r["line_count"]=len(lines);r["focus_text_counts"]={g:sum(bool(re.search(r"\b"+g+r"\b",x,re.I)) for x in lines) for g in FOCUS}
        r["status"]="verified_file_header"
    except Exception as e:r.update(status="source_stop",error=type(e).__name__+": "+str(e)[:300])
    return r
if __name__=="__main__":
    jobs=[("10.5061/dryad.05qfttf19","Itu ripe fruit monitoring"),("10.5061/dryad.c866t1gn4","La Selva Piper fruiting duration"),("10.5061/dryad.wdbrv15pd","Cecropia fecundity")]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        fut=[ex.submit(dryad,x) for x in jobs]+[ex.submit(smithsonian)]
        result=[f.result() for f in fut]
    out={"protocol":"85aa5bf21cdeec05f00cb8986eb7723322b32c9c","status":"intake_complete","scored":False,"sources":result}
    pathlib.Path("ips11-intake.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
    print("IPS11_REPORT="+json.dumps(out,ensure_ascii=False,separators=(",",":"),allow_nan=False),flush=True)
