import csv, io, json, hashlib, math, pathlib, random, statistics, urllib.request, urllib.parse, zipfile, sys, re
OUT=pathlib.Path("prey_search_output"); OUT.mkdir(exist_ok=True)
base="https://datadryad.org"
doi=urllib.parse.quote("doi:10.5061/dryad.pk0p2ngng",safe="")
audit={"attempts":[],"status":"SOURCE_ACCESS_STOP","target":"SSCAAC.csv","dataset_doi":"10.5061/dryad.pk0p2ngng"}
def get(url):
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"batter-research-reproducibility/1.0"}),timeout=12) as r:
            b=r.read(8_000_001)
            if len(b)>8_000_000: raise ValueError("response exceeds 8MB")
            audit["attempts"].append({"url":url,"http":r.status,"length":len(b),"sha256":hashlib.sha256(b).hexdigest()})
            return b
    except Exception as e:
        audit["attempts"].append({"url":url,"error":str(e)[:200]});return None
def fetchj(url):
    b=get(url)
    try:return json.loads(b) if b else None
    except Exception:return None
def href(o,key):return urllib.parse.urljoin(base,o.get("_links",{}).get(key,{}).get("href",""))
def extract(b):
    if not b:return None
    if zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            matches=[p for p in z.namelist() if pathlib.PurePosixPath(p).name.lower()=="sscaac.csv"]
            if len(matches)==1:
                if z.getinfo(matches[0]).file_size>100000:raise ValueError("unexpected CSV size")
                return z.read(matches[0])
    else:
        try:
            if "bat_id_new" in b.decode("utf-8-sig").splitlines()[0]: return b
        except Exception:pass
    return None
try:
    ds=fetchj(base+"/api/v2/datasets/"+doi)
    raw=None
    if ds:
        audit["metadata"]={k:ds.get(k) for k in ["identifier","title","versionNumber","license","publicationDate"]}
        if "pk0p2ngng" not in str(ds.get("identifier","")).lower():raise ValueError("DOI mismatch")
        v=href(ds,"stash:version")
        if v!=base:
            fl=fetchj(v+"/files")
            if fl:
                files=fl.get("_embedded",{}).get("stash:files",[])
                audit["file_manifest"]=[{k:f.get(k) for k in ["path","size","id","digest","digestType"]} for f in files]
                m=[f for f in files if pathlib.PurePosixPath(f.get("path","")).name.lower()=="sscaac.csv"]
                if len(m)==1:
                    f=m[0];audit["file_metadata"]=m[0]
                    u=href(f,"stash:download")
                    if u!=base:raw=extract(get(u))
        if not raw:raw=extract(get(base+"/api/v2/datasets/"+doi+"/download"))
    if not raw:
        # Public landing page, not authentication bypass. Follow only a directly advertised public download link if present.
        page=get(base+"/dataset/doi%3A10.5061/dryad.pk0p2ngng")
        if page:
            s=page.decode("utf-8",errors="replace")
            links=re.findall(r'href="([^"]+)"',s)
            public=[urllib.parse.urljoin(base,l.replace("&amp;","&")) for l in links if re.search(r'/stash/downloads/download_dataset/\d+',l)]
            for u in list(dict.fromkeys(public))[:1]:
                if urllib.parse.urlparse(u).hostname=="datadryad.org": raw=extract(get(u))
    if raw:
        audit["csv_sha256"]=hashlib.sha256(raw).hexdigest()
        rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        audit["headers"]=list(rows[0]) if rows else []
        audit["rows"]=len(rows)
        # Exact names from the original analysis script. No alternative guessing.
        assert len(rows)==52 and {"bat_id_new","Task","time_milliseconds","passes"}<=set(rows[0]),"source row/column gate"
        bats={}
        for r in rows:
            b=r["bat_id_new"];t=r["Task"].strip();T=float(r["time_milliseconds"])/1000;p=float(r["passes"])
            assert b and t in {"S","SC","A","AC"} and math.isfinite(T) and T>0 and p>=0 and p.is_integer()
            assert t not in bats.setdefault(b,{})
            bats[b][t]={"T":T,"P":int(p)}
        assert len(bats)==13 and all(set(v)=={"S","SC","A","AC"} for v in bats.values())
        def comp(a,b):
            t=math.log(b["T"]/a["T"]);n=math.log((b["P"]+1)/(a["P"]+1));d=math.log((b["T"]/(b["P"]+1))/(a["T"]/(a["P"]+1)))
            assert abs(t-n-d)<1e-10
            return [t,n,d]
        def stat(a):
            n=len(a);mu=statistics.mean(a);r=random.Random(20261212)
            bs=sorted(statistics.mean(r.choices(a,k=n)) for _ in range(9999))
            return {"log_mean":mu,"ratio":math.exp(mu),"positive":sum(x>0 for x in a),"negative":sum(x<0 for x in a),"loo":[min(statistics.mean(a[:i]+a[i+1:]) for i in range(n)),max(statistics.mean(a[:i]+a[i+1:]) for i in range(n))],"bootstrap95_ratio":[math.exp(bs[249]),math.exp(bs[9749])]}
        pairs=[("S","SC"),("A","AC"),("S","A"),("SC","AC"),("S","AC")]
        result={}
        for a,b in pairs:
            v=[comp(x[a],x[b]) for x in bats.values()]
            result[a+"->"+b]={k:stat([x[i] for x in v]) for i,k in enumerate(["T","N","T_over_N"])}
        v=[[b-a for a,b in zip(comp(x["S"],x["SC"]),comp(x["A"],x["AC"]))] for x in bats.values()]
        result["interaction"]={k:stat([x[i] for x in v]) for i,k in enumerate(["T","N","T_over_N"])}
        audit["status"]="COMPLETE_CASE_DECOMPOSITION"
        audit["result"]=result
        audit["group_means"]={t:{"T":statistics.mean(x[t]["T"] for x in bats.values()),"P":statistics.mean(x[t]["P"] for x in bats.values())} for t in ["S","SC","A","AC"]}
        (OUT/"derived_bat_ledger.json").write_text(json.dumps(bats,indent=2))
except Exception as e:
    audit["status"]="ADMISSION_OR_ANALYSIS_STOP";audit["error"]=str(e)
finally:
    (OUT/"receipt.json").write_text(json.dumps(audit,indent=2))
    print("RECEIPT="+json.dumps(audit,separators=(",",":")),flush=True)
