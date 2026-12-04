"""Independent replay of the paired habitat diagnostic; inspect Amazon source manifests."""
import csv, hashlib, io, json, math, pathlib, statistics, urllib.request, urllib.error, zipfile

ROOT=pathlib.Path(__file__).resolve().parent
OUT=pathlib.Path("middle_layer_environment_v1");OUT.mkdir(exist_ok=True)
PINS={
    ROOT/"belarus_matched_nights.csv":"e0b03a3b53377680486a91be514a482365284990",
    ROOT.parent/"structure_height_transfer"/"belarus_full_two_species.csv":"f0d9e7d44b1016e5f57b7686f467d01b1c4040d7",
}
CODES=["Pnat","Ppyg","Vmur","Mnat","Mdas","Bbar","Mdau","Ppip","Enil","Nlei","Nnoc","Eser","Malc"]
LAYERS=("low","mid","high")
STRUCT=("closed canopy","gap")
REPORT=OUT/"report.json"
report={"status":"START","protocol_commit":"79d1ebf4ea8b0a59fe3eb57a6660480d9fa10d31","receipt_commit":"088ccd75a17bea354b2b53c9a8801df8f2bdd2c6","amazon_source":{"status":"NOT_RUN"}}
def save():
    REPORT.write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def git_blob_sha(b):
    return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def read(path):
    b=path.read_bytes()
    assert git_blob_sha(b)==PINS[path],path.name
    return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
def integer(x):
    assert x is not None and str(x).strip()!=""
    v=float(x)
    assert math.isfinite(v) and v>=0 and v.is_integer()
    return int(v)
def axis(x):
    assert len(x)==3 and all(v>0 and math.isfinite(v) for v in x)
    l,m,h=map(math.log,x)
    return {"u":(h-l)/math.sqrt(2),"v":(2*m-l-h)/math.sqrt(6)}
def delta(a,b):
    return {k:b[k]-a[k] for k in ("u","v")}
def paired(a,b):
    return delta(axis([x+.5 for x in a]),axis([x+.5 for x in b]))
def equal(a,b):
    for k in ("u","v"):
        assert abs(a[k]-b[k])<1e-12,(k,a,b)
def replay():
    old=json.loads((ROOT/"MIDDLE_LAYER_ENVIRONMENT_RECEIPT_20261202.json").read_text())
    rows=read(ROOT/"belarus_matched_nights.csv")
    assert len(rows)==42 and {r["plot_def"] for r in rows}=={"E1"}
    dates=sorted({r["date"] for r in rows});assert len(dates)==7
    idx={(r["date"],r["structure"],r["height"]):r for r in rows}
    assert len(idx)==42
    for r in rows:
        for s in CODES:integer(r[s])
    def counts(ds,st,codes):
        return [sum(integer(idx[(date,st,h)][s]) for date in ds for s in codes) for h in LAYERS]
    primary=[]
    for i,date in enumerate(dates):
        a,b=(counts([date],st,CODES) for st in STRUCT)
        previous=old["nightly"][i]
        assert a==previous["closed_counts"] and b==previous["gap_counts"]
        ok=sum(a)>=5 and sum(b)>=5;assert ok==previous["eligible"]
        dd=paired(a,b);equal(dd,previous["delta"])
        if ok:primary.append(dd)
    assert len(primary)==old["nightly_summary"]["n"]
    for k in ("u","v"):
        vv=[x[k] for x in primary]
        q=old["nightly_summary"][k]
        assert abs(statistics.mean(vv)-q["mean"])<1e-12
        assert abs(statistics.median(vv)-q["median"])<1e-12
        assert sum(v>0 for v in vv)==q["positive"]
        loo=[statistics.mean(vv[:i]+vv[i+1:]) for i in range(len(vv))]
        assert max(abs(min(loo)-q["leave_one_range"][0]),abs(max(loo)-q["leave_one_range"][1]))<1e-12
    matched=0;elig=0
    for s,previous in zip(CODES,old["species"]):
        assert s==previous["code"]
        a,b=(counts(dates,st,[s]) for st in STRUCT)
        assert a==previous["closed_counts"] and b==previous["gap_counts"]
        equal(paired(a,b),previous["delta"])
        n=sum(all(sum(counts([date],st,[s]))>=5 for st in STRUCT) for date in dates)
        assert n==previous["matched_species_nights"]
        matched+=n;elig+=sum(a)>=5 and sum(b)>=5
    assert matched==old["matched_species_night_count"] and elig==old["species_summary"]["n"]
    full=read(ROOT.parent/"structure_height_transfer"/"belarus_full_two_species.csv")
    ii={(r["taxon"],r["habitat"],r["structure"],r["height"]):r for r in full}
    assert len(ii)==len(full)==24
    for rr in old["published_appendix"]:
        rates=[]
        for st in STRUCT:
            x=[]
            for h in LAYERS:
                r=ii[(rr["species"],rr["habitat"],st,h)]
                effort=integer(r["nights_period_1"])+integer(r["nights_period_2"])
                assert effort>0
                x.append((integer(r["minutes_active"])+.5)/effort)
            rates.append(x)
        equal(delta(axis(rates[0]),axis(rates[1])),rr["delta"])
    report["belarus_replay"]={"status":"PASS","night_count":7,"primary_nights":len(primary),"matched_species":elig,"matched_species_nights":matched,"appendix_contrasts":4,"tolerance":1e-12}
    save()
def get(url,max_bytes=2000000):
    rq=urllib.request.Request(url,headers={"User-Agent":"Public ecological source provenance audit (batter repository)","Accept":"application/json, */*"})
    with urllib.request.urlopen(rq,timeout=25) as r:
        data=r.read(max_bytes+1)
        assert len(data)<=max_bytes,"resource exceeds bound"
        return data
def audit_amazon():
    # Metadata first. Both DOI leads are explicitly unverified as ecological datasets.
    endpoints=[("figshare","https://api.figshare.com/v2/articles/1466945"),("zenodo","https://zenodo.org/api/records/13467842")]
    inventory=[]
    for source,url in endpoints:
        try:
            obj=json.loads(get(url))
            title=obj.get("title") or obj.get("metadata",{}).get("title","")
            files=obj.get("files",[])
            entry={"source":source,"title":title,"doi":obj.get("doi") or obj.get("metadata",{}).get("doi"),"files":[]}
            for f in files:
                name=f.get("name") or f.get("key")
                size=f.get("size")
                checksum=f.get("computed_md5") or f.get("checksum")
                entry["files"].append({"name":name,"size":size,"checksum":checksum,"type":pathlib.PurePosixPath(name or "").suffix.lower()})
            entry["title_matches"]=("rainforest vertical space" in title.lower() and "bat" in title.lower())
            entry["structured_candidates"]=[x for x in entry["files"] if x["type"] in (".csv",".tsv",".xlsx",".xls",".zip",".rds",".rdata",".txt")]
            entry["status"]="MANIFEST_ONLY"
        except Exception as e:
            entry={"source":source,"status":"SOURCE_STOP","error":type(e).__name__+": "+str(e)[:300]}
        inventory.append(entry)
    report["amazon_source"]={"status":"SCHEMA_NOT_ADMITTED","inventory":inventory,"note":"A structured candidate still requires exact original site/night, habitat, layer, taxon and effort schema; no data fit."}
    save()
def main():
    save()
    replay()
    audit_amazon()
    report["status"]="REPLAY_COMPLETE_SOURCE_AUDIT";save()
    print("MIDDLE_ENVIRONMENT_REPORT="+json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":
    main()
