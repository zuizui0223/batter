"""Official public GPS source admission; no ecological model fit."""
from pathlib import Path
import urllib.request,urllib.parse,urllib.error,io,zipfile,hashlib,json,csv,re,math,statistics,datetime
from collections import Counter,defaultdict
base="https://datadryad.org";doi="10.5061/dryad.j0zpc86r1"
out=Path("si_gps_source");out.mkdir(exist_ok=True)
o={"status":"START","doi":doi,"requests":{}}
def get(k,url,cap=5*1024**2):
    r0={"url":url.split("?")[0]};o["requests"][k]=r0
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public data verification","Accept":"*/*"}),timeout=40) as r:
            r0.update(http=r.status,content_type=r.headers.get("Content-Type"))
            b=r.read(cap+1)
            assert len(b)<=cap
            r0.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            return b
    except Exception as e:
        if isinstance(e,urllib.error.HTTPError):r0["http"]=e.code
        r0["error"]=type(e).__name__+": "+str(e)[:150]
        return b""
def obj(b):
    try:return json.loads(b)
    except:return {}
def href(v,k):
    u=v.get("_links",{}).get(k,{}).get("href","")
    return urllib.parse.urljoin(base,u) if u else ""
def pin(b):return hashlib.sha256(b).hexdigest()
def stats(x):
    if not x:return None
    x=sorted(x)
    def q(p):
        f=p*(len(x)-1);i=int(f);return x[i]*(1-(f-i))+x[min(i+1,len(x)-1)]*(f-i)
    return {"n":len(x),"mean":statistics.fmean(x),"quantiles":[q(p) for p in (0,.01,.05,.25,.5,.75,.95,.99,1)]}
def num(x):
    try:
        v=float(x)
        return v if math.isfinite(v) else None
    except:return None
def main():
    meta=obj(get("meta",base+"/api/v2/datasets/doi%3A"+urllib.parse.quote(doi,safe="")))
    if not meta:o["status"]="METADATA_STOP";return
    vurl=href(meta,"stash:versions")
    vs=obj(get("versions",vurl)) if vurl.startswith(base+"/api/") else {}
    versions=vs.get("_embedded",{}).get("stash:versions",[])
    if not versions and href(meta,"stash:version").startswith(base+"/api/"):versions=[obj(get("version",href(meta,"stash:version")))]
    versions=[v for v in versions if v.get("versionNumber") is not None and v.get("publicationDate")]
    if not versions:o["status"]="VERSION_STOP";return
    v=max(versions,key=lambda x:int(x["versionNumber"]))
    vid=v.get("id")
    if not vid:
        m=re.search(r"/versions/(\d+)",href(v,"self"));vid=int(m.group(1)) if m else None
    assert vid
    o["version"]={"id":vid,"number":v["versionNumber"],"date":v["publicationDate"]}
    furl=href(v,"stash:files") or base+"/api/v2/versions/"+str(vid)+"/files"
    assert furl.startswith(base+"/api/")
    fm=obj(get("manifest",furl));ff=fm.get("_embedded",{}).get("stash:files",[])
    if not ff:o["status"]="MANIFEST_STOP";return
    if fm.get("total") is not None:assert int(fm["total"])==len(ff)
    manifest={x["path"]:x for x in ff};assert len(manifest)==len(ff)
    o["manifest"]=[{k:x.get(k) for k in ("path","size","digest","digestType")} for x in ff]
    assert sum(int(x["size"]) for x in ff)<=5*1024**2
    dl=href(v,"stash:download") or base+"/api/v2/versions/"+str(vid)+"/download"
    assert dl.startswith(base+"/api/")
    b=get("archive",dl)
    if not zipfile.is_zipfile(io.BytesIO(b)):o["status"]="ARCHIVE_ACCESS_STOP";return
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        zs=[x for x in z.infolist() if not x.is_dir()]
        assert len(zs)==len(manifest) and sum(x.file_size for x in zs)<=8*1024**2 and z.testzip() is None
        d={}
        for x in zs:
            name=Path(x.filename).name
            keys=[k for k in manifest if Path(k).name==name];assert len(keys)==1
            s=manifest[keys[0]];data=z.read(x);assert len(data)==int(s["size"])
            alg=str(s["digestType"]).lower().replace("-","")
            assert alg in ("md5","sha256") and hashlib.new(alg,data).hexdigest().lower()==str(s["digest"]).lower()
            d[name]=data
    o["members"]={k:{"bytes":len(v),"sha256":pin(v)} for k,v in d.items()}
    assert "GPS_data.csv" in d and "README.md" in d
    # Preserve official original archive, not a coordinate-bearing result export.
    (out/"original_public_source.zip").write_bytes(b)
    rd=d["README.md"].decode("utf-8-sig",errors="replace")
    # Only extract documentation lines about height, sampling and identity keys.
    o["README_relevant_lines"]=[ln[:500] for ln in rd.splitlines() if re.search("height|altitude|ellipsoid|ground|GPS|identifier|species|minute|interval|timestamp",ln,re.I)][:35]
    reader=csv.DictReader(io.StringIO(d["GPS_data.csv"].decode("utf-8-sig")))
    rows=list(reader);o["columns"]=reader.fieldnames
    if not {"id","timestamp","longitude","latitude","height","speed"}.issubset(reader.fieldnames):
        o["status"]="SCHEMA_STOP";return
    o["rows"]=len(rows);o["duplicates_exact"]=len(rows)-len({tuple(r.values()) for r in rows})
    o["finite"]={k:sum(num(r[k]) is not None for r in rows) for k in ["longitude","latitude","height","speed"]}
    o["blank_id"]=sum(not r["id"].strip() for r in rows)
    heights=[num(r["height"]) for r in rows if num(r["height"]) is not None]
    speeds=[num(r["speed"]) for r in rows if num(r["speed"]) is not None]
    o["height"]=stats(heights);o["height_negative"]=sum(v<0 for v in heights);o["speed_kmh"]=stats(speeds)
    by=defaultdict(list);prefix=Counter();timeformats=Counter();times=defaultdict(list)
    for r in rows:
        if r["id"].strip():by[r["id"]].append(r)
        t=r["timestamp"].strip()
        try:
            dt=datetime.datetime.fromisoformat(t.replace("Z","+00:00").replace("/","-"));times[r["id"]].append(dt)
            timeformats["datetime" if re.search(r"\d:\d",t) else "date_only"]+=1
        except:timeformats["unparsed"]+=1
    for k in by:prefix[re.sub(r"\d.*$","",k)]+=1
    o["individual_count"]=len(by);o["individual_prefix_census"]=dict(prefix);o["events_per_individual"]=stats([len(v) for v in by.values()])
    o["mean_height_per_individual"]=stats([statistics.fmean(x) for v in by.values() if (x:=[num(r["height"]) for r in v if num(r["height"]) is not None])])
    o["time_formats"]=dict(timeformats)
    o["individual_time_duplicates"]=sum(len(v)-len(set(v)) for v in times.values())
    intervals=[]
    for v in times.values():
        v=sorted(set(v))
        intervals.extend([(b-a).total_seconds() for a,b in zip(v,v[1:]) if (b-a).total_seconds()>0])
    o["positive_time_interval_seconds"]=stats(intervals)
    o["status"]="COMPLETE_SOURCE_CENSUS_NO_CALIBRATION"
try:main()
except Exception as e:o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:200]
finally:
    (out/"receipt.json").write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("SI_SOURCE_RECEIPT",json.dumps(o,allow_nan=False),flush=True)
