"""B58 source gate: enumerate exact MODIS products/years, verify real HDF samples.
This does not use richness data or score H1/H2.
"""
import hashlib, json, os, re, sys
from pathlib import Path
import requests
import numpy as np
OUT=Path(sys.argv[1]); OUT.mkdir(parents=True,exist_ok=True)
R={"status":"START","effect_scoring":False,"products":{},"samples":[]}
def save():
    (OUT/"modis_source_receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=str))
def need(ok,m):
    if not ok: raise ValueError(m)
def query(path,params):
    u="https://cmr.earthdata.nasa.gov/search/"+path+".json"
    r=requests.get(u,params=params,timeout=(20,90)); r.raise_for_status()
    return r.json()["feed"]["entry"],int(r.headers["CMR-Hits"])
def catalog():
    result={}
    for name,years in [("MCD12Q1",[2021]),("MOD17A3HGF",[2019,2020,2021])]:
        entries,n=query("collections",{"short_name":name,"version":"061","provider":"LPCLOUD","page_size":200})
        need(n==len(entries)==1,"unique LPCLOUD collection "+name)
        e=entries[0]; concept=e["id"]; need(e["short_name"]==name and e["version_id"]=="061","exact product "+name)
        info={"concept":concept,"title":e.get("title"),"version":e.get("version_id"),"years":{}}
        R["products"][name]=info
        for yr in years:
            # Granule titles encode observation year, do not infer year from publication timestamp.
            entries,n=query("granules",{"collection_concept_id":concept,"temporal":f"{yr}-01-01T00:00:00Z,{yr}-12-31T23:59:59Z","page_size":2000})
            need(n==len(entries) and n>0,"complete annual catalog "+name+str(yr))
            rx=re.compile(r"^"+name+r"\.A"+str(yr)+r"001\.(h\d{2}v\d{2})\.061\.\d+\.hdf$")
            items={}
            for a in entries:
                title=a.get("title","").split("/")[-1]
                # CMR titles sometimes omit the .hdf suffix; normalize only this extension.
                if not title.endswith(".hdf"): title += ".hdf"
                if not rx.fullmatch(title):
                    title=a.get("producer_granule_id","").split("/")[-1]
                    if not title.endswith(".hdf"): title += ".hdf"
                hits=rx.fullmatch(title)
                need(hits is not None,"unexpected annual granule identity: "+str(title)[:100])
                tile=hits.group(1)
                urls=sorted({l["href"] for l in a.get("links",[]) if l.get("href","").startswith("https://")
                    and l["href"].split("?")[0].endswith("/"+title)
                    and not l.get("inherited") and "/data#" in l.get("rel","")})
                need(len(urls)==1,"unique official HDF link "+title)
                need(tile not in items,"duplicate tile "+name+str(yr)+tile)
                items[tile]={"tile":tile,"granule":a["id"],"title":title,"url":urls[0],"catalog_size_MB":a.get("granule_size"),"updated":a.get("updated")}
            info["years"][str(yr)]={"count":len(items),"tiles":sorted(items),"total_catalog_MB":sum(float(x["catalog_size_MB"] or 0) for x in items.values())}
            result[(name,yr)]=items
            save()
    records=[{"product":p,"year":yr,**v} for (p,yr),tiles in result.items() for v in tiles.values()]
    (OUT/"modis_catalog.json").write_text(json.dumps(records,indent=2,allow_nan=False))
    return result
def download(session,item,p):
    h=hashlib.sha256(); n=0
    with session.get(item["url"],stream=True,timeout=(20,120)) as r:
        r.raise_for_status()
        need(not r.headers.get("Content-Type","").lower().startswith("text/html"),"HTML not HDF")
        with p.open("wb") as f:
            for b in r.iter_content(1024*1024):
                if not b:continue
                n+=len(b); need(n<=100*1024**2,"sample byte cap")
                h.update(b);f.write(b)
    need(n>4,"empty HDF"); need(p.open("rb").read(4)==b"\x0e\x03\x13\x01","HDF4 signature")
    return {"bytes":n,"sha256":h.hexdigest()}
def inspect(p,product):
    from pyhdf.SD import SD,SDC
    file=SD(str(p),SDC.READ)
    expected=["LC_Type1","QC","LW"] if product=="MCD12Q1" else ["Npp_500m","Npp_QC_500m"]
    sds=file.datasets()
    fields={}
    for name in expected:
        need(name in sds,"missing SDS "+name)
        s=file.select(name); a=s.get(); att=s.attributes()
        need(a.shape==(2400,2400),"tile shape "+name)
        val,counts=np.unique(a,return_counts=True)
        fields[name]={"shape":list(a.shape),"dtype":str(a.dtype),"attrs":att,
           "min":int(val.min()),"max":int(val.max()),"unique":len(val)}
        if name in ("LC_Type1","QC","LW","Npp_QC_500m"):fields[name]["counts"]={str(int(v)):int(c) for v,c in zip(val,counts)}
        if name=="Npp_500m":fields[name]["negative_valid_raw_count"]=int(((a>=-30000)&(a<0)).sum())
        s.endaccess()
    attrs=file.attributes()
    struct=attrs.get("StructMetadata.0","")
    need(isinstance(struct,str) and "UpperLeftPointMtrs" in struct and "LowerRightMtrs" in struct,"native tile geometry metadata")
    file.end()
    return {"fields":fields,"struct_metadata":struct}
def main():
    R["status"]="CATALOG";save(); items=catalog()
    R["status"]="CATALOG_READY";save()
    if not os.getenv("EARTHDATA_TOKEN"):
        R["status"]="AUTH_STOP";save();return
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False)
    need(auth.authenticated,"Earthdata auth")
    session=earthaccess.get_requests_https_session()
    tile="h12v09" # fixed sample tile, not chosen by effect
    for (name,yr),ii in items.items():
        need(tile in ii,"fixed sample tile absent "+name+str(yr))
        item=ii[tile]; p=OUT/item["title"]
        R["status"]="DOWNLOAD_"+name+"_"+str(yr);save()
        try:
            result=download(session,item,p)
            R["samples"].append({"product":name,"year":yr,"tile":tile,"granule":item["granule"],"filename":item["title"],**result,"schema":inspect(p,name)})
            save()
        finally:
            p.unlink(missing_ok=True)
    R["status"]="SAMPLES_VERIFIED";save()
    print("B58_MODIS_SOURCE",json.dumps({"status":R["status"],"products":{p:{y:v["count"] for y,v in x["years"].items()} for p,x in R["products"].items()},"samples":[{"product":x["product"],"year":x["year"],"bytes":x["bytes"],"fields":list(x["schema"]["fields"])} for x in R["samples"]]},allow_nan=False),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        # Avoid printing signed URLs, tokens, or auth details in any error receipt.
        R["failed_at"]=R["status"];R["status"]="SOURCE_STOP";R["error_type"]=type(e).__name__
        if isinstance(e,ValueError):R["validation"]=str(e)[:150]
        if isinstance(e,requests.HTTPError) and e.response is not None:R["http_status"]=e.response.status_code
        save(); print("B58_MODIS_STOP",R["failed_at"],R["error_type"],R.get("validation"),R.get("http_status"),flush=True);raise SystemExit(1)
