"""FD24 annual GEDI source extraction. Authorized public scientific data, no secret output."""
import os, json, hashlib, zipfile, io, pathlib
import requests, numpy as np, rasterio
OUT=pathlib.Path("fd24_annual");OUT.mkdir(exist_ok=True)
R={"status":"START","collection":"C3043630107-ORNL_CLOUD","doi":"10.3334/ORNLDAAC/2339","sources":[],"catalog":[]}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    print("FD24",R["status"],flush=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    b=pathlib.Path("environment.zip").read_bytes()
    assert sha(b)=="843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        b=z.read("native_environment_cache.npz")
    assert sha(b)=="6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"
    env=np.load(io.BytesIO(b),allow_pickle=False)
    b=pathlib.Path("geometry.zip").read_bytes()
    assert sha(b)=="c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        b=z.read("gedi_absolute_profiles.npz")
    assert sha(b)=="1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"
    a=np.load(io.BytesIO(b),allow_pickle=False)
    assert all(np.array_equal(env[k],a[k]) for k in ["row","col","region","regions"])
    assert len(a["row"])==167361 and tuple(a["shape"])==(965,2881) and int(a["epsg"])==6933
    assert sha(np.c_[a["row"],a["col"],a["region"]].astype("<i4").tobytes())=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":R["collection"],"page_size":2000},timeout=(20,90));r.raise_for_status()
    es=r.json()["feed"]["entry"];assert len(es)==int(r.headers["CMR-Hits"])
    for y in (2020,2021,2022):
        n=f"gediv002_rh-98-a0_vf_{y}0101_{y}1231_12000m.tif"
        hits=[e for e in es if e.get("title","").endswith(n)]
        R["catalog"].append({"year":y,"requested":n,"matches":len(hits),"candidates":[e["title"] for e in es if "rh-98-a0" in e.get("title","") and str(y) in e["title"] and "12000m" in e["title"]]})
    R["status"]="CATALOG";save()
    assert all(x["matches"]==1 for x in R["catalog"]),"exact annual vf files not all present"
    assert bool(os.getenv("EARTHDATA_TOKEN")),"authorized Earthdata environment missing"
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False);assert auth.authenticated
    session=earthaccess.get_requests_https_session()
    arr={}
    for z in R["catalog"]:
        n=z["requested"];y=z["year"];e=next(e for e in es if e["title"].endswith(n))
        urls=sorted({v["href"] for v in e.get("links",[]) if v.get("href","").startswith("https://") and v["href"].split("?")[0].endswith("/"+n) and not v.get("inherited") and "/data#" in v.get("rel","")})
        assert len(urls)==1,"official link"
        R["status"]="ACQUIRE_"+str(y);save()
        p=pathlib.Path(n);h=hashlib.sha256();size=0
        with session.get(urls[0],stream=True,timeout=(20,120)) as q:
            q.raise_for_status();assert "text/html" not in q.headers.get("Content-Type","").lower()
            with p.open("wb") as out:
                for b in q.iter_content(1024*1024):
                    size+=len(b);assert size<=180*1024**2,"size limit";out.write(b);h.update(b)
            if q.headers.get("Content-Length") and not q.headers.get("Content-Encoding"):assert size==int(q.headers["Content-Length"])
        with rasterio.open(p) as s:
            assert s.crs.to_epsg()==6933 and s.shape==tuple(a["shape"]) and s.count==8
            assert np.array_equal(np.array(tuple(s.transform)[:6]),a["transform"]) and s.nodata==-9999
            bands={}
            for j,d in enumerate(s.descriptions,1):
                t=s.tags(j);labs={str(x).strip().lower().replace(" ","_") for x in [d or "",t.get("name",""),t.get("long_name",""),t.get("DESCRIPTION","")]}
                for k,ls in [("mean",{"mean","arithmetic_mean"}),("se",{"meanbse","standard_error","mean_bse"}),("median",{"med","median"}),("count",{"countf","shot_count","count","number_of_shots"})]:
                    if labs&ls:assert k not in bands;bands[k]=j
            assert set(bands)=={"mean","se","median","count"},repr(s.descriptions)
            assert len(set(bands.values()))==4 and all(s.scales[j-1]==1 and s.offsets[j-1]==0 for j in bands.values())
            for k,j in bands.items():
                a0=s.read(j,masked=True).astype(float).filled(np.nan)
                arr[f"{k}_{y}"]=a0[a["row"],a["col"]]
            c=arr[f"count_{y}"];v=c[np.isfinite(c)];assert np.all(v>=0) and np.all(abs(v-np.rint(v))<1e-5)
            R["sources"].append({"year":y,"granule":e["id"],"title":e["title"],"bytes":size,"sha256":h.hexdigest(),"bands":bands,"descriptions":list(s.descriptions),"finite_mean_native":int(np.isfinite(arr[f"mean_{y}"]).sum()),"count_ge100_native":int((c>=100).sum())})
        p.unlink();save()
    np.savez_compressed(OUT/"annual_native.npz",**{k:a[k] for k in ["row","col","region","regions","shape","transform","epsg"]},**arr)
    R["native_sha256"]=sha((OUT/"annual_native.npz").read_bytes())
    R["status"]="ANNUAL_NATIVE_READY";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R["failed_stage"]=R["status"];R["status"]="SOURCE_OR_SCHEMA_STOP";R["error_type"]=type(e).__name__;R["http_status"]=e.response.status_code if isinstance(e,requests.HTTPError) and e.response is not None else None
        if isinstance(e,(AssertionError,ValueError)):R["error"]=str(e)[:200]
        save();raise SystemExit(1)
