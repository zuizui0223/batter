"""V35: admit new GEDI/ICESat-2 6km composite height and score environment only."""
import json,sys,re
from pathlib import Path
import numpy as np
import requests,rasterio
from pyproj import CRS,Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from macro_fd_v33_environment_gradient import grid,stats
from macro_fd_v5_structure import aggregate,edges,download,check_overlap
from macro_fd_v33a_cover import archive
from macro_fd_v4_global_ranges import REGIONS
OUT=Path("v35_height_result.json")
DOI="10.3334/ORNLDAAC/2534"
CMR="https://cmr.earthdata.nasa.gov/search/"
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V35_STAGE="+o["status"],flush=True)
def get(path,params):
    r=requests.get(CMR+path+".json",params=params,timeout=(20,90));r.raise_for_status()
    return r.json()["feed"]["entry"]
def inventory(o):
    hits=get("collections",{"doi":DOI,"page_size":100})
    o["collections"]=[{k:x.get(k) for k in ("id","title","short_name","version_id","doi")} for x in hits]
    save(o)
    hits=[e for e in hits if "canopy height" in e.get("title","").lower() and "icesat" in e.get("title","").lower()]
    assert len(hits)==1,"collection identity not unique"
    c=hits[0];entries=get("granules",{"collection_concept_id":c["id"],"page_size":2000})
    inv=[];candidates=[]
    for e in entries:
        names=[str(e.get(k,"")) for k in ("title","producer_granule_id")]
        links=sorted({x["href"] for x in e.get("links",[]) if x.get("href","").startswith("https://") and x["href"].lower().endswith(".tif") and not x.get("inherited") and "/data#" in x.get("rel","")})
        names+= [u.rsplit("/",1)[-1] for u in links]
        s=" ".join(names).lower()
        composite="composite" in s
        six=bool(re.search(r"(?:^|[^a-z0-9])(?:6[_-]?km|6000[_-]?m)(?:[^a-z0-9]|$)",s))
        metric=[m for m in ("mh","se","ns","df") if re.search(r"(?:^|[_ .-])"+m+r"(?:[_ .-]|$)",s)]
        inv.append({"id":e.get("id"),"title":e.get("title"),"producer":e.get("producer_granule_id"),"filenames":[x.rsplit("/",1)[-1] for x in links],"composite":composite,"six_km":six,"metrics":metric})
        if composite and six and "mh" in metric:candidates.append((e,links))
    o["inventory"]=inv;print("V35_INVENTORY="+json.dumps(inv,allow_nan=False),flush=True);save(o)
    assert len(candidates)==1,"composite 6km MH granule not unique"
    e,links=candidates[0];assert len(links)==1,"MH download link not unique"
    return e,links[0]
def height(o,tx,ty):
    e,url=inventory(o)
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False);assert auth.authenticated
    p=Path("v35_composite_mh.tif")
    rec=download(earthaccess.get_requests_https_session(),url,p,400*1024**2)
    rec.update(doi=DOI,granule=e["id"],title=e["title"],metric="composite 6km MH")
    with rasterio.open(p) as ds:
        rec.update(shape=list(ds.shape),count=ds.count,crs=str(ds.crs),transform=list(ds.transform),bounds=list(ds.bounds),dtype=ds.dtypes[0],nodata=ds.nodata if ds.nodata is not None and np.isfinite(ds.nodata) else str(ds.nodata),scales=list(ds.scales),offsets=list(ds.offsets),units=list(ds.units),descriptions=list(ds.descriptions))
        o["height_source"]=rec;save(o)
        print("V35_HEIGHT_METADATA="+json.dumps(rec,allow_nan=False),flush=True)
        assert ds.count==1 and ds.crs is not None and ds.transform.b==0 and ds.transform.d==0
        sx,sy=edges(ds.transform,ds.shape)
        crs=CRS.from_user_input(ds.crs)
        if crs.equals(CRS.from_epsg(6933),ignore_axis_order=True):
            assert 5900<=ds.transform.a<=6100 and 5900<=-ds.transform.e<=6100
        elif crs.equals(CRS.from_epsg(4326),ignore_axis_order=True):
            assert .04<=ds.transform.a<=.07 and .04<=-ds.transform.e<=.07
            assert sx.min()>=-180.0001 and sx.max()<=180.0001 and sy.min()>=-90.0001 and sy.max()<=90.0001
            proj=Transformer.from_crs(4326,6933,always_xy=True)
            sx=np.asarray(proj.transform(np.clip(sx,-180,180),np.zeros_like(sx))[0]);sy=np.asarray(proj.transform(np.zeros_like(sy),np.clip(sy,-90,90))[1])
        else:raise ValueError("unadmitted source CRS")
        a=ds.read(1,masked=True).astype(np.float64).filled(np.nan)*ds.scales[0]+ds.offsets[0]
        valid=np.isfinite(a);rec["native_finite"]=int(valid.sum())
        assert valid.sum()>100000
        assert np.min(a[valid])>=0 and np.max(a[valid])<=150,"unrecognized height encoding"
        rec["native_range_m"]=[float(np.min(a[valid])),float(np.max(a[valid]))]
        v,f=aggregate([a],valid,sx,sy,tx,ty)
    return v[...,0].ravel(),f.ravel()
def main():
    o={"status":"START","scope":"environment-only, new lidar source; no guild or bat outcomes","source_doi":DOI}
    save(o)
    try:
        check_overlap();shape,T,crs=grid(o);a=archive()
        rc=np.array(np.unravel_index(np.arange(np.prod(shape)),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        o["status"]="SOURCE_ADMISSION";save(o);h,f=height(o,*edges(T,shape))
        c=a["tree_cover_pct"];land=(a["land_fraction"]>=.5)&np.isfinite(c)
        np.savez_compressed("v35_height_cells.npz",rc=rc,lon=lon,lat=lat,height_m=h,height_valid_fraction=f,tree_cover_pct=c,land_fraction=a["land_fraction"])
        o["regions"]={}
        for r,(l,u,b,t) in REGIONS.items():
            base=land&(lon>=l)&(lon<=u)&(lat>=b)&(lat<t)
            rec={"land_cells":int(base.sum()),"coverage_by_decade":[],"cohorts":{}}
            for k in range(0,90,10):
                q=base&(abs(lat)>=k)&(abs(lat)<k+10)
                if q.any():rec["coverage_by_decade"].append({"lat_start":k,"land":int(q.sum()),"height_ge50":int((q&(f>=.5)&np.isfinite(h)).sum()),"height_ge25":int((q&(f>=.25)&np.isfinite(h)).sum())})
            for label,mask in [("primary",base&(f>=.5)),("support25",base&(f>=.25)),("woody",base&(f>=.5)&(c>=30))]:
                q=mask&np.isfinite(h)
                rec["cohorts"][label]={"cells":int(q.sum()),"metrics":{k:{str(g):stats(abs(lat[q])/10,x[q],rc[q],g,20261129+g) for g in (5,10)} for k,x in [("height_m",h),("tree_cover_pct",c)]}}
            o["regions"][r]=rec
        o["status"]="COMPLETE";save(o)
        print("V35_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
