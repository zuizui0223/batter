"""V33 stage A: environment-only latitude gradient, no bat traits or outcome data."""
import gzip, hashlib, json, os, re, sys
from pathlib import Path
import numpy as np
import requests, rasterio
from rasterio.warp import reproject, Resampling
from pyproj import CRS, Transformer
sys.path.insert(0,str(Path(__file__).resolve().parent))
from macro_fd_v5_structure import aggregate, edges, download, check_overlap
from macro_fd_v4_global_ranges import REGIONS, PIN, git, blob
OUT=Path("v33_stage_a.json")
HEIGHT="https://landscape.jpl.nasa.gov/data/global/Simard_Pinto_3DGlobalVeg_JGR.tif.gz"
VCF="C2763266333-LPCLOUD"
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33_STAGE="+o["status"],flush=True)
def grid(o):
    p=Path("phylacine");assert git(p,"rev-parse","HEAD").decode().strip()==PIN
    f=sorted((p/"Data/Ranges/Current").glob("*.tif"))[0]
    rel=str(f.relative_to(p))
    sha=git(p,"rev-parse","HEAD:"+rel).decode().strip()
    assert blob(f.read_bytes())==sha
    with rasterio.open(f) as s:
        shape,T,crs=s.shape,s.transform,s.crs
        assert CRS.from_user_input(crs).equals(CRS.from_epsg(6933),ignore_axis_order=True)
        assert abs(T.a-96500)<1000 and abs(T.e+96500)<1000 and T.b==T.d==0
    o["grid"]={"shape":list(shape),"transform":list(T),"crs":str(crs),"source_blob":sha,"reference_raster":rel}
    return shape,T,crs
def cover(o):
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":VCF,"page_size":100},timeout=45);r.raise_for_status()
    entries=r.json()["feed"]["entry"]
    hit=[e for e in entries if re.search(r"VCF5KYR[_.]2005001",e.get("title","")) or re.search(r"VCF5KYR[_.]2005001",e.get("producer_granule_id",""))]
    assert len(hit)==1,"2005 granule not unique"
    e=hit[0]; urls=sorted({l["href"] for l in e.get("links",[]) if l.get("href","").startswith("https://") and l["href"].endswith(".tif") and "/data#" in l.get("rel","") and not l.get("inherited")})
    assert len(urls)==1,"data URL not unique"
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False)
    assert auth.authenticated
    p=Path("v33_cover.tif");rec=download(earthaccess.get_requests_https_session(),urls[0],p,250*1024**2)
    rec.update(granule_id=e.get("id"),title=e.get("title"),doi="10.5067/MEaSUREs/VCF/VCF5KYR.001")
    with rasterio.open(p) as s:
        rec.update(count=s.count,shape=list(s.shape),crs=str(s.crs),transform=list(s.transform),bounds=list(s.bounds),descriptions=list(s.descriptions),dtypes=list(s.dtypes),scales=list(s.scales),offsets=list(s.offsets),nodata=s.nodata,driver=s.driver)
        o["cover"]=rec
        print("V33_COVER_METADATA="+json.dumps(rec,allow_nan=False),flush=True)
        save(o)
        assert s.count==3, "VCF band count mismatch"
        assert s.shape==(3600,7200), "VCF shape mismatch"
        assert rec["sha256"]=="9f9971d07bbc4b94103b087232d6119b081b80d67ab7ed40dee78d9e8cb6eed5"
        assert s.crs is not None and s.crs.is_geographic
        assert "Clarke 1866" in str(s.crs) and "Not_specified" in str(s.crs)
        assert np.allclose(list(s.bounds),[-180,-90,180,90],atol=1e-8)
        assert list(s.descriptions)==["Percent_TreeCover","Percent_NonTree_Vegetation","Percent_NonVegetated"]
        rec["coordinate_assumption"]="Native geographic pixel coordinates treated as nominal WGS84 longitude/latitude for ~96 km aggregation; unspecified datum precludes exact datum transformation. Not an assertion of CRS equivalence."
        assert abs(s.transform.a-.05)<1e-8 and abs(s.transform.e+.05)<1e-8
        assert all(z==1 for z in s.scales) and all(z==0 for z in s.offsets)
        T=s.transform;rec.update(descriptions=list(s.descriptions),dtypes=list(s.dtypes),nodata=s.nodata)
        a=s.read(masked=True).astype(np.float32).filled(np.nan)
    total=a.sum(0)
    land=np.isfinite(a).all(0)&(a>=0).all(0)&(a<=100).all(0)&(total>=95)&(total<=105)
    rec["valid_land_pixels"]=int(land.sum());rec["zero_sum_pixels"]=int((total==0).sum())
    assert land.sum()>2_000_000
    o["cover"]=rec
    return a[0],land,T
def height(o,shape,T):
    p=Path("v33_height.tif.gz");rec=download(requests,HEIGHT,p,200*1024**2)
    q=Path("v33_height.tif");h=hashlib.sha256();n=0
    with gzip.open(p,"rb") as f,q.open("wb") as w:
        while True:
            b=f.read(1024**2)
            if not b:break
            n+=len(b);assert n<3*1024**3
            h.update(b);w.write(b)
    rec.update(uncompressed_bytes=n,uncompressed_sha256=h.hexdigest(),doi="10.1029/2011JG001708")
    with rasterio.open(q) as s:
        rec.update(count=s.count,shape=list(s.shape),crs=str(s.crs),transform=list(s.transform),bounds=list(s.bounds),nodata=s.nodata,dtype=s.dtypes[0],scales=list(s.scales),offsets=list(s.offsets))
        o["height"]=rec
        print("V33_HEIGHT_METADATA="+json.dumps(rec,allow_nan=False),flush=True)
        save(o)
        assert s.count==1 and s.crs is not None and CRS.from_user_input(s.crs).equals(CRS.from_epsg(4326),ignore_axis_order=True) and s.scales[0]==1 and s.offsets[0]==0
        rec.update(shape=list(s.shape),transform=list(s.transform),nodata=s.nodata,dtype=s.dtypes[0])
        out=np.full(shape,np.nan,dtype=np.float32)
        reproject(rasterio.band(s,1),out,src_transform=s.transform,src_crs=s.crs,src_nodata=s.nodata,dst_transform=T,dst_crs="EPSG:4326",dst_nodata=np.nan,resampling=Resampling.average,num_threads=2,warp_mem_limit=256)
    rec["coarse_out_of_range"]=int((np.isfinite(out)&((out<0)|(out>100))).sum())
    assert rec["coarse_out_of_range"]==0,"invalid height values"
    o["height"]=rec
    return out
def stats(x,y,rc,g,seed):
    _,inv,n=np.unique(rc//g,axis=0,return_inverse=True,return_counts=True)
    if len(n)<5 or len(x)<30:return {"status":"SUPPORT_STOP","cells":len(x),"blocks":len(n)}
    a=np.c_[x,x*x,y,x*y];m=np.zeros((len(n),4));np.add.at(m,inv,a);m/=n[:,None]
    def slope(z):
        var=z[...,1]-z[...,0]**2
        return np.divide(z[...,3]-z[...,0]*z[...,2],var,out=np.full_like(var,np.nan),where=var>1e-12)
    s=float(slope(m.mean(0)));assert np.isfinite(s)
    rng=np.random.default_rng(seed);boot=slope(m[rng.integers(len(n),size=(1999,len(n)))].mean(1));boot=boot[np.isfinite(boot)]
    assert len(boot)>=1900
    bins=[]
    for k in range(0,90,10):
        z=(x*10>=k)&(x*10<k+10)
        if z.any():bins.append({"lat_start":k,"cells":int(z.sum()),"mean":float(y[z].mean())})
    return {"status":"SCORED","cells":len(x),"blocks":len(n),"slope_per_10deg":s,"ci95":np.quantile(boot,[.025,.975]).tolist(),"bins":bins}
def main():
    o={"status":"START","scope":"environment only, all land in frozen region rectangles; no guild outcomes read","choices":{"year":2005,"land":"VCF three bands sum 95..105 and each 0..100; water zero-sum excluded","forest_only_height":"VCF native 0.05 degree tree cover >=30%; mean height conditional on those land pixels; not measured clutter","minimum_land_fraction":.5,"minimum_forest_fraction_for_height":.05,"weights":"equal spatial block then cell; 1999 block bootstrap; 5x5 and 10x10 native blocks","height_resampling":"average to VCF grid then projected axis overlap; approximation within 0.05-degree cells"}}
    save(o)
    try:
        check_overlap();shape,T,crs=grid(o);tx,ty=edges(T,shape)
        o["status"]="COVER_DOWNLOAD";save(o);c,land,src=cover(o)
        sx,sy=edges(src,c.shape);pj=Transformer.from_crs(4326,6933,always_xy=True)
        sx=np.asarray(pj.transform(sx,np.zeros_like(sx))[0]);sy=np.asarray(pj.transform(np.zeros_like(sy),sy)[1])
        o["status"]="AGGREGATION";save(o)
        a,lf=aggregate([c],land,sx,sy,tx,ty);a=a[...,0]
        rc=np.array(np.unravel_index(np.arange(np.prod(shape)),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        vals={"tree_cover_pct":(a,lf>=.5)}
        o["regions"]={}
        for name,(l,u,b,t) in REGIONS.items():
            region=(lon>=l)&(lon<=u)&(lat>=b)&(lat<t)
            q=region&(lf.ravel()>=.5)&np.isfinite(a.ravel())
            o["regions"][name]={"land_cells":int(q.sum()),"metrics":{"tree_cover_pct":{str(g):stats(abs(lat[q])/10,a.ravel()[q],rc[q],g,20261129+g) for g in (5,10)}}}
        np.savez_compressed("v33_environment_cells.npz",rc=rc,lon=lon,lat=lat,tree_cover_pct=a.ravel(),land_fraction=lf.ravel())
        o["status"]="COVER_SCORED";save(o)
        print("V33_COVER_RESULT="+json.dumps(o["regions"],allow_nan=False),flush=True)
        o["status"]="HEIGHT_DOWNLOAD";save(o);h=height(o,c.shape,src)
        hh,hf=aggregate([h],land&np.isfinite(h),sx,sy,tx,ty);hh=hh[...,0]
        forest=land&(c>=30)&np.isfinite(h)
        fh,ff=aggregate([h],forest,sx,sy,tx,ty);fh=fh[...,0]
        vals={"tree_cover_pct":(a,lf>=.5),"all_land_height_m":(hh,(lf>=.5)&(hf>=.5)),"forest_height_m":(fh,(lf>=.5)&(ff>=.05))}
        np.savez_compressed("v33_environment_cells.npz",rc=rc,lon=lon,lat=lat,tree_cover_pct=a.ravel(),land_fraction=lf.ravel(),all_land_height_m=hh.ravel(),height_valid_fraction=hf.ravel(),forest_height_m=fh.ravel(),forest_valid_fraction=ff.ravel())
        o["regions"]={}
        for name,(l,u,b,t) in REGIONS.items():
            region=(lon>=l)&(lon<=u)&(lat>=b)&(lat<t);r={"land_cells":int((region&(lf.ravel()>=.5)).sum()),"metrics":{}}
            for metric,(y,valid) in vals.items():
                q=region&valid.ravel()&np.isfinite(y.ravel());r["metrics"][metric]={str(g):stats(abs(lat[q])/10,y.ravel()[q],rc[q],g,20261129+g) for g in (5,10)}
            o["regions"][name]=r
        o["status"]="COMPLETE";save(o)
        print("V33_A_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
