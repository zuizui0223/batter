"""V36: paired RH50/RH98 from admitted GEDI and ICESat-2 source rasters."""
import json,sys
from pathlib import Path
import numpy as np
import requests,rasterio
from rasterio.windows import Window
from pyproj import CRS,Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from macro_fd_v33_environment_gradient import grid,stats
from macro_fd_v5_structure import axis_overlap,edges,download,check_overlap
from macro_fd_v33a_cover import archive
from macro_fd_v4_global_ranges import REGIONS
OUT=Path("v36_relative_height.json")
CID="C2889522012-ORNL_CLOUD"
DOI="10.3334/ORNLDAAC/2294"
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V36_STAGE="+o["status"],flush=True)
def inventory(o):
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":CID,"page_size":2000},timeout=(20,90));r.raise_for_status()
    e=r.json()["feed"]["entry"]
    inv=[];urls={}
    for x in e:
        links=sorted({a["href"] for a in x.get("links",[]) if a.get("href","").startswith("https://") and a["href"].split("?")[0].lower().endswith(".tif") and not a.get("inherited") and "/data#" in a.get("rel","")})
        for u in links:
            n=u.split("?")[0].rsplit("/",1)[-1]
            inv.append({"granule":x["id"],"filename":n,"size_mb":x.get("granule_size")})
            urls.setdefault(n,[]).append((x["id"],u))
    o["inventory"]=inv
    print("V36_INVENTORY="+json.dumps(inv,allow_nan=False),flush=True);save(o)
    return urls
def file_info(ds):
    return dict(shape=list(ds.shape),transform=list(ds.transform),crs=str(ds.crs),bounds=list(ds.bounds),dtype=ds.dtypes[0],nodata=ds.nodata,scales=list(ds.scales),offsets=list(ds.offsets),units=list(ds.units),count=ds.count)
def aggregate_pair(f98,f50,tx,ty,source,o):
    with rasterio.open(f98) as a,rasterio.open(f50) as b:
        assert a.shape==b.shape and a.transform.almost_equals(b.transform,precision=1e-9) and a.crs==b.crs
        meta=[file_info(x) for x in (a,b)]
        o["sources"][source]["metadata"]=meta;save(o)
        print("V36_METADATA="+json.dumps(meta,allow_nan=False),flush=True)
        for s in (a,b):
            assert s.count==1 and s.crs is not None and CRS.from_user_input(s.crs).equals(CRS.from_epsg(4326),ignore_axis_order=True)
            assert abs(s.transform.a-.008983)<1e-5 and abs(s.transform.e+.008983)<1e-5 and s.transform.b==0 and s.transform.d==0
            assert s.nodata==-9999 and s.scales[0]==1 and s.offsets[0]==0 and s.dtypes[0]=="float32"
        sx,sy=edges(a.transform,a.shape)
        assert sx.min()>=-180.02 and sx.max()<=180.02 and sy.min()>=-90.02 and sy.max()<=90.02
        # Permit only tiny excess beyond physical bounds; use extrapolated
        # edge projection to preserve positive widths of the clipped edge pixel.
        pj=Transformer.from_crs(4326,6933,always_xy=True)
        sx=np.asarray(pj.transform(sx,np.zeros_like(sx))[0])
        if np.any(np.diff(sx)<=0):
            # Cylindrical equal-area x is linear in longitude. Do not wrap at dateline.
            scale=pj.transform(1.,0.)[0]
            sx=edges(a.transform,a.shape)[0]*scale
        assert np.all(np.diff(sx)>0)
        sy=np.asarray(pj.transform(np.zeros_like(sy),np.clip(sy,-90,90))[1])
        assert np.all(np.diff(sy)>0)
        wx=axis_overlap(sx,tx);wy=axis_overlap(sy,ty)
        nr,nc=len(ty)-1,len(tx)-1
        area=np.zeros((nr,nc));n98=area.copy();n50=area.copy()
        cnt={"common_finite":0,"invalid_physical":0,"accepted":0}
        for start in range(0,a.height,128):
            end=min(start+128,a.height)
            window=Window(0,start,a.width,end-start)
            h=a.read(1,window=window,masked=True).astype(np.float32).filled(np.nan)
            m=b.read(1,window=window,masked=True).astype(np.float32).filled(np.nan)
            finite=np.isfinite(h)&np.isfinite(m)
            good=finite&(h>=0)&(h<=150)&(m>=0)&(m<=h)
            cnt["common_finite"]+=int(finite.sum());cnt["invalid_physical"]+=int((finite&~good).sum());cnt["accepted"]+=int(good.sum())
            yy=wy[:,a.height-end:a.height-start]
            for arr,data in [(area,good),(n98,np.where(good,h,0)),(n50,np.where(good,m,0))]:
                horiz=(wx@data.astype(float).T).T
                arr+=yy@horiz[::-1]
        den=np.outer(np.diff(ty),np.diff(tx))
        f=(area/den)[::-1].ravel()
        assert np.isfinite(f).all() and f.min()>=-1e-10 and f.max()<=1+1e-8
        h=np.divide(n98,area,out=np.full_like(area,np.nan),where=area>0)[::-1].ravel()
        m=np.divide(n50,area,out=np.full_like(area,np.nan),where=area>0)[::-1].ravel()
        assert np.all(m[np.isfinite(m)]<=h[np.isfinite(m)]+1e-8)
        o["sources"][source]["pixel_counts"]=cnt
        assert cnt["accepted"]>0
        return h,m,f
def main():
    o={"status":"START","scope":"environment-only; not stitched seamless measurement or realized flight volume","source_doi":DOI,"collection":CID,"sources":{}};save(o)
    try:
        check_overlap();shape,T,crs=grid(o);a=archive()
        rc=np.array(np.unravel_index(np.arange(np.prod(shape)),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        tx,ty=edges(T,shape)
        o["status"]="INVENTORY";save(o);urls=inventory(o)
        import earthaccess
        auth=earthaccess.login(strategy="environment",persist=False);assert auth.authenticated
        session=earthaccess.get_requests_https_session();data={}
        for source in ("gedi","icesat"):
            rec={};o["sources"][source]=rec;paths=[]
            for metric in ("rh98","rh50"):
                prefix={"gedi":"gedi","icesat":"icesat2"}[source]
                name=f"{prefix}_{metric}_1000m.tif"
                entries=urls.get(name,[])
                assert len(entries)==1,"exact granule not unique: "+name
                gid,url=entries[0];p=Path(name)
                o["status"]="DOWNLOAD_"+source+"_"+metric;save(o)
                r=download(session,url,p,2*1024**3);r["granule"]=gid;r["filename"]=name;rec[metric]=r;paths.append(p)
                save(o)
            o["status"]="AGGREGATE_"+source;save(o)
            data[source]=aggregate_pair(*paths,tx,ty,source,o)
            for p in paths:p.unlink()
            h,m,f=data[source];rec["finite_cells"]=int(np.isfinite(h).sum());rec["support50_cells"]=int((f>=.5).sum());save(o)
            np.savez_compressed("v36_"+source+"_cells.npz",rc=rc,lon=lon,lat=lat,rh98=h,rh50=m,valid_fraction=f)
        gh,gm,gf=data["gedi"];ih,im,inf=data["icesat"]
        cover=a["tree_cover_pct"];land=(a["land_fraction"]>=.5)&np.isfinite(cover)
        overlap=land&(lat>=50)&(lat<52)&(gf>=.25)&(inf>=.25)&np.isfinite(gh)&np.isfinite(ih)
        o["overlap"]={"cells":int(overlap.sum())}
        if overlap.any():
            for label,x,y in [("rh98",gh,ih),("rh50",gm,im)]:
                d=y[overlap]-x[overlap]
                o["overlap"][label]={"mean_icesat_minus_gedi":float(d.mean()),"mean_absolute_difference":float(np.abs(d).mean())}
        north=lat>=51
        h=np.where(north,ih,gh);m=np.where(north,im,gm);f=np.where(north,inf,gf)
        # Do not extrapolate southern source beyond documented GEDI domain.
        h[lat< -51.6]=np.nan;m[lat< -51.6]=np.nan;f[lat< -51.6]=0
        ratio=np.divide(m,h,out=np.full_like(h,np.nan),where=np.isfinite(h)&(h>=5))
        np.savez_compressed("v36_stitched_cells.npz",rc=rc,lon=lon,lat=lat,rh98=h,rh50=m,rh50_rh98_ratio=ratio,valid_fraction=f,source=np.where(north,2,1),tree_cover_pct=cover,land_fraction=a["land_fraction"])
        o["regions"]={}
        for r,(l,u,b,t) in REGIONS.items():
            base=land&(lon>=l)&(lon<=u)&(lat>=b)&(lat<t)
            rec={"land_cells":int(base.sum()),"coverage_by_decade":[],"cohorts":{}}
            for k in range(0,90,10):
                q=base&(abs(lat)>=k)&(abs(lat)<k+10)
                if q.any():rec["coverage_by_decade"].append({"lat_start":k,"land":int(q.sum()),"height_ge50":int((q&(f>=.5)&np.isfinite(h)).sum()),"height_ge25":int((q&(f>=.25)&np.isfinite(h)).sum()),"icesat_cells":int((q&north).sum())})
            for label,threshold in [("primary",.5),("support25",.25)]:
                q=base&(f>=threshold)&np.isfinite(h)&np.isfinite(m)
                z=q&np.isfinite(ratio)
                rec["cohorts"][label]={"cells":int(q.sum()),"ratio_cells":int(z.sum()),"metrics":{k:{str(g):stats(abs(lat[mask])/10,x[mask],rc[mask],g,20261129+g) for g in (5,10)} for k,x,mask in [("rh98",h,q),("rh50",m,q),("cover_on_height_support",cover,q),("rh50_rh98_ratio",ratio,z),("cover_on_ratio_support",cover,z),("rh98_on_ratio_support",h,z)]}}
            o["regions"][r]=rec
        o["status"]="COMPLETE";save(o)
        print("V36_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
