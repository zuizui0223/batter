"""V95 — acquire the original sixteen absolute-height GEDI density layers."""
import hashlib,io,json,os,zipfile
from pathlib import Path
import numpy as np,pandas as pd,requests,rasterio
OUT=Path("v95b_absolute_profile");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"0e6178ac4caaff903e2051452dd22aaf3ec1365d","original_protocol":"67785a7752ba2b83042892b84e998f78f684f43c","doi":"10.3334/ORNLDAAC/2339","collection":"C3043630107-ORNL_CLOUD","scope":"gridded mean plant-area density at absolute heights above ground, NOT free-air volume or bat altitude"}
SOURCES=[
("membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7","macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e"),
("availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1","macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"),
("environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")]
REG={"North_America","East_Asia","South_America","Africa"}
HEIGHT=np.arange(0,81,5,dtype=np.int16)
IDS=["G3258087087-ORNL_CLOUD","G3258087405-ORNL_CLOUD","G3258087666-ORNL_CLOUD","G3258087266-ORNL_CLOUD","G3258087584-ORNL_CLOUD","G3258087678-ORNL_CLOUD","G3258087079-ORNL_CLOUD","G3258087962-ORNL_CLOUD","G3258087675-ORNL_CLOUD","G3258087595-ORNL_CLOUD","G3258087395-ORNL_CLOUD","G3258088138-ORNL_CLOUD","G3258087778-ORNL_CLOUD","G3258087517-ORNL_CLOUD","G3258087065-ORNL_CLOUD","G3258087835-ORNL_CLOUD"]
def ck(x,m):
    if not x:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def save():
    p=OUT/"receipt.tmp";p.write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n");p.replace(OUT/"receipt.json");print("V95_STAGE",R["status"],flush=True)
def load():
    arr=[];prior=None
    for f,zpin,n,pin in SOURCES:
        b=Path(f).read_bytes();ck(sha(b)==zpin,"archive "+f)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            ck(z.testzip() is None,"CRC "+f);b=z.read(n);ck(sha(b)==pin,"member "+n)
            with np.load(io.BytesIO(b),allow_pickle=False) as a:arr.append({k:a[k].copy() for k in a.files})
            if prior is None:
                b=z.read("macro_fd_v51b_support_result.json");ck(sha(b)=="c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b","prior support");prior=json.loads(b)
    M,A,E=arr
    ck(all(np.array_equal(A[k],E[k]) for k in ["row","col","region","regions"]),"environment grid")
    ck(sha(np.c_[A["row"],A["col"],A["region"]].astype("<i4").tobytes())==str(M["grid_sha256"])=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid hash")
    ck(A["row"].shape==(167361,) and len(M["names"])==160 and E["values"].shape==(167361,11) and np.isfinite(E["values"]).all(),"grid dimensions")
    ck(tuple(A["shape"])==(965,2881) and int(A["epsg"])==6933,"native CRS and shape")
    checks=0
    for guard in ["guard24","guard12"]:
        ck(M[guard].shape==(160,167361) and set(np.unique(M[guard]))=={-1,0,1},"map labels")
        for k,r in enumerate(A["regions"]):
            a=M[guard][:,A["region"]==k]
            for j,s in enumerate(M["names"]):
                c=prior["geometry_audit"][s]["cell_membership_counts"][guard[-2:]][r]
                ck({n:int(np.sum(a[j]==v)) for n,v in [("inside",1),("outside",-1),("ambiguous",0)]}==c,"map census");checks+=3
    R["input_census"]={"cells":len(A["row"]),"taxa":160,"membership_checks":checks,"regions":{str(r):int((A["region"]==k).sum()) for k,r in enumerate(A["regions"])},"transform":A["transform"].tolist(),"epsg":int(A["epsg"])}
    return A,E
def catalog():
    u="https://cmr.earthdata.nasa.gov/search/granules.json"
    r=requests.get(u,params={"collection_concept_id":R["collection"],"page_size":2000},timeout=(20,90));r.raise_for_status()
    entries=r.json()["feed"]["entry"];ans=[]
    ck(len(entries)==738 and len({e["id"] for e in entries})==738,"catalog census")
    ck(r.headers.get("CMR-Hits")=="738","catalog total")
    for z in HEIGHT[:-1]:
        name=f"gediv002_pavd-{z}-{z+5}_vf_20190417_20230316_12000m.tif"
        hits=[x for x in entries if x.get("title","").endswith(name)]
        ck(len(hits)==1,"exact catalog granule "+name)
        e=hits[0];ck(e["id"]==IDS[int(z)//5],"pinned granule ID "+name);links=sorted({v["href"] for v in e.get("links",[]) if v.get("href","").startswith("https://") and v["href"].split("?")[0].endswith("/"+name) and not v.get("inherited") and "/data#" in v.get("rel","")})
        ck(len(links)==1,"unique official data link "+name)
        ans.append((int(z),name,e,links[0]))
    R["catalog"]=[{"lower_m":z,"upper_m":z+5,"name":name,"granule":e["id"],"title":e["title"],"catalog_size_MB":e.get("granule_size"),"updated":e.get("updated")} for z,name,e,_ in ans]
    ck(len({x[2]["id"] for x in ans})==16,"unique granules");return ans
def download(session,url,p,cap):
    h=hashlib.sha256();n=0
    with session.get(url,stream=True,timeout=(20,120)) as q:
        q.raise_for_status();ck(not q.headers.get("Content-Type","").lower().startswith("text/html"),"HTML not raster")
        with p.open("wb") as out:
            for b in q.iter_content(1024*1024):
                if not b:continue
                n+=len(b);ck(n<=cap,"per-file or total byte budget");out.write(b);h.update(b)
        content_length=q.headers.get("Content-Length")
        if content_length and not q.headers.get("Content-Encoding"):ck(n==int(content_length),"content length")
    ck(n>0,"empty file");return n,h.hexdigest()
def extract(p,A):
    with rasterio.open(p) as s:
        ck(s.crs.to_epsg()==6933 and s.shape==tuple(A["shape"]) and s.count==8 and np.array_equal(np.array(tuple(s.transform)[:6]),A["transform"]),"exact grid "+p.name)
        ck(s.nodata==-9999,"nodata metadata")
        bands={}
        for j,desc in enumerate(s.descriptions,1):
            t=s.tags(j);labs={str(x).strip().lower().replace(" ","_") for x in [desc or "",t.get("name",""),t.get("long_name",""),t.get("DESCRIPTION","")]}
            for k,ls in [("mean",{"mean","arithmetic_mean"}),("count",{"countf","shot_count","count","number_of_shots"})]:
                if labs&ls:ck(k not in bands,"duplicate band "+k);bands[k]=j
        ck(set(bands)=={"mean","count"} and len(set(bands.values()))==2 and all(s.scales[j-1]==1 and s.offsets[j-1]==0 for j in bands.values()),"mean/count band semantics")
        raw=s.read([bands["mean"],bands["count"]],masked=True).astype(float).filled(np.nan)
        v,c=raw[:,A["row"],A["col"]]
        valid=np.isfinite(v)&(v>=0)&np.isfinite(c)&(c>=10)&(abs(c-np.rint(c))<1e-5)
        # Preserve count wherever finite, including insufficient counts; invalid mean support is NaN.
        ck(np.all(c[np.isfinite(c)]>=0),"negative shot counts")
        return np.where(valid,v,np.nan),c,valid,{"band_lookup":bands,"descriptions":list(s.descriptions),"native_valid":int((np.isfinite(raw[0])&(raw[0]>=0)&np.isfinite(raw[1])&(raw[1]>=10)&(abs(raw[1]-np.rint(raw[1]))<1e-5)).sum()),"finite_nonnegative_mean":int((np.isfinite(v)&(v>=0)).sum())}
def stats(x):
    return {"n":len(x),"mean":float(np.mean(x)),"median":float(np.median(x)),"p05":float(np.quantile(x,.05)),"p95":float(np.quantile(x,.95))} if len(x) else None
def main():
    A,E=load();R["status"]="CATALOG";save();ans=catalog();save()
    ck(bool(os.getenv("EARTHDATA_TOKEN")),"Earthdata authorized environment missing")
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False);ck(auth.authenticated,"Earthdata login")
    session=earthaccess.get_requests_https_session()
    n=len(A["row"]);mean=np.full((n,16),np.nan);count=mean.copy();valid=np.zeros((n,16),bool)
    R["sources"]=[];total=0;layer=[]
    for k,(z,name,e,url) in enumerate(ans):
        R["status"]="ACQUIRE_"+str(z);save()
        p=Path(name)
        try:
            size,digest=download(session,url,p,min(160*1024**2,2*1024**3-total));total+=size
            mean[:,k],count[:,k],valid[:,k],meta=extract(p,A)
            R["sources"].append({"name":name,"granule":e["id"],"bytes":size,"sha256":digest,**meta})
            for r in ["all",*A["regions"].tolist()]:
                mask=np.ones(n,bool) if r=="all" else A["regions"][A["region"]]==r
                use=mask&valid[:,k];x=mean[use,k]
                layer.append({"region":r,"lower_m":z,"upper_m":z+5,"cells":int(mask.sum()),"valid":int(use.sum()),"zero":int((x==0).sum()),"missing":int((mask&~valid[:,k]).sum()),"mean_PAVD":float(x.mean()) if len(x) else None,"median_PAVD":float(np.median(x)) if len(x) else None,"mean_shot_count":float(count[use,k].mean()) if len(x) else None})
            pd.DataFrame(layer).to_csv(OUT/"layer_census.csv",index=False);save()
        finally:
            p.unlink(missing_ok=True)
    complete=valid.all(1)&(np.nansum(mean,axis=1)>0);idx=np.flatnonzero(complete)
    integrated=np.full(n,np.nan);center=integrated.copy();effective=integrated.copy()
    x=mean[idx];summed=x.sum(1);pr=x/summed[:,None];integrated[idx]=5*summed
    center[idx]=pr@((HEIGHT[:-1]+HEIGHT[1:])/2);lg=np.zeros_like(pr);np.log(pr,out=lg,where=pr>0);effective[idx]=np.exp(-(pr*lg).sum(1))
    ck(np.allclose(pr.sum(1),1,atol=1e-12) and np.all((center[idx]>=2.5)&(center[idx]<=77.5)) and np.all((effective[idx]>=1-1e-12)&(effective[idx]<=16+1e-12)),"profile descriptors")
    R["profiles"]={};pai=np.expm1(E["values"][:,9])
    for r in ["all",*A["regions"].tolist()]:
        mask=np.ones(n,bool) if r=="all" else A["regions"][A["region"]]==r
        q=mask&complete;z=mask&valid.all(1);eq=q&(count==count[:,0,None]).all(1)
        R["profiles"][r]={"cells":int(mask.sum()),"all_bins_supported":int(z.sum()),"complete_positive":int(q.sum()),"complete_fraction":float(q.sum()/mask.sum()),"all_counts_equal":int(eq.sum()),"integrated_density_index":stats(integrated[q]),"foliage_center_m":stats(center[q]),"effective_bins":stats(effective[q]),"integrated_minus_cached_PAI":stats(integrated[q]-pai[q]),"integrated_over_cached_PAI":stats(integrated[q&(pai>0)]/pai[q&(pai>0)])}
    R["total_source_bytes"]=total;R["common_support_pass"]=all(R["profiles"][r]["complete_fraction"]>=.7 and R["profiles"][r]["complete_positive"]>=100 for r in REG)
    np.savez_compressed(OUT/"gedi_absolute_profiles.npz",row=A["row"],col=A["col"],region=A["region"],regions=A["regions"],transform=A["transform"],shape=A["shape"],epsg=A["epsg"],height_edges_m=HEIGHT,mean_PAVD=mean,count=count,valid=valid,complete=complete,integrated_density_index=integrated,foliage_center_m=center,effective_bins=effective)
    R["cube_sha256"]=sha((OUT/"gedi_absolute_profiles.npz").read_bytes());R["layer_census_sha256"]=sha((OUT/"layer_census.csv").read_bytes());R["status"]="CUBE_READY" if R["common_support_pass"] else "COMMON_SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except requests.HTTPError as e:
        http=e.response.status_code if e.response is not None else None
        R.update(failed_at=R["status"],status="PUBLIC_ACCESS_STOP" if http in (401,403,429) else "HTTP_STOP",http_status=http);save();raise SystemExit(1)
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,ValueError) else None);save();raise
