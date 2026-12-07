"""Native four-neighbour WorldCover contact lengths, no occurrence coordinates exported."""
import hashlib,json,math,pathlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from pyproj import Transformer,Geod

OUT=pathlib.Path("prospective/macro_forest_boundary_context/results");OUT.mkdir(exist_ok=True)
STEP=1/12000;SIZE=36000
CLASSES=np.array([10,20,30,40,50,60,70,80,90,95,100])
OPEN=[20,30,40,60,100];WET=[80,90]
P=Transformer.from_crs(4326,6933,always_xy=True);I=Transformer.from_crs(6933,4326,always_xy=True)
G=Geod(ellps="WGS84")
ROOT="https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
def setup():
    p=pathlib.Path("prior/prospective/gedi_trait_macro_sdm/gedi_strict_source_block_v1.py")
    marker="# Replay all ordinary folds, and extract relative species slopes per 0.1 raw predictor unit."
    s=p.read_text();assert s.count(marker)==1
    d={"__file__":str(p),"__name__":"legacy_setup"}
    exec(compile(s.split(marker)[0],str(p),"exec"),d)
    assert int(d["valid"].sum())==1587 and int(d["mask"].sum())==28284
    return d
def geom(x,y):
    l,b,r,t=(*I.transform(x*1000,y*1000),*I.transform((x+1)*1000,(y+1)*1000))
    # Centre-assigned canonical native raster index: west=-180, north=90.
    c0,c1=math.ceil((l+180)/STEP-.5),math.ceil((r+180)/STEP-.5)
    r0,r1=math.ceil((90-t)/STEP-.5),math.ceil((90-b)/STEP-.5)
    assert c0<c1 and r0<r1 and r1-r0<300 and c1-c0<300
    return r0,r1,c0,c1
def edges(a,vertical,horizontal):
    valid=np.isin(a,CLASSES)
    result={}
    for name,other in [("wet_edge",WET),("water_edge",[80]),("wetland_edge",[90]),("open_edge",OPEN),("all_tree_edge",[v for v in CLASSES if v!=10])]:
        f=a==10;o=np.isin(a,other)
        across=(f[:,:-1]&o[:,1:])|(o[:,:-1]&f[:,1:])
        down=(f[:-1,:]&o[1:,:])|(o[:-1,:]&f[1:,:])
        assert not (across&~(valid[:,:-1]&valid[:,1:])).any()
        assert not (down&~(valid[:-1,:]&valid[1:,:])).any()
        result[name]=float((across*vertical[:,None]).sum()+(down*horizontal[:,None]).sum())
    return result
def self_test():
    v=np.array([2.,2.]);h=np.array([3.])
    assert edges(np.array([[10,80],[10,80]]),v,h)["wet_edge"]==4
    assert edges(np.array([[10,10],[30,30]]),v,h)["open_edge"]==6
    assert edges(np.array([[10,0],[0,80]]),v,h)["wet_edge"]==0
    assert edges(np.array([[10,90],[10,80]]),v,h)["wet_edge"]==4
    # Reconstructed two-tile seam counts once.
    a=np.concatenate([np.full((2,1),10),np.full((2,1),80)],axis=1)
    assert edges(a,v,h)["water_edge"]==4
def read_tile(key,parts):
    tr,tc=key;lat=90-(tr+1)*3;lon=-180+tc*3
    token=("N" if lat>=0 else "S")+f"{abs(lat):02d}"+("E" if lon>=0 else "W")+f"{abs(lon):03d}"
    url=ROOT+f"ESA_WorldCover_10m_2021_v200_{token}_Map.tif"
    result=[];hashes=hashlib.sha256()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="35",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",VSI_CACHE="TRUE",VSI_CACHE_SIZE="16777216"):
            with rasterio.open(url) as src:
                assert src.crs.to_epsg()==4326 and src.count==1
                assert src.width==SIZE and src.height==SIZE
                assert np.allclose([src.transform.a,src.transform.e,src.transform.b,src.transform.d],[STEP,-STEP,0,0],atol=1e-12,rtol=0)
                assert abs(src.transform.c-lon)<1e-8 and abs(src.transform.f-(lat+3))<1e-8
                for i,r0,r1,c0,c1 in parts:
                    a=src.read(1,window=Window(c0-tc*SIZE,r0-tr*SIZE,c1-c0,r1-r0),masked=True)
                    v=np.where(np.ma.getmaskarray(a),0,a.data).astype(np.int16)
                    assert v.shape==(r1-r0,c1-c0)
                    hashes.update(v.tobytes())
                    result.append((i,r0,r1,c0,c1,v))
        return {"tile_index":f"{tr}:{tc}","status":"read","parts":len(result),"window_sha256":hashes.hexdigest()},result
    except Exception as e:
        # No location or URL from exception text in output.
        return {"tile_index":f"{tr}:{tc}","status":"failed","parts":len(result),"error_type":type(e).__name__},[]
def main():
    self_test();g=setup();ct=g["ct"];K=g["K"];valid=g["valid"].to_numpy(bool)
    pilot=pd.read_csv(g["SRC"],low_memory=False)
    cols=[f"worldcover_class_{v}_fraction" for v in CLASSES]
    wc=pilot[K+cols+["valid_area_m2"]].drop_duplicates()
    assert not wc.duplicated(K).any()
    wc=ct[K].merge(wc,on=K,validate="one_to_one",how="left")
    expected=wc[cols].to_numpy(float)
    tasks=defaultdict(list);cells={};mat={};fill={}
    for i in np.flatnonzero(valid):
        x,y=ct.loc[i,K].astype(int);r0,r1,c0,c1=geom(x,y);cells[i]=(r0,r1,c0,c1)
        mat[i]=np.full((r1-r0,c1-c0),-1,np.int16);fill[i]=np.zeros_like(mat[i],bool)
        for tr in range(r0//SIZE,(r1-1)//SIZE+1):
            for tc in range(c0//SIZE,(c1-1)//SIZE+1):
                tasks[tr,tc].append((i,max(r0,tr*SIZE),min(r1,(tr+1)*SIZE),max(c0,tc*SIZE),min(c1,(tc+1)*SIZE)))
    assert len(tasks)<=160
    print("EDGE_SOURCE_PLAN",json.dumps({"cells":len(cells),"tiles":len(tasks),"tile_parts":sum(map(len,tasks.values()))}),flush=True)
    tilemeta=[]
    with ThreadPoolExecutor(max_workers=8) as pool:
        jobs=[pool.submit(read_tile,key,parts) for key,parts in sorted(tasks.items())]
        for n,job in enumerate(as_completed(jobs),1):
            info,parts=job.result()
            # Do not persist tile locations in the released archive.
            info.pop("tile_index")
            tilemeta.append(info)
            for i,r0,r1,c0,c1,v in parts:
                a,b,c,d=cells[i];sel=np.s_[r0-a:r1-a,c0-c:c1-c]
                assert not fill[i][sel].any()
                mat[i][sel]=v;fill[i][sel]=True
            if n%10==0 or n==len(jobs):print("EDGE_SOURCE_PROGRESS",n,len(jobs),sum(x["status"]=="read" for x in tilemeta),flush=True)
    report={"status":"EXTRACTED","cells":len(cells),"tile_count":len(tasks),"tile_read":sum(x["status"]=="read" for x in tilemeta),"tile_failed":sum(x["status"]=="failed" for x in tilemeta),"tiles":tilemeta}
    rows=[];dig=hashlib.sha256()
    for i,(r0,r1,c0,c1) in cells.items():
        a=mat[i];row={"cell_index":int(i),"support":False,"reason":"missing_tile"}
        if fill[i].all():
            lon=-180+np.arange(c0,c1+1)*STEP;lat=90-np.arange(r0,r1+1)*STEP
            xx,_=P.transform(lon,np.zeros(len(lon)));_,yy=P.transform(np.zeros(len(lat)),lat)
            area=np.outer(yy[:-1]-yy[1:],np.diff(xx));ok=np.isin(a,CLASSES);den=area[ok].sum()
            ar=np.array([area[a==v].sum() for v in CLASSES])
            diff=float(np.max(np.abs(ar/den-expected[i]))) if den>0 else np.inf
            reldiff=abs(den-wc.valid_area_m2.iloc[i])/wc.valid_area_m2.iloc[i]
            row.update(area_km2=float(den/1e6),fraction_max_abs_error=diff if np.isfinite(diff) else None,area_relative_error=float(reldiff))
            if .95<=den/1e6<=1.05 and diff<=.001 and reldiff<=.005 and np.isfinite(expected[i]).all():
                _,_,v=G.inv(np.zeros(len(lat)-1),lat[:-1],np.zeros(len(lat)-1),lat[1:])
                _,_,h=G.inv(np.zeros(len(lat)-2),lat[1:-1],np.full(len(lat)-2,STEP),lat[1:-1])
                e=edges(a,v,h);row.update({k:z/(den/1e6) for k,z in e.items()})
                row.update(support=True,reason="ok")
                dig.update(np.array([i],dtype="<i8").tobytes());dig.update(a.astype("<i2").tobytes())
            else:row["reason"]="fraction_or_area_mismatch"
        rows.append(row)
    d=pd.DataFrame(rows);d.to_csv(OUT/"edge_cells.csv",index=False)
    report.update(valid_cells=int(d.support.sum()),reasons=d.reason.value_counts().to_dict(),admitted_pixel_hash=dig.hexdigest())
    if d.support.any():
        s=d[d.support]
        report["fraction_error_max"]=float(s.fraction_max_abs_error.max())
        report["area_error_max"]=float(s.area_relative_error.max())
        report["edge_ranges"]={k:[float(s[k].min()),float(s[k].max())] for k in ["wet_edge","water_edge","wetland_edge","open_edge","all_tree_edge"]}
        report["edge_nonzero_cells"]={k:int((s[k]>0).sum()) for k in report["edge_ranges"]}
    (OUT/"source_report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("EDGE_SOURCE_RESULT",json.dumps({k:v for k,v in report.items() if k!="tiles"}),flush=True)
if __name__=="__main__":main()
