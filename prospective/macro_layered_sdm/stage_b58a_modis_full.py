"""B58A full environment-only MODIS acquisition and aggregation.
Modes: inventory, shard, merge. No richness values or association scoring.
Each stage requires an immutable source receipt, and each shard emits
per-tile area totals and a complete hash/coverage manifest.
"""
import hashlib,io,json,math,os,re,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from stage_b58a_modis_area_pilot import (BACK,TO,archive,hdf,check_geometry,
    intersection_area,summarize,require,sha)

ROOT,OUT=map(Path,sys.argv[1:3]); OUT.mkdir(parents=True,exist_ok=True)
MODE=sys.argv[3]; SHARDS=12
PARENT_PIN="334c44dfb3d0f0199d8429826347eb33890a30f41dd064f806758ccf755ebe6c"
SOURCE_PIN="428f9c4df4cf26f10d4630463c46d4bab3b7cb5c231bb362eb1bf23bc2478298"
PRODUCTS=[("MCD12Q1",2021)]+[("MOD17A3HGF",y) for y in [2019,2020,2021]]
def save(p,obj): p.write_text(json.dumps(obj,indent=2,allow_nan=False,default=str))
def inputs():
    aud=archive(ROOT/"audit.zip",PARENT_PIN,["source_audit.json","environment_parent_pre_modis.csv"])
    src=archive(ROOT/"modis.zip",SOURCE_PIN,["modis_source_receipt.json","modis_catalog.json"])
    ar=json.loads(aud["source_audit.json"]); sr=json.loads(src["modis_source_receipt.json"])
    require(sr["status"]=="SAMPLES_VERIFIED" and len(sr["samples"])==4,"source sample gate")
    d=pd.read_csv(io.BytesIO(aud["environment_parent_pre_modis.csv"]))
    d=d[d.pre_modis_support].copy().sort_values("parent_id").reset_index(drop=True)
    require(len(d)==3825 and d.parent_id.is_unique,"frozen parent roster")
    dx=abs(ar["range_transform"][0]);dy=abs(ar["range_transform"][4])
    return d,dx,dy,json.loads(src["modis_catalog.json"]),sr
def tilekey(h,v): return f"h{h:02d}v{v:02d}"
def inventory():
    d,dx,dy,cat,sr=inputs()
    # Pilot receipt is supplied by its exact successful run, not a score-dependent tile.
    pilot=json.loads((ROOT/"pilot_receipt.json").read_text())
    require(pilot["status"]=="PASS" and pilot["effect_scoring"] is False and pilot["sample_tile"]=="h12v09","pilot passed")
    require(pilot["quadrature_subintervals_per_row"]==8,"repaired quadrature")
    x0,y0,x1,y1=map(float,pilot["tile_bounds"])
    sx=x1-x0;sy=y1-y0;origin_x=x0-12*sx;origin_y=y1+9*sy
    require(abs(sx-1111950.519667)<.01 and abs(sy-sx)<.01,"tile grid size")
    cmap={}
    for a in cat:
        key=(a["product"],int(a["year"]),a["tile"])
        require(key not in cmap,"unique catalog")
        cmap[key]=a
    require(len(cmap)==1185,"frozen catalog total")
    def tile_bounds(h,v):
        l=origin_x+h*sx;t=origin_y-v*sy
        return (l,t-sy,l+sx,t)
    pairs=[];maxerr=0
    for r in d.itertuples():
        rect=(r.x-dx/2,r.y-dy/2,r.x+dx/2,r.y+dy/2)
        L,B,R,T=rect
        yy=[B,T]+([0.] if B<0<T else [])
        xb=BACK.transform(np.full(len(yy),L),np.array(yy))
        xt=BACK.transform(np.full(len(yy),R),np.array(yy))
        lo=min(xb[0]);hi=max(xt[0]);b=min(xb[1]);t=max(xb[1])
        hs=range(max(0,int(math.floor((lo-origin_x)/sx))),min(35,int(math.floor((hi-origin_x)/sx)))+1)
        vs=range(max(0,int(math.floor((origin_y-t)/sy))),min(17,int(math.floor((origin_y-b)/sy)))+1)
        total=0.
        for h in hs:
            for v in vs:
                bounds=tile_bounds(h,v); area=float(intersection_area(bounds,rect))
                if area<=0:continue
                total+=area
                pairs.append({"parent_id":int(r.parent_id),"tile":tilekey(h,v),"bounds":list(bounds),"rect":list(rect),"reference_area":area})
        err=abs(total-dx*dy)/(dx*dy);maxerr=max(maxerr,err)
        require(err<=1e-6,f"parent tile closure {r.parent_id}: {err}")
    tiles={}
    for p in pairs:
        k=p["tile"]
        if k not in tiles:
            files=[cmap.get((p0,y,k)) for p0,y in PRODUCTS]
            tiles[k]={"tile":k,"bounds":p["bounds"],"files":files,"pairs":[]}
        tiles[k]["pairs"].append({k0:p[k0] for k0 in ("parent_id","rect","reference_area")})
    # Deterministic greedy cost balancing using catalog sizes and geometry work,
    # never richness or the response. Every tile appears in exactly one shard.
    cost=[0.]*SHARDS;assign=[[] for _ in range(SHARDS)]
    def expense(a):
        return sum(float(f["catalog_size_MB"] or 0) for f in a["files"] if f is not None)+len(a["pairs"])*2
    for a in sorted(tiles.values(),key=lambda a:(-expense(a),a["tile"])):
        j=int(np.argmin(cost));assign[j].append(a);cost[j]+=expense(a)
    require(sum(map(len,assign))==len(tiles) and all(assign),"shard inventory")
    obj={"stage":"B58A inventory","effect_scoring":False,"parents":len(d),"parent_area_m2":dx*dy,
         "source_audit_pin":PARENT_PIN,"source_catalog_pin":SOURCE_PIN,
         "tiles":len(tiles),"pairs":len(pairs),"max_reference_parent_area_error":maxerr,
         "available_LC_tiles":sum(a["files"][0] is not None for a in tiles.values()),
         "missing_LC_tiles":[a["tile"] for a in tiles.values() if a["files"][0] is None],
         "available_files_by_product_year":{f"{p}_{y}":sum(a["files"][i] is not None for a in tiles.values()) for i,(p,y) in enumerate(PRODUCTS)},
         "shards":assign}
    save(OUT/"inventory.json",obj)
    print("B58A_INVENTORY",json.dumps({k:v for k,v in obj.items() if k!="shards"}),flush=True)
    print("B58A_SHARDS",[len(a) for a in assign],flush=True)
def download(session,item,dest):
    h=hashlib.sha256();n=0
    with session.get(item["url"],stream=True,timeout=(20,120)) as r:
        r.raise_for_status()
        require(not r.headers.get("Content-Type","").lower().startswith("text/html"),"HTML not HDF")
        with dest.open("wb") as f:
            for a in r.iter_content(1024*1024):
                if a:
                    n+=len(a);require(n<=100*1024**2,"file byte budget")
                    h.update(a);f.write(a)
    with dest.open("rb") as f:require(f.read(4)==b"\x0e\x03\x13\x01","HDF4 signature")
    return {"bytes":n,"sha256":h.hexdigest()}
def get_inventory():
    raw=(ROOT/"inventory.json").read_bytes();a=json.loads(raw)
    require(a["stage"]=="B58A inventory" and a["effect_scoring"] is False and a["parents"]==3825 and len(a["shards"])==SHARDS,"inventory format")
    return a,sha(raw)
def shard():
    a,pin=get_inventory(); sid=int(sys.argv[4]);require(0<=sid<SHARDS,"shard ID")
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False);require(auth.authenticated,"Earthdata auth")
    session=earthaccess.get_requests_https_session()
    receipts=[];rows=[];maxerr=0.;maxconv=0.
    for t in a["shards"][sid]:
        tile=t["tile"];fs=t["files"];geom=None;lc=None;npp={};src=[]
        # If LC absent no usable terrestrial denominator exists. All intersections
        # still contribute to geometry support; do not mark them as water or NPP zero.
        if fs[0] is not None:
            for i,item in enumerate(fs):
                if item is None:continue
                p,y=PRODUCTS[i]
                require(item["product"]==p and int(item["year"])==y and item["tile"]==tile,"catalog identity")
                dest=ROOT/item["title"]
                try:
                    z=download(session,item,dest)
                    fields=["LC_Type1","QC","LW"] if i==0 else ["Npp_500m","Npp_QC_500m"]
                    g,arr,att=hdf(dest,fields)
                    require(np.max(np.abs(np.array(g)-t["bounds"]))<.01,"verified tile location")
                    if geom is None:geom=g
                    require(np.max(np.abs(np.array(g)-geom))<.001,"exact cross-year alignment")
                    if i==0:
                        lc=arr
                        for key in ("LC_Type1","QC","LW"):require(arr[key].dtype==np.uint8,"land band dtype")
                    else:
                        meta=att["Npp_500m"];qc=att["Npp_QC_500m"]
                        require(arr["Npp_500m"].dtype==np.int16 and arr["Npp_QC_500m"].dtype==np.uint8,"NPP band dtype")
                        require(np.isclose(float(meta["scale_factor"]),.0001,rtol=1e-6,atol=0),"NPP scale")
                        require(float(meta.get("add_offset",0))==0,"NPP offset")
                        require(list(meta["valid_range"])==[-30000,32700] and list(qc["valid_range"])==[0,100],"NPP/QC valid ranges")
                        npp[y]=arr
                    src.append({"product":p,"year":y,"granule":item["granule"],"filename":item["title"],**z})
                finally:
                    dest.unlink(missing_ok=True)
            require(lc is not None,"LC present")
        for pair in t["pairs"]:
            row={"parent_id":pair["parent_id"],"tile":tile,"reference_area":pair["reference_area"]}
            if lc is None:
                row.update(overlap_m2=0.,land_m2=0.,water_m2=0.,known_mask_m2=0.)
            else:
                z=check_geometry(geom,pair["rect"])
                require(z is not None,"positive real tile overlap")
                ix,jx,w,e,c=z
                require(abs(w.sum()-pair["reference_area"])/a["parent_area_m2"]<=1e-6,"inventory vs actual geometry")
                maxerr=max(maxerr,e);maxconv=max(maxconv,c)
                row.update(summarize(lc,npp,ix,jx,w))
            rows.append(row)
        receipts.append({"tile":tile,"pairs":len(t["pairs"]),"sources":src,
            "catalog_missing":[f"{p}_{y}" for i,(p,y) in enumerate(PRODUCTS) if fs[i] is None],
            "skip_no_lc":lc is None})
        print("B58A_TILE",sid,tile,len(t["pairs"]),len(src),flush=True)
    d=pd.DataFrame(rows);require(not d.duplicated(["parent_id","tile"]).any(),"unique tile-parent pairs")
    d.to_csv(OUT/"area_sums.csv",index=False)
    save(OUT/"shard_receipt.json",{"stage":"B58A shard","status":"PASS","effect_scoring":False,
        "shard":sid,"inventory_sha256":pin,"tiles":receipts,"rows":len(d),
        "max_area_error":maxerr,"max_pixel_convergence":maxconv,
        "csv_sha256":sha((OUT/"area_sums.csv").read_bytes())})
    print("B58A_SHARD_DONE",sid,len(receipts),len(d),flush=True)
def merge():
    a,pin=get_inventory();d,dx,dy,_,_=inputs()
    rows=[];receipts=[]
    for j in range(SHARDS):
        p=ROOT/f"b58a-shard-{j}"
        s=json.loads((p/"shard_receipt.json").read_text())
        require(s["status"]=="PASS" and s["shard"]==j and s["inventory_sha256"]==pin,"complete matching shard")
        require(s["csv_sha256"]==sha((p/"area_sums.csv").read_bytes()),"shard area file hash")
        f=pd.read_csv(p/"area_sums.csv")
        require(len(f)==s["rows"],"shard row count")
        rows.append(f);receipts.append(s)
    x=pd.concat(rows,ignore_index=True)
    expected={(p["parent_id"],t["tile"]) for ts in a["shards"] for t in ts for p in t["pairs"]}
    actual=set(zip(x.parent_id,x.tile))
    require(len(x)==len(actual) and expected==actual and len(x)==a["pairs"],"complete unique inventory pairs")
    area=a["parent_area_m2"]; base=x.drop(columns="tile").groupby("parent_id").sum(numeric_only=True,min_count=1).reset_index()
    require(len(base)==3825,"all original parents")
    # NaN here is absence of a valid-area contribution, not zero-valued environmental observations.
    base=base.fillna(0.)
    require(np.max(abs(base.reference_area/area-1))<=1e-6,"all geometry closure")
    require((base.known_mask_m2<=base.overlap_m2+area*1e-6).all() and (base.overlap_m2<=area*(1+1e-6)).all(),"observed coverage closure")
    base["land_fraction"]=base.land_m2/area
    base["land_area_m2"]=base.land_m2
    base["known_mask_fraction"]=base.known_mask_m2/area
    den=base.land_m2.replace(0,np.nan)
    def lc_features(tag):
        cols=[f"{tag}_class_{k}_m2" for k in range(1,17)]
        for c in cols:
            if c not in base:base[c]=0.
        vals=base[cols].to_numpy();v=vals.sum(1)
        require(np.max(abs(v-base[tag+"_valid_m2"].to_numpy()))<=area*1e-6,"class totals")
        pp=np.divide(vals,v[:,None],out=np.zeros_like(vals),where=v[:,None]>0)
        lg=np.zeros_like(pp);np.log(pp,out=lg,where=pp>0)
        base[tag+"_coverage"]=base[tag+"_valid_m2"]/den
        base[tag+"_entropy"]=np.where(v>0,-(pp*lg).sum(1),np.nan)
        base[tag+"_forest_fraction"]=np.where(v>0,pp[:,:5].sum(1),np.nan)
    for tag in ("lc","lc_strict"):lc_features(tag)
    for tag in ("npp","npp_strict"):
        for y in (2019,2020,2021):
            valid=f"{tag}_{y}_valid_m2"; num=f"{tag}_{y}_weighted_sum"
            for c in (valid,num):
                if c not in base:base[c]=0.
            base[f"{tag}_{y}_coverage"]=base[valid]/den
            base[f"{tag}_{y}_mean"]=base[num]/base[valid].replace(0,np.nan)
        base[tag+"_mean_2019_2021"]=base[[f"{tag}_{y}_mean" for y in (2019,2020,2021)]].mean(axis=1,skipna=False)
    d=d.merge(base,on="parent_id",validate="one_to_one")
    core=(d.land_m2>0)&(d.lc_coverage>=.8)&np.all(d[[f"npp_{y}_coverage" for y in (2019,2020,2021)]]>=.8,axis=1)
    d["modis_primary"]=(d.known_mask_fraction>=.99)&core
    d["modis_mask95"]=(d.known_mask_fraction>=.95)&core
    d["modis_strict_qc"]=(d.known_mask_fraction>=.99)&(d.land_m2>0)&(d.lc_strict_coverage>=.8)&np.all(d[[f"npp_strict_{y}_coverage" for y in (2019,2020,2021)]]>=.8,axis=1)
    info={}
    # The denominator land fraction and land area are exactly proportional on
    # equal-area grid; the fixed B58 duplicate-column rule drops the later area.
    for flag in ("modis_primary","modis_mask95","modis_strict_qc"):
        reg={}
        for name,f in d[d[flag]].groupby("region"):
            b5=len(set(zip(f.row//5,f.col//5)));b10=len(set(zip(f.row//10,f.col//10)))
            reg[name]={"parents":len(f),"blocks5":b5,"blocks10":b10,"native_profiles":int(f.native_count.sum()),
                       "admitted":bool(len(f)>=100 and b5>=10 and b10>=8)}
        info[flag]={"parents":int(d[flag].sum()),"regions":reg,"admitted_regions":sum(v["admitted"] for v in reg.values())}
    d.to_csv(OUT/"environment_full_modis.csv",index=False)
    save(OUT/"full_modis_receipt.json",{"stage":"B58A full MODIS","status":"PASS","effect_scoring":False,
        "inventory_sha256":pin,"support":info,"source_shards":receipts,
        "environment_sha256":sha((OUT/"environment_full_modis.csv").read_bytes()),
        "next_gate":"B58 design-rank and response support freeze; not H1/H2 result"})
    print("B58A_FULL_MODIS",json.dumps(info,allow_nan=False),flush=True)
if __name__=="__main__":
    {"inventory":inventory,"shard":shard,"merge":merge}[MODE]()
