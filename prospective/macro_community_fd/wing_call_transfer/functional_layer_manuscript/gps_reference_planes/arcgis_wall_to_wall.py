#!/usr/bin/env python3
"""Same ETH 2020 product via its official numeric ArcGIS cached imagery distribution.
Only replaces failed canopy transport, not the score, cohort, threshold or FABDEM.
"""
import hashlib,json,math
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import requests
from pyproj import Transformer
import wall_to_wall as wall
try:
    import lerc
except ImportError:
    import pylerc as lerc

ITEM="2a3dfb00c2c6425f85bd70da420d58eb"
ITEM_URL="https://www.arcgis.com/sharing/rest/content/items/"+ITEM
EXPECTED_SERVICE="https://tiledimageservices.arcgis.com/P3ePLMYs2RVChkJx/arcgis/rest/services/10m_Tree_Canopy_Height/ImageServer"
original=wall.raster_join
def json_get(url):
    r=requests.get(url,params={"f":"json"},headers=wall.UA,timeout=45)
    r.raise_for_status()
    o=r.json()
    wall.need("error" not in o,"ArcGIS metadata error")
    return o
def decode(raw,rows,cols):
    wall.need(raw.startswith((b"Lerc2 ",b"CntZImage")),"not numeric LERC")
    if hasattr(lerc,"decode_ma"):
        ret=lerc.decode_ma(raw)
        wall.need(isinstance(ret,tuple) and ret[0]==0,"LERC decode error")
        a=ret[1].astype(float).filled(np.nan)
    else:
        ret=lerc.decode(raw)
        wall.need(isinstance(ret,tuple) and ret[0]==0,"LERC decode error")
        a=np.asarray(ret[1],dtype=float)
        if ret[2] is not None:a[~np.asarray(ret[2],dtype=bool)]=np.nan
    a=np.squeeze(a)
    wall.need(a.shape==(rows,cols),"not a one-band numeric tile")
    a[(a<0)|(a>100)]=np.nan
    return a
def canopy(xy,report):
    item=json_get(ITEM_URL)
    service=item.get("url","").rstrip("/")
    wall.need(service.lower()==EXPECTED_SERVICE.lower(),"unexpected official service")
    meta=json_get(service)
    desc=" ".join(str(item.get(k,"")) for k in ("title","description","snippet","accessInformation")).lower()
    wall.need("canopy" in desc and "2020" in desc and ("eth" in desc or "ecovision" in desc),"ETH product metadata")
    ti=meta["tileInfo"];rows=int(ti["rows"]);cols=int(ti["cols"])
    wall.need("LERC" in ti["format"].upper(),"non-numeric cache")
    wall.need(meta.get("bandCount",1)==1,"multi-band cache")
    sr=ti["spatialReference"];wk=int(sr.get("latestWkid",sr.get("wkid",0)))
    if wk==102100:wk=3857
    wall.need(wk in (3857,4326),"unexpected tile CRS")
    scale_m=111195 if wk==4326 else 1.
    lod=min(ti["lods"],key=lambda x:abs(float(x["resolution"])*scale_m-10))
    res=float(lod["resolution"]);lev=int(lod["level"])
    wall.need(5<=res*scale_m<=15,"10m cache level unavailable")
    if wk==3857:
        x,y=Transformer.from_crs(4326,3857,always_xy=True).transform(xy[:,0],xy[:,1])
        dx=dy=res*math.cos(math.radians(float(np.median(xy[:,1]))))
    else:
        x,y=xy.T;dy=res*111195;dx=dy*math.cos(math.radians(float(np.median(xy[:,1]))))
    gx=np.floor((np.asarray(x)-float(ti["origin"]["x"]))/res).astype(int)
    gy=np.floor((float(ti["origin"]["y"])-np.asarray(y))/res).astype(int)
    rx=max(0,int(round((90/dx-1)/2)));ry=max(0,int(round((90/dy-1)/2)))
    keys=set()
    for a,b in zip(gx,gy):
        for i in range((b-ry)//rows,(b+ry)//rows+1):
            for j in range((a-rx)//cols,(a+rx)//cols+1):keys.add((i,j))
    wall.need(len(keys)<=2500,"bounded tile count")
    def fetch(key):
        i,j=key
        try:
            raw=wall.get(service+f"/tile/{lev}/{i}/{j}",45)
            return key,decode(raw,rows,cols),wall.sha(raw),None
        except Exception as e:
            return key,None,None,{"type":type(e).__name__,"http_status":e.response.status_code if isinstance(e,requests.HTTPError) else None}
    out=np.full((len(xy),2),np.nan);cache={};digests=[];errors=[]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for key,a,d,e in pool.map(fetch,sorted(keys)):
            if a is not None:cache[key]=a;digests.append(d)
            else:errors.append(e)
    def value(x,y):
        a=cache.get((y//rows,x//cols))
        return a[y%rows,x%cols] if a is not None else np.nan
    for i,(x,y) in enumerate(zip(gx,gy)):
        out[i,0]=value(x,y)
        v=np.array([value(x+a,y+b) for b in range(-ry,ry+1) for a in range(-rx,rx+1)])
        if np.isfinite(v).all():out[i,1]=v.mean()
    report["C_transport"]="official ETH ArcGIS numeric LERC cache; resampled/compressed distribution, not independently checked against original COG"
    report["C_service"]={"item":ITEM,"url":service,"title":item.get("title"),"owner":item.get("owner"),
        "format":ti["format"],"bandCount":meta.get("bandCount"),"pixelType":meta.get("pixelType"),"wkid":wk,"level":lev,
        "resolution":res,"approx_pixel_m":[dx,dy],"neighborhood_pixels":[2*ry+1,2*rx+1],"tiles_requested":len(keys),"tiles_valid":len(cache),
        "tile_hash_manifest_sha256":wall.sha("\n".join(sorted(digests)).encode()),"tile_error_counts":{}}
    for e in errors:
        k=str(e);report["C_service"]["tile_error_counts"][k]=report["C_service"]["tile_error_counts"].get(k,0)+1
    report["C_service"]["sample_sha256"]=wall.sha(out.tobytes())
    report["C_service"]["finite_native"]=int(np.isfinite(out[:,0]).sum())
    return out
def join(xy,kind,report):
    if kind!="C":return original(xy,kind,report)
    try:return canopy(xy,report)
    except Exception as e:
        report["C_arcgis_stop"]={"error_type":type(e).__name__}
        if isinstance(e,ValueError):report["C_arcgis_stop"]["reason"]=str(e)[:150]
        if isinstance(e,requests.HTTPError):report["C_arcgis_stop"]["http_status"]=e.response.status_code
        return np.full((len(xy),2),np.nan)
wall.raster_join=join
if __name__=="__main__":wall.main()
