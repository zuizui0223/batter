"""B60G: official authenticated 1-km local GEDI source gate; range-only, no ecological score."""
import io,json,os,re,sys
from pathlib import Path
import numpy as np,pandas as pd,requests,tifffile,zarr,earthaccess
from pyproj import Transformer
from urllib.parse import urlparse
from xml.etree import ElementTree as ET
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
out={"stage":"B60G","effect_scoring":False,"status":"START","sources":[]}
def emit():
    (OUT/"result.json").write_text(dump(out));print("B60G_RESULT",dump(out),flush=True)
class RangeReader(io.RawIOBase):
    """Seekable, bounded HTTP range read; never write URL or auth headers to logs."""
    def __init__(self,session,url,name):
        self.s=session;self.url=url;self.name=name;self.pos=0;self.cap=32*1024**2;self.bytes=0;self.cache={};self.block=128*1024
        self.size=None;self.calls=0;self.http=None
        b=self.fetch(0,self.block-1)
        self.cache[0]=b
    def fetch(self,start,end):
        req(self.bytes<self.cap,"byte budget")
        with self.s.get(self.url,headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"},stream=True,timeout=(15,25)) as r:
            self.calls+=1;self.http=r.status_code
            req(r.status_code==206,"range HTTP "+str(r.status_code))
            m=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
            req(m is not None,"content-range header")
            a,b,n=map(int,m.groups())
            req(a==start and b<=end and b>=a and (self.size is None or self.size==n),"range identity")
            size=b-a+1;req(self.bytes+size<=self.cap,"byte budget")
            data=r.raw.read(size+1);req(len(data)==size,"range byte count")
            self.bytes+=size;self.size=n
            return data
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,off,whence=0):
        off=int(off);p=off if whence==0 else self.pos+off if whence==1 else self.size+off
        req(p>=0,"negative seek");self.pos=p;return p
    def read(self,n=-1):
        if n is None or n<0:n=self.size-self.pos
        n=min(int(n),max(0,self.size-self.pos));req(n<=self.cap,"single read cap")
        start=self.pos;end=start+n;chunks=[]
        while self.pos<end:
            k=self.pos//self.block
            if k not in self.cache:
                a=k*self.block;self.cache[k]=self.fetch(a,min(self.size-1,a+self.block-1))
            p=self.pos-k*self.block;b=self.cache[k];step=min(end-self.pos,len(b)-p)
            req(step>0,"range cache progress");chunks.append(b[p:p+step]);self.pos+=step
        return b"".join(chunks)
    def readinto(self,b):
        v=self.read(len(b));b[:len(v)]=v;return len(v)
try:
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":"C3043630107-ORNL_CLOUD","page_size":2000},timeout=(15,30));r.raise_for_status()
    entries=r.json()["feed"]["entry"]
    targets=["gediv002_pavd-0-5_vf_20190417_20230316_1000m.tif","gediv002_pavd-10-15_vf_20190417_20230316_1000m.tif","gediv002_rh-98-a0_vf_20190417_20230316_1000m.tif"]
    catalog=[]
    for name in targets:
        a=[e for e in entries if e.get("title","").endswith(name)]
        req(len(a)==1,"unique granule "+name)
        e=a[0];links=sorted({v["href"] for v in e.get("links",[]) if v.get("href","").startswith("https://") and v["href"].split("?")[0].endswith("/"+name) and not v.get("inherited") and "/data#" in v.get("rel","")})
        req(len(links)==1,"unique official data link")
        host=urlparse(links[0]).hostname;req(host is not None and (host.endswith(".nasa.gov") or host.endswith(".ornl.gov")),"official host")
        catalog.append((name,e,links[0]))
    out["catalog"]=[{"name":n,"id":e["id"],"size_MB":e.get("granule_size")} for n,e,_ in catalog]
    req(bool(os.getenv("EARTHDATA_TOKEN")),"existing authorized environment unavailable")
    auth=earthaccess.login(strategy="environment",persist=False);req(auth.authenticated,"Earthdata authentication failed")
    session=earthaccess.get_requests_https_session()
    tf=Transformer.from_crs(4326,6933,always_xy=True)
    x,y=tf.transform([145+9/60,145+20/60],[-(5+49/60),-(5+44/60)])
    xmin,xmax=min(x)-5000,max(x)+5000;ymin,ymax=min(y)-5000,max(y)+5000
    grid=None
    for name,e,url in catalog:
        rec={"name":name,"granule":e["id"],"status":"START"};out["sources"].append(rec);reader=None
        try:
            reader=RangeReader(session,url,name)
            with tifffile.TiffFile(reader) as tif:
                page=tif.pages[0];series=tif.series[0];tags=page.tags
                # No inference from numeric band order. Exact native metadata and GDAL descriptions.
                scale=tags["ModelPixelScaleTag"].value;tie=tags["ModelTiepointTag"].value
                keys=page.geotiff_tags or {}
                rec.update(shape=list(series.shape),axes=series.axes,tiled=bool(page.is_tiled),scale=list(scale),tiepoint=list(tie),geotiff_epsg=str(keys.get("ProjectedCSTypeGeoKey","")),dtype=str(series.dtype))
                req(len(scale)>=2 and scale[0]==1000 and scale[1]==1000 and len(tie)==6 and tie[0]==0 and tie[1]==0,"1km native grid")
                req(int(keys.get("ProjectedCSTypeGeoKey",-1))==6933,"EPSG6933")
                x0,y0=float(tie[3]),float(tie[4]);req(abs(x0+17272530.445)<.01 and abs(y0-5776540.831)<.01,"documented transform")
                req(page.imagewidth==34545 and page.imagelength==11553 and page.samplesperpixel==8,"global dimensions/bands")
                nodata=str(tags[42113].value).strip("\x00");req(float(nodata)==-9999,"nodata")
                meta=ET.fromstring(tags[42112].value)
                band={}
                for item in meta.findall(".//Item"):
                    k=item.attrib.get("sample");role=item.attrib.get("role","").lower();n=item.attrib.get("name","").lower();v=(item.text or "").strip().lower()
                    if k is None:continue
                    if v in ["mean","arithmetic_mean"] and (role=="description" or n in ["name","long_name","description"]):band["mean"]=int(k)
                    if v in ["countf","shot_count","count","number_of_shots"] and (role=="description" or n in ["name","long_name","description"]):band["count"]=int(k)
                rec["band_metadata"]=[{**i.attrib,"text":i.text} for i in meta.findall(".//Item")][:120]
                req(set(band)=={"mean","count"} and len(set(band.values()))==2,"verified mean/count descriptors")
                rec["bands"]=band
                c0=int(np.floor((xmin-x0)/1000));c1=int(np.ceil((xmax-x0)/1000));r0=int(np.floor((y0-ymax)/1000));r1=int(np.ceil((y0-ymin)/1000))
                req(0<=r0<r1<=11553 and 0<=c0<c1<=34545,"window")
                g=[r0,r1,c0,c1,x0,y0];req(grid is None or grid==g,"common native grid");grid=g
                store=series.aszarr()
                try:
                    arr=zarr.open(store,mode="r")
                    req(series.axes in ["YXS","SYX"],"unexpected axes")
                    v=np.stack([np.asarray(arr[r0:r1,c0:c1,band[k]]) if series.axes=="YXS" else np.asarray(arr[band[k],r0:r1,c0:c1]) for k in ["mean","count"]])
                finally:store.close()
                req(v.shape==(2,r1-r0,c1-c0),"window result")
                mean,count=v.astype(float);valid=np.isfinite(mean)&(mean>=0)&np.isfinite(count)&(count>=10)&(abs(count-np.rint(count))<1e-5)
                rr,cc=np.indices(mean.shape);xx=x0+(cc+c0+.5)*1000;yy=y0-(rr+r0+.5)*1000
                lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(xx,yy)
                tab=pd.DataFrame({"row":(rr+r0).ravel(),"col":(cc+c0).ravel(),"lon":lon.ravel(),"lat":lat.ravel(),"mean":np.where(mean==-9999,np.nan,mean).ravel(),"count":np.where(count==-9999,np.nan,count).ravel(),"valid_ge10":valid.ravel()})
                tab.to_csv(OUT/(name.replace(".tif","_window.csv")),index=False)
                rec.update(status="WINDOW_READY",window=g,window_cells=len(tab),valid_ge10=int(valid.sum()),count_positive=int((count>0).sum()),mean_range=[float(mean[valid].min()),float(mean[valid].max())] if valid.any() else None)
        except Exception as err:
            # Do not expose signed URLs, cookie values, or auth error body.
            rec.update(status="SOURCE_STOP",error_type=type(err).__name__,reason=str(err)[:180] if isinstance(err,ValueError) and "http" not in str(err).lower() else ("range request or parser stop" if reader is None else "remote range/format stop"))
        finally:
            if reader is not None:rec.update(range_bytes=reader.bytes,range_calls=reader.calls,last_http=reader.http)
        if rec["status"]!="WINDOW_READY":break
    out["status"]="PILOT_WINDOWS_READY" if len(out["sources"])==3 and all(v["status"]=="WINDOW_READY" for v in out["sources"]) else "SOURCE_STOP"
except Exception as e:
    out.update(status="SOURCE_STOP",error_type=type(e).__name__,reason=str(e)[:200] if isinstance(e,ValueError) and "http" not in str(e).lower() else "catalogue/authentication/source stop")
emit()
