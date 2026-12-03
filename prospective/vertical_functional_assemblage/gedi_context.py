#!/usr/bin/env python3
"""Actual GEDI 1km landscape-context support; no outcome fit."""
import argparse,io,json,os,math,hashlib,re
from pathlib import Path
from urllib.parse import urlsplit,unquote
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer,Geod
from functional import prep,source,REG,need,AXES
COLL="C3043630107-ORNL_CLOUD"
METRICS=["rh-98-a0","pai-a0"]+[f"pavd_{h}-{h+5}" for h in range(0,80,5)]
def catalog(r):
    q=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":COLL,"page_size":1000},timeout=90)
    q.raise_for_status();rows=q.json()["feed"]["entry"];hits=int(q.headers.get("CMR-Hits",len(rows)))
    need(hits==len(rows) and 0<hits<=1000,"CMR completeness")
    r["catalog_count"]=hits;out={}
    r["pavd_mission_1000m_names"]=sorted({unquote(urlsplit(l.get("href","")).path).rsplit("/",1)[-1] for g in rows for l in g.get("links",[]) if "/data#" in l.get("rel","") and "pavd" in l.get("href","").lower() and "20190417" in l.get("href","") and "20230316" in l.get("href","") and l.get("href","").endswith("1000m.tif")})
    for metric in METRICS:
        name=f"gediv002_{metric}_vf_20190417_20230316_1000m.tif"
        matches=[]
        for g in rows:
            for l in g.get("links",[]):
                url=l.get("href","")
                if url.startswith("https://") and unquote(urlsplit(url).path).rsplit("/",1)[-1].replace("_","-")==name.replace("_","-") and "/data#" in l.get("rel","") and not l.get("inherited"):
                    matches.append((g["id"],url))
        matches=sorted(set(matches));need(len(matches)==1,"CMR exact file "+metric)
        out[metric]={"id":matches[0][0],"url":matches[0][1],"name":unquote(urlsplit(matches[0][1]).path).rsplit("/",1)[-1]}
    r["selected"]=[{"metric":k,"id":v["id"],"filename":v["name"]} for k,v in out.items()]
    return out
class RangeReader(io.RawIOBase):
    """Bounded 1MiB block cache; every response must be actual HTTP206."""
    def __init__(self,url,sess):
        super().__init__();self.url=url;self.sess=sess;self.pos=0;self.size=None;self.block=1048576;self.cache={};self.nbytes=0;self.nreq=0;self.manifest=[]
        self._block(0)
    def _block(self,i):
        if i in self.cache:return self.cache[i]
        a=i*self.block;b=a+self.block-1
        if self.size is not None:b=min(b,self.size-1)
        need(a<=b,"range beyond EOF")
        need(self.nbytes+(b-a+1)<=96*1024*1024,"per-file range budget")
        with self.sess.get(self.url,headers={"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"},stream=True,timeout=(30,90)) as r:
            need(r.status_code==206,"range HTTP "+str(r.status_code))
            m=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
            need(m is not None,"Content-Range missing")
            aa,bb,nn=map(int,m.groups());need(aa==a and bb==min(b,nn-1) and (self.size is None or self.size==nn),"range identity")
            self.size=nn;raw=bytearray()
            for z in r.iter_content(65536):
                raw.extend(z);need(len(raw)<=bb-aa+1,"range overflow")
            need(len(raw)==bb-aa+1,"range length")
        raw=bytes(raw);self.cache[i]=raw;self.nbytes+=len(raw);self.nreq+=1;self.manifest.append((a,bb,hashlib.sha256(raw).hexdigest()));return raw
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,offset,whence=0):
        p=offset if whence==0 else self.pos+offset if whence==1 else self.size+offset
        if p<0:raise ValueError("negative seek")
        self.pos=p;return p
    def read(self,n=-1):
        if n is None or n<0:n=self.size-self.pos
        n=max(0,min(n,self.size-self.pos));out=bytearray()
        while n:
            i=self.pos//self.block;z=self._block(i);k=self.pos%self.block;take=min(n,len(z)-k);need(take>0,"range read")
            out.extend(z[k:k+take]);self.pos+=take;n-=take
        return bytes(out)
    def readinto(self,b):
        z=self.read(len(b));b[:len(z)]=z;return len(z)
def get_session():
    import earthaccess
    if os.environ.get("EARTHDATA_TOKEN"):
        auth=earthaccess.login(strategy="environment",persist=False)
        need(auth.authenticated,"Earthdata auth")
        return earthaccess.get_requests_https_session()
    return requests.Session()
def samples(f,sess,xy,r):
    # Open a bounded seekable file using GDAL Python opener, never pass file-like to MemoryFile.
    rr=RangeReader(f["url"],sess)
    def opener(path,mode="rb"):
        name=unquote(urlsplit(str(path)).path).rsplit("/",1)[-1]
        if name=="test":return io.BytesIO(b"")
        if name!=f["name"]:raise FileNotFoundError("optional sidecar not supplied")
        rr.seek(0);return rr
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
            with rasterio.open(f["name"],opener=opener) as src:
                p=src.transform
                need(src.count==8 and src.crs.to_epsg()==6933 and src.width==34545 and src.height==11553,"documented grid dimensions/CRS")
                need(abs(p.a-1000)<1e-6 and abs(p.e+1000)<1e-6 and p.b==p.d==0 and abs(p.c+17272530.445)<=1 and abs(p.f-5776540.831)<=1,"documented affine")
                need(src.nodata==-9999,"documented nodata")
                desc=src.descriptions
                # If descriptions present they must confirm mean and countf, otherwise documented order.
                if desc[0]:need("mean" in desc[0].lower() and "bse" not in desc[0].lower(),"mean band")
                if desc[7]:need("count" in desc[7].lower(),"count band")
                x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(xy[:,0],xy[:,1]);row,col=rasterio.transform.rowcol(p,x,y)
                row=np.asarray(row);col=np.asarray(col);need(((row>=0)&(row<src.height)&(col>=0)&(col<src.width)).all(),"pixel bounds")
                a,b=int(row.min()),int(row.max()+1);c,d=int(col.min()),int(col.max()+1)
                r["bounding_window_pixels"]=(b-a)*(d-c)
                if (b-a)*(d-c)<=1500000:
                    z=src.read([1,8],window=Window(c,a,d-c,b-a),masked=True).astype(float).filled(np.nan)
                    z=z[:,row-a,col-c].T
                    r.update(window_mode="single",read_windows=1,read_pixels=(b-a)*(d-c))
                else:
                    # Sparse native windows within the actual storage blocks, no change of sampled cells.
                    bh,bw=src.block_shapes[0]
                    need(src.block_shapes[7]==(bh,bw),"inconsistent band blocks")
                    groups={}
                    for j,(y0,x0) in enumerate(zip(row,col)):groups.setdefault((int(y0)//bh,int(x0)//bw),[]).append(j)
                    need(len(groups)<=300,"sparse storage block budget")
                    zz=np.full((len(row),2),np.nan);npix=0
                    for ids0 in groups.values():
                        ix=np.asarray(ids0,int);y0,y1=int(row[ix].min()),int(row[ix].max()+1);x0,x1=int(col[ix].min()),int(col[ix].max()+1)
                        npix+=(y1-y0)*(x1-x0);need(npix<=1500000,"sparse total window budget")
                        v=src.read([1,8],window=Window(x0,y0,x1-x0,y1-y0),masked=True).astype(float).filled(np.nan)
                        zz[ix]=v[:,row[ix]-y0,col[ix]-x0].T
                    z=zz;r.update(window_mode="sparse_storage_blocks",read_windows=len(groups),read_pixels=npix,storage_block_shape=[bh,bw])
                for j,k in enumerate([0,7]):z[:,j]=z[:,j]*src.scales[k]+src.offsets[k]
                r.update(crs=str(src.crs),affine=list(p),shape=[src.height,src.width],descriptions=list(desc),scale=[src.scales[0],src.scales[7]],offset=[src.offsets[0],src.offsets[7]],sample_sha256=hashlib.sha256(z.tobytes()).hexdigest(),window_shape=[b-a,d-c],unique_pixels=len(set(zip(row,col))))
    finally:
        r.update(range_bytes=rr.nbytes,range_requests=rr.nreq,file_size=rr.size,range_manifest_sha256=hashlib.sha256(json.dumps(sorted(rr.manifest)).encode()).hexdigest())
    return z,np.column_stack([row,col])
def profile(raw,threshold):
    # raw shape queries x 18 x (mean,countf)
    val=raw[:,:,0];cnt=raw[:,:,1];hi=np.array([100.,30.]+[10.]*16)
    ok=np.isfinite(val)&(val>=0)&(val<=hi)&np.isfinite(cnt)&(cnt>=threshold)&(abs(cnt-np.rint(cnt))<1e-5)
    good=ok.all(1)
    z=val[:,2:];tot=z.sum(1);mid=np.arange(2.5,80,5)
    centroid=np.divide(z@mid,tot,out=np.zeros(len(z)),where=tot>0)
    lo=np.divide(z[:,:2].sum(1),tot,out=np.zeros(len(z)),where=tot>0)
    md=np.divide(z[:,2:5].sum(1),tot,out=np.zeros(len(z)),where=tot>0)
    out=np.column_stack([val[:,:2],tot==0,centroid,lo,md]);out[~good]=np.nan
    return out,good,ok
def fetch_profiles(xy,r):
    reg=catalog(r);sess=get_session();r["files"]={};vals=[];pix=None
    for metric,f in reg.items():
        rr={"id":f["id"],"filename":f["name"]};r["files"][metric]=rr
        try:
            z,p=samples(f,sess,xy,rr)
        except Exception as e:
            # only fixed safe diagnostics, never log URLs or tokens
            rr["error_type"]=type(e).__name__
            if isinstance(e,ValueError) and not ("http" in str(e).lower() and "://" in str(e)):rr["reason"]=str(e)[:140]
            raise ValueError("raster read stop "+metric+" "+type(e).__name__) from None
        if pix is None:pix=p
        else:need(np.array_equal(p,pix),"pixel grid alignment")
        vals.append(z);cnt=z[:,1];valid=np.isfinite(cnt)
        rr["finite_mean_fraction"]=float(np.isfinite(z[:,0]).mean());rr["count_quantiles"]=np.quantile(cnt[valid],[0,.1,.5,.9,1]).tolist() if valid.any() else []
        print("V13_RASTER_OK "+metric+" bytes="+str(rr["range_bytes"]),flush=True)
    raw=np.stack(vals,axis=1)
    return raw,pix

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START","scope":"retrospective 3x3 GEDI pixel support at study representative coordinates, not plot or same-period exposure"}
    try:
        d,K=prep(r);d=d[(d.low+d.high>=5)&d[AXES+["tip"]].notna().all(1)].copy()
        n=d.groupby(["method","forest"]).size();roster=n[n>=4]
        sr={};r["coordinate_sources"]=sr;frames=[]
        for k in ["coords1","coords2","coords3"]:
            q=pd.read_csv(source(k,sr))
            if k=="coords3":q=q[(q.east==0)&(q.north==0)]
            q=q[["forest","lon","lat"]].drop_duplicates().dropna()
            q["source"]=k;frames.append(q)
        c=pd.concat(frames);geod=Geod(ellps="WGS84");tr=Transformer.from_crs(4326,6933,always_xy=True);rev=Transformer.from_crs(6933,4326,always_xy=True)
        qxy=[];names=[];meta={};r["forests"]=meta
        for f in sorted(set(roster.index.get_level_values("forest"))):
            s=c[c.forest==f];z={"method_species_counts":{m:int(v) for (m,k),v in roster.items() if k==f},"coordinate_rows":len(s),"sources":sorted(s.source.unique().tolist())};meta[f]=z
            if not len(s):z["status"]="NO_PINNED_COORDINATE";continue
            xy=s[["lon","lat"]].to_numpy();a0,b0=np.meshgrid(np.arange(len(xy)),np.arange(len(xy)))
            _,_,dist=geod.inv(xy[a0.ravel(),0],xy[a0.ravel(),1],xy[b0.ravel(),0],xy[b0.ravel(),1]);z["max_coordinate_disagreement_m"]=float(np.max(dist))
            if np.max(dist)>2000:z["status"]="COORDINATE_DISAGREEMENT_STOP";continue
            lon,lat=xy[0]
            if abs(lat)>51.6:z["status"]="LATITUDE_STOP";continue
            x,y=tr.transform(lon,lat);col=int(np.floor((x+17272530.445)/1000));row=int(np.floor((5776540.831-y)/1000))
            for dy in [-1,0,1]:
                for dx in [-1,0,1]:
                    X=-17272530.445+(col+dx+.5)*1000;Y=5776540.831-(row+dy+.5)*1000;qxy.append(rev.transform(X,Y))
            names.append(f);z["status"]="QUERY_READY"
        r["queried_forests"]=len(names);need(bool(names),"no coordinates")
        xy=np.array(qxy);rr={};r["gedi"]=rr
        # catalog identity before any read; actual sample function rechecks exact grid
        catalog(rr);need(rr["selected"]==REG["gedi_registry"],"GEDI V13 registry")
        raw,pix=fetch_profiles(xy,rr);feat,good,ok=profile(raw,10)
        for i,f in enumerate(names):
            z=meta[f];sl=slice(9*i,9*i+9);g=good[sl];z["valid_pixels"]=int(g.sum());z["status"]="CONTEXT_SUPPORTED" if g.sum()>=5 else "CONTEXT_SUPPORT_STOP"
            if g.any():
                a0=raw[sl][g,:,0];p=a0[:,2:].mean(0);s=p.sum();z.update(mean_RH98=float(a0[:,0].mean()),mean_PAI=float(a0[:,1].mean()),mean_PAVD=p.tolist(),centroid_m=float(p@np.arange(2.5,80,5)/s) if s>0 else 0.,lower_fraction=float(p[:2].sum()/s) if s>0 else 0.)
        r["supported_by_method"]={m:sum(z["status"]=="CONTEXT_SUPPORTED" and m in z["method_species_counts"] for z in meta.values()) for m in ["acoustic","capture"]}
        r["status"]="GEDI_CONTEXT_AUDIT_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:160] if isinstance(e,ValueError) and "://" not in str(e) else "source-stage stop")
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n");print("M1_GEDI_RESULT "+payload,flush=True)
if __name__=="__main__":main()
