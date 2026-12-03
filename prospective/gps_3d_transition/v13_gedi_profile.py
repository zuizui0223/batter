#!/usr/bin/env python3
"""V13 actual GEDI PAVD 1km raster sample and matched height prediction."""
import argparse,io,json,os,math,hashlib,re
from pathlib import Path
from collections import Counter
from urllib.parse import urlsplit,unquote
import numpy as np, requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer
import v10_heading as v10
v9=v10.v9;v7=v10.v7;v8=v10.v8;v1=v10.v1;v2=v10.v2;need=v10.need
H=v10.H;U=v10.U;BINS=v10.BINS;J=v10.J
COLL="C3043630107-ORNL_CLOUD"
METRICS=["rh-98-a0","pai-a0"]+[f"pavd_{h}-{h+5}" for h in range(0,80,5)]
MODELS=["C","H","A","V"];CONTRASTS=[("C","H"),("H","A"),("A","V"),("C","V")]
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
def summarize_support(d,prep,raw,pix,inv,r):
    n=len(d["ids"]);out={}
    for cut in [2,10,30]:
        x,good,ok=profile(raw,cut);g=good[inv].reshape(n,7);mask=prep["keep"]&g.all(1)
        c=Counter(d["ids"][mask]);keep=mask&np.isin(d["ids"],[i for i,k in c.items() if k>=10])
        u=np.unique(pix[good],axis=0);rr={"threshold":cut,"query_complete":float(good.mean()),"metric_complete_fraction":ok.mean(0).tolist(),"raw_complete_anchors":int(mask.sum()),"raw_complete_individuals":len(c),"eligible_anchors":int(keep.sum()),"eligible_individuals":len(set(d["ids"][keep])),"retained_fraction":float(keep.sum()/prep["keep"].sum()),"by_point_complete":g[prep["keep"]].mean(0).tolist(),"unique_complete_pixels":len(u),"same_pixel_exact_cell":(pix[inv].reshape(n,7,2)[:,1:4]==pix[inv].reshape(n,7,2)[:,4:7]).all(-1)[prep["keep"]].mean(0).tolist()}
        if good.any():
            _,ix=np.unique(pix[good],axis=0,return_index=True);a=raw[good][ix,:,0];cnt=raw[good][ix,:,1];xx=x[good][ix]
            rr["unique_pixel_mean_pavd"]=a[:,2:].mean(0).tolist();rr["unique_pixel_mean_RH98"]=float(a[:,0].mean());rr["unique_pixel_mean_PAI"]=float(a[:,1].mean());rr["unique_pixel_mean_profile_centroid"]=float(xx[:,3].mean());rr["zero_profile_pixels"]=int((xx[:,2]==1).sum());rr["per_metric_count_mismatch_pixels"]=int(np.any(cnt!=cnt[:,:1],axis=1).sum())
        out[str(cut)]=rr
        if cut==10:features=x[inv].reshape(n,7,6);primary=keep
    r["support"]=out
    return features,primary
def design(X,F,name):
    # F: start and 3 exact/center query features, 6 fields [RH98,PAI,zero,centroid,low,mid]
    S=np.broadcast_to(F[:,0:1],F[:,1:4].shape);E=F[:,1:4]
    h=np.concatenate([X,S[:,:,:1],E[:,:,:1]],axis=2)
    a=np.concatenate([h,S[:,:,1:3],E[:,:,1:3]],axis=2)
    return {"C":X,"H":h,"A":a,"V":np.concatenate([a,E[:,:,3:]],axis=2)}
def aggregate(a,boot):
    m=a.mean(1)
    def gg(x):return {"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(x)}
    return {"loss":dict(zip(MODELS,m.mean(0).tolist())),"by_horizon":{str(int(t)):dict(zip(MODELS,a[:,i].mean(0).tolist())) for i,t in enumerate(H)},"gains":{x+"_minus_"+y:gg(m[:,MODELS.index(x)]-m[:,MODELS.index(y)]) for x,y in CONTRASTS}}
def evaluate(d,prep,feat,keep):
    D,_,_=v8.geometry(d);X,Y=v9.inputs(d,D,d["dG"]);z=prep["grids"]["fixed"];ids=d["ids"]
    XX={"exact":design(X,feat[:,:4],"exact"),"cell":design(z["X"],np.concatenate([feat[:,:1],feat[:,4:7]],axis=1),"cell")}
    yb=np.searchsorted(BINS,Y,side="right")-1;out={}
    for mode,ff in v7.folds(d).items():
        held=np.zeros(len(ids),bool);store={k:np.full((len(ids),3,4),np.nan) for k in ["exact","cell"]};rows=[];stops=Counter()
        for f,(tr,te) in enumerate(ff):
            tr=tr&keep;te=te&keep
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"leak")
            try:
                v={k:np.empty((te.sum(),3,4)) for k in XX};co={}
                for g,models in XX.items():
                    co[g]={}
                    for j,(name,x) in enumerate(models.items()):
                        need(np.isfinite(x[tr]).all() and np.isfinite(x[te]).all(),"complete predictors")
                        m=v9.fit_shared_rows(x,Y,ids,tr,[0,1,2],())
                        co[g][name]={"slopes":m["b"][2:].tolist(),"gradient":m["gradient"],"clipped":float(np.mean(abs((x[te]-m["mu"])/m["sd"])>4))}
                        for h in range(3):
                            loc,sd=v9.spredict(m,x[te,h],U[h])
                            v[g][:,h,j]=v9.nll(loc,sd,Y[te,h]) if g=="exact" else -np.log(v9.probs(loc,sd)[np.arange(te.sum()),yb[te,h]])
                need(all(np.isfinite(x).all() for x in v.values()),"scores finite")
            except ValueError as e:stops[str(e)[:100]]+=1;continue
            for k in v:store[k][te]=v[k]
            held[te]=True;rows.append({"fold":f,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"coefficients":co})
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops)};continue
        u=sorted(set(ids[held]));rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)))
        cov=float(held.sum()/keep.sum());support=cov==1 if mode=="individual" else cov>=.7 and len(u)>=5
        scores={k:aggregate(np.array([v[held&(ids==i)].mean(0) for i in u]),boot) for k,v in store.items()}
        def passed(x):return x["gain"]>0 and x["interval"][0]>0 and x["positive"]>=math.ceil(2*len(u)/3)
        gate=support and all(passed(scores[k]["gains"][g]) for k in scores for g in ["A_minus_V","C_minus_V"])
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","anchors":int(held.sum()),"individuals":len(u),"coverage":cov,"scores":scores,"gate":bool(gate),"folds":rows,"stops":dict(stops)}
    return out
def selftest():
    a=np.zeros((3,18,2));a[:,:,1]=15;a[:,0,0]=25;a[:,1,0]=2;a[0,2,0]=.4;a[1,6,0]=.4;a[2,4,1]=3
    x,g,_=profile(a,10);need(g.tolist()==[True,True,False] and x[0,3]==2.5 and x[0,4]==1 and x[1,3]==22.5 and x[1,5]==1 and np.isnan(x[2]).all(),"profile synthetic")
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    with MemoryFile() as mem:
        with mem.open(driver="GTiff",width=16,height=16,count=2,dtype="float32",transform=from_origin(1,2,1,1),crs="EPSG:6933") as dst:dst.write(np.ones((2,16,16),np.float32))
        raw=mem.read()
    def toy_opener(path,mode="rb"):
        name=Path(path).name
        if name=="test":return io.BytesIO(b"")
        if name=="synthetic_v13.tif":return io.BytesIO(raw)
        raise FileNotFoundError("optional sidecar")
    with rasterio.open("synthetic_v13.tif",opener=toy_opener) as src:
        need(src.crs.to_epsg()==6933 and src.read(1).sum()==256,"GDAL opener smoke test")
    return {"stratum_order":True,"count_threshold":True,"opener_probe_smoke_test":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=v10.PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"panel":a.panel,"status":"START","source_doi":"10.3334/ORNLDAAC/2339","temporal_scope":"retrospective full-mission 2019-04-17–2023-03-16, not date-matched"}
    try:
        r["synthetic"]=selftest();s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
        sr={};d,st=v7.prep(s,sr);need(d is not None,"V7 prep "+st)
        old7=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text());old=json.loads((v1.HERE/("v10_"+a.panel+"_receipt.json")).read_text())
        need(sr["raw_sha256"]==old7["raw_sha256"]==old["raw_sha256"] and sr["anchor_attrition"]==old7["anchor_attrition"] and len(d["ids"])==old7["eligible_anchors"] and len(set(d["ids"]))==old7["eligible_individuals"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"V7 replay")
        ss={};prep,st=v10.prep_cells(d,ss);need(prep is not None,"V10 prep "+st);need(int(prep["keep"].sum())==old["common_support"]["eligible_anchors"],"V10 roster")
        r.update(source_replay=True,anchors=int(prep["keep"].sum()),individuals=len(set(d["ids"][prep["keep"]])))
        q=np.concatenate([d["xy"][:,1:2],d["xy"][:,2:],np.stack([v2.geocenter(d["xy"][:,1],q["offset"]) for q in prep["grids"]["fixed"]["horizons"]],axis=1)],axis=1)
        xy,inv=np.unique(q.reshape(-1,2),axis=0,return_inverse=True);r["queries"]=len(xy)
        rr={};r["gedi"]=rr;raw,pix=fetch_profiles(xy,rr);feat,keep=summarize_support(d,prep,raw,pix,inv,r)
        if keep.sum()<150 or len(set(d["ids"][keep]))<8:r["status"]="PROFILE_SUPPORT_STOP"
        else:
            r["validation"]=evaluate(d,prep,feat,keep);r["primary_gate"]=all(r["validation"].get(k,{}).get("gate",False) for k in ["individual","joint"]);r["status"]="PROFILE_PREDICTION_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:180] if isinstance(e,ValueError) and "://" not in str(e) else "see source-stage receipt")
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8")
    print("GPS_3D_V13_RESULT "+payload,flush=True)
if __name__=="__main__":main()
