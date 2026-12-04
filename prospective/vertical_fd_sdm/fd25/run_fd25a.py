"""FD25A bounded, independent Landsat-loss / annual-GEDI pilot."""
import os, io, zipfile, hashlib, json, sys, pathlib, math
import numpy as np, pandas as pd, requests, rasterio
from pyproj import Transformer
from rasterio.windows import Window
ROOT=pathlib.Path("fd25_out");ROOT.mkdir(exist_ok=True)
REG=sys.argv[1]
SOURCE="https://storage.googleapis.com/earthenginepartners-hansen/GFC-2022-v1.10/"
PFX="Hansen_GFC-2022-v1.10_"
receipt={"status":"START","region":REG,"source":"Hansen/UMD/Google/USGS/NASA CC BY 4.0","product":"GFC-2022-v1.10","files":[]}
def sha(b):return hashlib.sha256(b).hexdigest()
def save():
    (ROOT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
def require(v,msg):
    if not v:raise ValueError(msg)
def tilecode(top,left):
    return f"{abs(top):02d}{'N' if top>=0 else 'S'}_{abs(left):03d}{'E' if left>=0 else 'W'}"
def getfile(layer,tile):
    name=PFX+layer+"_"+tile+".tif"; url=SOURCE+name;p=ROOT/name
    n=0;hh=hashlib.sha256()
    with requests.get(url,stream=True,timeout=(15,90)) as r:
        r.raise_for_status()
        require("text/html" not in r.headers.get("Content-Type","").lower(),"HTML not raster")
        with p.open("wb") as f:
            for b in r.iter_content(1024*1024):
                if not b:continue
                n+=len(b);require(n<=750*1024**2,"tile cap 750 MiB");hh.update(b);f.write(b)
        if r.headers.get("Content-Length") and not r.headers.get("Content-Encoding"):
            require(n==int(r.headers["Content-Length"]),"length")
        generation=r.headers.get("x-goog-generation")
    receipt["files"].append({"layer":layer,"name":name,"bytes":n,"sha256":hh.hexdigest(),"generation":generation});save()
    return p
def sample_exact(ds,lon,lat):
    # GDAL's full-resolution block reads, not overview sampling.
    tr=ds.transform; require(tr.b==0 and tr.d==0 and tr.a>0 and tr.e<0,"rectilinear grid")
    rr=np.floor((lat-tr.f)/tr.e).astype("int32")
    cc=np.floor((lon-tr.c)/tr.a).astype("int32")
    require(np.all((rr>=0)&(rr<ds.height)&(cc>=0)&(cc<ds.width)),"point outside tile")
    bh,bw=ds.block_shapes[0];nb=(ds.width+bw-1)//bw
    code=(rr//bh).astype("int64")*nb+cc//bw
    order=np.argsort(code,kind="stable"); ids,st,ct=np.unique(code[order],return_index=True,return_counts=True)
    vals=np.empty(rr.size,np.uint8)
    for k,j,n in zip(ids,st,ct):
        ix=order[j:j+n];r0=int(k//nb)*bh;c0=int(k%nb)*bw
        a=ds.read(1,window=Window(c0,r0,min(bw,ds.width-c0),min(bh,ds.height-r0)))
        vals[ix]=a[rr[ix]-r0,cc[ix]-c0]
    # Independent point extraction on bounded deterministic check positions.
    ii=np.linspace(0,len(rr)-1,min(32,len(rr)),dtype=int)
    chk=np.array([next(ds.sample([(float(lon[i]),float(lat[i]))]))[0] for i in ii])
    require(np.array_equal(vals[ii],chk),"independent sample mismatch")
    return vals
def avg(d,c):
    v=float(d[c].mean()) if len(d) else float("nan")
    return v if math.isfinite(v) else None
def match(df,high,case):
    # Row/column ordering, block-based exact match, no response used.
    t=df[df.loss>=high].sort_values(["row","col"])
    c=df[df.loss==0].sort_values(["row","col"])
    pairs=[]
    for block,tt in t.groupby("block",sort=True):
        cc=c[c.block==block].copy()
        for i,r in tt.iterrows():
            if cc.empty:break
            a=abs(cc.H20-r.H20);b=abs(cc.forest-r.forest)
            ok=(a<=3)&(b<=.15)
            if not ok.any():continue
            scores=(a[ok]/3)**2+(b[ok]/.15)**2
            j=scores.idxmin();v=cc.loc[j];cc=cc.drop(j)
            pairs.append(dict(case=case,threshold=high,block=block,treated=int(i),control=int(j),
                row_t=int(r.row),col_t=int(r.col),row_c=int(v.row),col_c=int(v.col),
                delta_t=float(r.delta),delta_c=float(v.delta),effect=float(r.delta-v.delta),
                median_effect=float(r.meddelta-v.meddelta),H20diff=float(r.H20-v.H20),
                forestdiff=float(r.forest-v.forest),loss_t=float(r.loss),count20diff=float(r.count20-v.count20),
                count22diff=float(r.count22-v.count22)))
    a=pd.DataFrame(pairs);result=dict(case=case,threshold=high,n_eligible=len(df),n_high=len(t),n_zero=len(c),
      high_mean=avg(t,"delta"),zero_mean=avg(c,"delta"),crude_H20_diff=avg(t,"H20")-avg(c,"H20") if len(t) and len(c) else None,
      crude_forest_diff=avg(t,"forest")-avg(c,"forest") if len(t) and len(c) else None,
      matched_n=len(a))
    if len(a):
        require(a.treated.is_unique and a.control.is_unique,"reused matches")
        require((a.H20diff.abs()<=3+1e-12).all() and (a.forestdiff.abs()<=.15+1e-12).all(),"caliper")
        blocks=a.groupby("block").effect.mean().to_numpy()
        result.update(n_blocks=len(blocks),pair_effect=avg(a,"effect"),block_effect=float(blocks.mean()),median_pair_effect=avg(a,"median_effect"),
          match_t_mean=avg(a,"delta_t"),match_c_mean=avg(a,"delta_c"),matched_H20_diff=avg(a,"H20diff"),matched_forest_diff=avg(a,"forestdiff"))
        if len(blocks)>4:
            rng=np.random.default_rng(20261204)
            boot=blocks[rng.integers(len(blocks),size=(999,len(blocks)))].mean(1)
            result["block_bootstrap_95"]=np.quantile(boot,[.025,.975]).tolist()
    return result,a
def main():
    outer=pathlib.Path("annual.zip").read_bytes()
    require(sha(outer)=="a5593b9822e4796120838f78cfec29523db5a1cf17bb934418fa30bbbacfa608","annual ZIP sha")
    with zipfile.ZipFile(io.BytesIO(outer)) as z:
        require(z.testzip() is None,"annual CRC");b=z.read("annual_native.npz")
    require(sha(b)=="fca615b895a55730671029604a1beca16fc4a5f5795da6842412522559d92b44","annual NPZ sha")
    a=np.load(io.BytesIO(b),allow_pickle=False)
    row,col,reg=a["row"],a["col"],a["region"]
    require(len(row)==167361 and sha(np.c_[row,col,reg].astype("<i4").tobytes())=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","native grid hash")
    regions=list(a["regions"]);require(REG in regions,"unknown region "+repr(regions))
    ok=reg==regions.index(REG)
    for y in [2020,2022]:
        h,se,c=a[f"mean_{y}"],a[f"se_{y}"],a[f"count_{y}"]
        ok&=np.isfinite(h)&(h>0)&(h<=80)&np.isfinite(se)&(se>=0)&np.isfinite(c)&(c>=100)
    ok&=a["mean_2020"]>=5
    tr=a["transform"];require(int(a["epsg"])==6933 and tr[1]==0 and tr[3]==0,"native CRS")
    conv=Transformer.from_crs(6933,4326,always_xy=True)
    x0=tr[2]+col*tr[0];x1=x0+tr[0];y0=tr[5]+row*tr[4];y1=y0+tr[4]
    lon0,lat0=conv.transform(x0,y1);lon1,lat1=conv.transform(x1,y0)
    west=np.floor(lon0/10).astype(int)*10;top=np.ceil(lat1/10).astype(int)*10
    ok&=(lon1<=west+10)&(lat0>=top-10)&(west>=-180)&(west<180)&(top<=80)&(top>=-50)
    ids=np.flatnonzero(ok); tiles=np.array([tilecode(top[i],west[i]) for i in ids])
    u,c=np.unique(tiles,return_counts=True);cand=sorted(zip(u.tolist(),c.tolist()),key=lambda v:(-v[1],v[0]))
    require(len(cand)>0,"no enclosed eligible cells");tile,n=cand[0];idx=ids[tiles==tile]
    receipt.update(tile=tile,candidate_tiles=cand,eligible_native=int(len(idx)),native_grid_sha256="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f",status="TILE_SELECTED");save()
    f=(np.arange(24)+.5)/24;gx,gy=np.meshgrid(f,f)
    xx=x0[idx,None]+tr[0]*gx.ravel()[None,:];yy=y0[idx,None]+tr[4]*gy.ravel()[None,:]
    lon,lat=conv.transform(xx.ravel(),yy.ravel());samples={};geom=None
    for layer in ["lossyear","datamask","treecover2000"]:
        p=getfile(layer,tile)
        with rasterio.open(p) as ds:
            require(ds.count==1 and ds.dtypes[0]=="uint8" and ds.crs.to_epsg()==4326,"GFC schema")
            receipt["files"][-1].update(transform=list(ds.transform),width=ds.width,height=ds.height,crs=str(ds.crs),nodata=ds.nodata);save()
            require(ds.width==40000 and ds.height==40000 and abs(ds.transform.a-.00025)<1e-10 and abs(ds.transform.e+.00025)<1e-10,"resolution: expected native 0.00025-degree tile")
            g=(tuple(ds.transform),ds.width,ds.height,str(ds.crs))
            if geom is None:geom=g
            else:require(g==geom,"layer geometry mismatch")
            samples[layer]=sample_exact(ds,lon,lat).reshape(len(idx),576)
        p.unlink()
    Y=samples["lossyear"];D=samples["datamask"];T=samples["treecover2000"]
    require(np.all(Y<=22) and np.all(D<=2) and np.all(T<=100),"GFC value ranges")
    receipt["geometry"]=list(geom);receipt["sample_points"]=int(Y.size)
    bas=pd.DataFrame({"row":row[idx],"col":col[idx],"H20":a["mean_2020"][idx],"H22":a["mean_2022"][idx],"H21":a["mean_2021"][idx],
        "count20":a["count_2020"][idx],"count22":a["count_2022"][idx],"count21":a["count_2021"][idx],
        "se20":a["se_2020"][idx],"se22":a["se_2022"][idx],"se21":a["se_2021"][idx],
        "meddelta":a["median_2022"][idx]-a["median_2020"][idx]})
    bas["delta"]=bas.H22-bas.H20;bas["block"]= (bas.row//5).astype(str)+":"+ (bas.col//5).astype(str)
    bas["lat"],bas["lon"]=conv.transform((x0[idx]+x1[idx])/2,(y0[idx]+y1[idx])/2)[::-1]
    cases=[("primary",30,np.arange(576)),("cover10",10,np.arange(576)),("cover50",50,np.arange(576))]
    grid=np.arange(576).reshape(24,24)
    for i in [0,1]:
      for j in [0,1]:cases.append((f"lattice{i}{j}",30,grid[i::2,j::2].ravel()))
    summaries=[];allpairs=[]
    for case,cov,sub in cases:
        land=D[:,sub]==1;bf=land&(T[:,sub]>=cov)&((Y[:,sub]==0)|(Y[:,sub]>=21))
        nbf=bf.sum(1);L21=(bf&(Y[:,sub]==21)).sum(1);L22=(bf&(Y[:,sub]==22)).sum(1)
        d=bas.copy();d["land"]=land.mean(1);d["forest"]=nbf/len(sub)
        d["forest_n"]=nbf;d["loss21"]=np.divide(L21,nbf,out=np.zeros(len(idx),float),where=nbf>0)
        d["loss22"]=np.divide(L22,nbf,out=np.zeros(len(idx),float),where=nbf>0);d["loss"]=d.loss21+d.loss22
        d=d[(d.land>=.8)&(d.forest>=.25)].copy()
        require((d.loss.between(0,1)).all(),"exposure")
        if case=="primary":
            d.to_csv(ROOT/"native_primary.csv",index_label="sample_index")
        for thr in ([.01,.02,.05] if case=="primary" else [.02]):
            s,pp=match(d,thr,case);summaries.append(s)
            if len(pp):allpairs.append(pp)
    pd.DataFrame(summaries).to_csv(ROOT/"summary.csv",index=False)
    if allpairs:pd.concat(allpairs,ignore_index=True).to_csv(ROOT/"pairs.csv",index=False)
    # Verify selected raw samples and retain compact complete sample data.
    np.savez_compressed(ROOT/"samples.npz",row=row[idx],col=col[idx],lossyear=Y,datamask=D,treecover2000=T)
    receipt.update(status="PILOT_COMPLETE",summary=summaries)
    save()
    print("FD25_RESULT "+json.dumps({"region":REG,"tile":tile,"eligible_native":len(idx),"sample_points":int(Y.size),"summary":summaries},allow_nan=False),flush=True)
try:main()
except Exception as e:
    receipt.update(status="SOURCE_OR_SCHEMA_STOP",error_type=type(e).__name__,error=str(e)[:240]);save();raise
