#!/usr/bin/env python3
"""Compare fixed elevation-change models with continuous mapped surface proxies."""
import argparse, csv, hashlib, io, json, math, re, tempfile
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote
import requests, numpy as np, rasterio
from rasterio.io import MemoryFile
from rasterio.windows import Window
import source_preflight as pre

HERE=Path(__file__).resolve().parent
EXPECTED={"hypsignathus":1372,"phyllostomus_2022":5620,"phyllostomus_2023":2576}
UA={"User-Agent":"batter-reference-planes-research/1.0"}
def need(a,msg):
    if not a: raise ValueError(msg)
def sha(x): return hashlib.sha256(x).hexdigest()
def get(url,timeout=90):
    r=requests.get(url,headers=UA,timeout=timeout)
    r.raise_for_status()
    return r.content
def tile(y,x): return ("N" if y>=0 else "S")+f"{abs(y):02d}"+("E" if x>=0 else "W")+f"{abs(x):03d}"
def faburl(y,x):
    g0=(10*(y//10),10*(x//10))
    group=tile(*g0)+"-"+tile(g0[0]+10,g0[1]+10)+"_FABDEM_V1-2"
    return "https://huggingface.co/buckets/links-ads/fabdem/resolve/tiles/"+group+"/"+tile(y,x)+"_FABDEM_V1-2.tif"

def pair_records(s):
    raw=get(s["url"],120)
    receipt=pre.inventory(raw,s)
    need(receipt["counts"]["movement_pairs_GEDI_time_lat_upper_bound"]==EXPECTED[s["id"]],"prior source support")
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    cols={pre.norm(k):k for k in reader.fieldnames}
    def val(r,k): return r.get(cols.get(pre.norm(k),""),"") or ""
    by=defaultdict(list)
    for r in reader:
        if val(r,"visible").strip().lower() in pre.FALSE or any(val(r,k).strip().lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier")):continue
        i=val(r,s["iid"]).strip();t=pre.time(val(r,s["time"]));x,y=(pre.number(val(r,k)) for k in s["xy"]);z=val(r,s["height"])
        if not pre.present(i) or t is None or x is None or y is None or not(-180<=x<=180 and -90<=y<=90) or not pre.present(z):continue
        by[i].append((t,x,y,z))
    xy=[];z=[];ids=[]
    for i,seq in by.items():
        seq.sort();dup=Counter(r[0] for r in seq);k=0
        while k+1<len(seq):
            a,b=seq[k:k+2];dt=(b[0]-a[0]).total_seconds()
            if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=pre.distance(a[1:3],b[1:3])/dt<=60:
                if a[0]>=pre.GEDI_START and b[0]>=pre.GEDI_START and abs(a[2])<=51.6 and abs(b[2])<=51.6:
                    xy.extend([a[1:3],b[1:3]]);z.extend([a[3],b[3]]);ids.append(i)
                k+=2
            else:k+=1
    need(len(ids)==EXPECTED[s["id"]],"same pairs")
    return np.array(xy,float),z,np.array(ids),receipt["sha256"]

def sampling(src,xy,kind):
    """Local native pixel and square approximately 90-m means, grouped reads."""
    need(src.count==1 and src.crs.to_epsg()==4326,"single-band WGS84 raster")
    need(src.transform.b==0 and src.transform.d==0 and src.transform.a>0 and src.transform.e<0,"north-up raster")
    p=src.transform; lat=float(np.median(xy[:,1]))
    dx=p.a*111195*math.cos(math.radians(lat));dy=-p.e*111195
    need((5<=dx<=45 and 5<=dy<=45),"unexpected native pixel size")
    ry=max(0,int(round((90/dy-1)/2)));rx=max(0,int(round((90/dx-1)/2)))
    rows,cols=rasterio.transform.rowcol(p,xy[:,0],xy[:,1]);rows=np.array(rows);cols=np.array(cols)
    good=(rows>=0)&(cols>=0)&(rows<src.height)&(cols<src.width)
    v=np.full((len(xy),2),np.nan)
    groups=defaultdict(list)
    for i in np.flatnonzero(good): groups[(rows[i]//512,cols[i]//512)].append(i)
    scale,offset=src.scales[0],src.offsets[0]
    need(np.isfinite(scale) and scale>0 and np.isfinite(offset),"invalid raster scale")
    for _,ix in groups.items():
        a=max(0,int(rows[ix].min())-ry);b=min(src.height,int(rows[ix].max())+ry+1)
        c=max(0,int(cols[ix].min())-rx);d=min(src.width,int(cols[ix].max())+rx+1)
        zz=src.read(1,window=Window(c,a,d-c,b-a),masked=True).astype(float).filled(np.nan)*scale+offset
        lo,hi=(0,100) if kind=="C" else (-500,9000)
        zz[(zz<lo)|(zz>hi)]=np.nan
        for i in ix:
            r=rows[i]-a;s=cols[i]-c
            v[i,0]=zz[r,s]
            if r>=ry and s>=rx and r+ry<len(zz) and s+rx<zz.shape[1]:
                win=zz[r-ry:r+ry+1,s-rx:s+rx+1]
                if np.isfinite(win).all():v[i,1]=win.mean()
    meta={"crs":str(src.crs),"dtype":src.dtypes[0],"pixel_m_approx":[dx,dy],"neighborhood_pixels":[2*ry+1,2*rx+1],"scale":scale,"offset":offset,
          "finite_native":int(np.isfinite(v[:,0]).sum()),"sample_sha256":sha(v.tobytes())}
    return v,meta

def source_index():
    html=get("https://langnico.github.io/globalcanopyheight/assets/tile_index.html").decode()
    m=re.search(r'geo_json_[a-f0-9]+_add\((\{"bbox".*?\})\);',html,re.S)
    need(m,"ETH tile index parser")
    obj=json.loads(m.group(1))
    return {f["properties"]["tile_name"]:f["properties"]["href_canopy_height"] for f in obj["features"]}

def raster_join(xy,kind,report):
    result=np.full((len(xy),2),np.nan);groups=defaultdict(list)
    n=3 if kind=="C" else 1
    for i,(x,y) in enumerate(xy):groups[(n*math.floor(y/n),n*math.floor(x/n))].append(i)
    index=source_index() if kind=="C" else None
    report[kind+"_tiles"]=[];report[kind+"_tile_stops"]=[]
    for (y,x),ix in groups.items():
        name=tile(y,x);entry={"tile":name}
        try:
            if kind=="C":
                filename="ETH_GlobalCanopyHeight_10m_2020_"+name+"_Map.tif"
                need(filename in index,"no official canopy tile")
                url=index[filename]
                with requests.get(url,headers={**UA,"Range":"bytes=0-16383"},stream=True,timeout=30) as rr:
                    entry["http_range_status"]=rr.status_code
                    need(rr.status_code==206,"ETH remote range unsupported")
                    magic=next(rr.iter_content(16),b"")[:4];need(magic in (b"II*\x00",b"MM\x00*",b"II+\x00",b"MM\x00+"),"not TIFF")
                with rasterio.Env(GDAL_HTTP_TIMEOUT=35,GDAL_HTTP_MAX_RETRY=1,GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=""):
                    with rasterio.open("/vsicurl/"+url) as src:v,meta=sampling(src,xy[ix],kind)
            else:
                url=faburl(y,x); raw=get(url,120);entry["file_sha256"]=sha(raw)
                with MemoryFile(raw) as mem,mem.open() as src:v,meta=sampling(src,xy[ix],kind)
            result[ix]=v;entry.update(meta);report[kind+"_tiles"].append(entry)
        except Exception as e:
            entry["error_type"]=type(e).__name__
            if isinstance(e,requests.HTTPError):entry["http_status"]=e.response.status_code
            if isinstance(e,ValueError):entry["reason"]=str(e)[:120]
            report[kind+"_tile_stops"].append(entry)
    return result

def geoid(xy,name,report):
    # NGA grid values are undulation N=h-H. Bilinear at pixel centres.
    raw=get("https://cdn.proj.org/"+name,120)
    with MemoryFile(raw) as mem,mem.open() as src:
        need(src.count==1 and src.transform.b==src.transform.d==0,"geoid grid")
        p=~src.transform;xx=xy[:,0].copy()
        if src.bounds.left>=0:xx%=360
        c,r=p*(xx,xy[:,1]);c=np.array(c)-.5;r=np.array(r)-.5
        i=np.floor(r).astype(int);j=np.floor(c).astype(int)
        need((i>=0).all() and (j>=0).all() and (i+1<src.height).all() and (j+1<src.width).all(),"geoid grid bounds")
        i0,i1=i.min(),i.max()+2;j0,j1=j.min(),j.max()+2
        a=src.read(1,window=Window(j0,i0,j1-j0,i1-i0),masked=True).astype(float).filled(np.nan);f=r-i;g=c-j;i=i-i0;j=j-j0
        v=(1-f)*(1-g)*a[i,j]+(1-f)*g*a[i,j+1]+f*(1-g)*a[i+1,j]+f*g*a[i+1,j+1]
    need(np.isfinite(v).all() and np.max(np.abs(v))<150,"geoid values")
    report[name]={"file_sha256":sha(raw),"range_m":[float(v.min()),float(v.max())],"sample_sha256":sha(v.tobytes())}
    return v

def stats(z,g,c,ids,mask,setting):
    groups=Counter(ids[mask]);ro=[i for i,n in groups.items() if n>=20]
    use=mask&np.isin(ids,ro)
    result={"setting":setting,"candidate_pairs":int(mask.sum()),"eligible_pairs":int(use.sum()),"eligible_individuals":len(ro)}
    if len(ro)<3:return {**result,"status":"SUPPORT_STOP"}
    dg=g[use];dc=c[use];dz=z[use];ii=ids[use]
    p=np.column_stack([np.zeros(len(dg)),dg,dg+dc]);err=np.abs(dz[:,None]-p)
    mse=(dz[:,None]-p)**2
    W=np.array([err[ii==i].mean(0) for i in ro]);M=np.array([mse[ii==i].mean(0) for i in ro])
    sdG,sdC=float(dg.std()),float(dc.std());r=float(np.corrcoef(dg,dc)[0,1]) if sdG>0 and sdC>0 else None
    names=["absolute","ground","canopy"]
    result.update(status="SCORED",MAE=dict(zip(names,map(float,W.mean(0)))),RMSE=dict(zip(names,map(float,np.sqrt(M.mean(0))))),
        delta_G_sd=sdG,delta_C_sd=sdC,delta_G_C_corr=r,
        distinct_surface_variation=sdC>=5 and r is not None and abs(r)<.9,
        delta_G_rms=float(np.sqrt(np.mean(dg**2))),delta_C_rms=float(np.sqrt(np.mean(dc**2))))
    rng=np.random.default_rng(20261203);b=rng.integers(len(ro),size=(4999,len(ro)));contr={}
    for a,bj in [(0,1),(0,2),(1,2)]:
        d=W[:,a]-W[:,bj];bb=d[b].mean(1);omit=(d.sum()-d)/(len(d)-1)
        contr[names[a]+"_minus_"+names[bj]]={"MAE_gain_m":float(d.mean()),"individual_bootstrap_95":np.quantile(bb,[.025,.975]).tolist(),"positive_individuals":int((d>0).sum()),"omit_range":[float(omit.min()),float(omit.max())]}
    result["contrasts"]=contr
    return result
def selftest():
    # exact difference model with synthetic canopy-following, tests aggregation, no biological data
    ids=np.repeat(np.arange(4),25);g=np.tile(np.arange(25),4).astype(float);c=np.tile(np.sin(np.arange(25))*10,4);r=stats(g+c,g,c,ids,np.ones(100,bool),"synthetic")
    need(r["MAE"]["canopy"]==0 and r["eligible_individuals"]==4,"selftest")
    need(faburl(9,-83).endswith("N00W090-N10W080_FABDEM_V1-2/N09W083_FABDEM_V1-2.tif"),"FAB tile")
def main():
    a=argparse.ArgumentParser();a.add_argument("--panel",choices=list(EXPECTED),required=True);a.add_argument("--out",type=Path,required=True);args=a.parse_args()
    s=next(x for x in json.loads((HERE/"sources.json").read_text())["sources"] if x["id"]==args.panel)
    report={"panel":args.panel,"status":"START","numeric_GPS_height_values_parsed":False,"scoring_admission":False,"scores":[]}
    try:
        selftest()
        xy,z_raw,ids,source_hash=pair_records(s);report.update(candidate_pairs=len(ids),source_sha256=source_hash)
        C=raster_join(xy,"C",report);G=raster_join(xy,"G",report)
        valid=np.isfinite(C[:,0])&np.isfinite(G[:,0]);common=valid.reshape(-1,2).all(1)
        report["valid_surface_pairs"]=int(common.sum());report["coverage"]=float(common.mean())
        if common.mean()<.8:
            report["status"]="SURFACE_SUPPORT_STOP"
        else:
            N08=geoid(xy,"us_nga_egm08_25.tif",report)
            N96=geoid(xy,"us_nga_egm96_15.tif",report) if "ellipsoid" not in s["height"] else None
            z=np.array([pre.number(x) if pre.number(x) is not None else np.nan for x in z_raw]);report["numeric_GPS_height_values_parsed"]=True
            Z=z-N08 if "ellipsoid" in s["height"] else z.copy()
            diff=lambda x:x.reshape(-1,2)[:,1]-x.reshape(-1,2)[:,0]
            finiteZ=np.isfinite(Z.reshape(-1,2)).all(1)
            report["nonfinite_GPS_pairs"]=int((~finiteZ).sum())
            forest=(C[:,0]>=5).reshape(-1,2).all(1)
            report["forest_pairs_before_individual_gate"]=int((common&forest&finiteZ).sum())
            for label,j,fo in [("native_forest",0,True),("native_all",0,False),("neighborhood_forest",1,True)]:
                ok=np.isfinite(C[:,j]).reshape(-1,2).all(1)&np.isfinite(G[:,j]).reshape(-1,2).all(1)&finiteZ
                if fo:ok&=forest
                report["scores"].append(stats(diff(Z),diff(G[:,j]),diff(C[:,j]),ids,ok,label))
            if N96 is not None:report["scores"].append(stats(diff(Z+N96-N08),diff(G[:,0]),diff(C[:,0]),ids,common&forest&finiteZ,"EGM96_assumed_native_forest"))
            report["status"]="EXPLORATORY_SCORING_COMPLETE"
    except Exception as e:
        report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):report["reason"]=str(e)[:120]
        if isinstance(e,requests.HTTPError):report["http_status"]=e.response.status_code
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
