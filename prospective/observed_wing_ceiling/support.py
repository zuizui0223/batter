"""Support-only observed upper-tail census; no response/structure association."""
import json,sys,re
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
sys.path.insert(0,str(Path("prospective/macro_community_fd").resolve()))
from macro_fd_v15_batamp_admission import ROOT,PIN,FILES,verify,numbers,dictionary
from macro_fd_v4_global_ranges import read_ranges,wing
from macro_fd_v5_structure import edges,check_overlap,climate,gedi
from macro_fd_v16_batamp_structure import CLIM_HASH,ENV_HASH
from macro_fd_v17_batamp_sorting import components,blockkeys

OUT=Path("observed_ceiling_support.json")
o={"status":"START","scope":"support only; no observed trait quantiles, no ecological association","source_commit":PIN}
def save():
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("OBS_CEILING_SUPPORT="+json.dumps(o,separators=(",",":"),allow_nan=False),flush=True)
def need(q,msg):
    if not q:raise ValueError(msg)
def census(t):
    if t.empty:return {"units":0,"sites":0,"cells":0,"blocks2":0,"components":0,"detected_taxa":0,"variable_menu_cells":0,"gate":False}
    a={"units":len(t),"sites":int(t.siteId.nunique()),"cells":int(t.cell.nunique()),"blocks2":len(set(blockkeys(t,2))),"components":len(set(components(t))),"detected_taxa":len({n for ns in t.detected_names for n in ns}),"variable_menu_cells":int(t.loc[t.possible_q90_span.gt(1e-10),"cell"].nunique())}
    a["gate"]=all(a[k]>=n for k,n in {"units":100,"sites":60,"cells":20,"blocks2":15,"components":10,"detected_taxa":8}.items())
    return a
def selftest():
    x=np.arange(10,dtype=float)
    need(np.quantile(x[-5:],.9)-np.quantile(x[:5],.9)==5.,"order-stat span")
    need(np.quantile(x,.9)-np.quantile(x,.9)==0.,"full menu")
def main():
    selftest()
    o["files"]={k:verify(ROOT,PIN,k,v) for k,v in FILES.items()}
    for k in ("ui/src/config.js","analysis/README.md","analysis/merge.py"):
        o["files"][k]=verify(ROOT,PIN,k)
    spec=dictionary((ROOT/"ui/src/config.js").read_text())
    d=pd.read_feather(ROOT/"ui/static/data/detectors.feather")
    s=pd.read_feather(ROOT/"ui/static/data/spp_detections.feather")
    numbers(d,["id","siteId","micHt","lat","lon"])
    numbers(s,["detId","year","month","species","detections","detectionNights","detectorNights"])
    need(len(d)==9485 and len(s)==262107 and d.id.is_unique and s.detId.isin(d.id).all() and not s.duplicated(["detId","year","month","species"]).any() and s.detections.sum()==6982180,"source roster")
    need((s.detectionNights<=s.detectorNights).all() and ((s.detections>0)==(s.detectionNights>0)).all(),"source detection semantics")
    s["name"]=s.species.map(spec);need(s.name.notna().all(),"name dictionary")
    names,R,shape,crs,T=read_ranges(o);w=wing(o)
    nm=sorted(set(names)&set(w.index));need(len(nm)==264,"wing roster")
    wl=np.log(w.loc[nm,"WL_N_m2"].astype(float));need(np.isfinite(wl).all(),"wing loading")
    for k in ("source","countType","dataset"):d[k]=d[k].astype(object).fillna("").astype(str).str.strip()
    good=d.lon.between(-170,-50)&d.lat.between(15,51.6)&np.isfinite(d.micHt)&d.micHt.gt(0)&d.siteId.notna()&d.source.isin(["batamp","nabat"])&d.countType.isin(["a","p"])&d.dataset.ne("")
    d=d.loc[good,["id","siteId","micHt","lat","lon","source","countType","dataset"]].copy()
    tr=Transformer.from_crs(4326,crs,always_xy=True);rev=Transformer.from_crs(crs,4326,always_xy=True)
    x,y=tr.transform(d.lon.to_numpy(),d.lat.to_numpy());col,row=(~T)*(x,y)
    d["col"]=np.floor(col).astype(int);d["row"]=np.floor(row).astype(int)
    interior=(np.minimum(col%1,1-col%1)*T.a>=15000)&(np.minimum(row%1,1-row%1)*abs(T.e)>=15000)
    _,a=rev.transform(np.zeros(len(d)),T.f+d.row.to_numpy()*T.e)
    _,b=rev.transform(np.zeros(len(d)),T.f+(d.row.to_numpy()+1)*T.e)
    grid=d.row.between(0,shape[0]-1)&d.col.between(0,shape[1]-1)&(np.maximum(a,b)<=51.6)&(np.minimum(a,b)>=-51.6)
    d=d.loc[interior&grid].copy();d["cell"]=d.row*shape[1]+d.col
    keep=s.year.between(2019,2022)&s.month.between(5,9)&s.detectorNights.ge(5)
    s=s.loc[keep,["detId","year","month","name","detectorNights","detectionNights"]].merge(d,left_on="detId",right_on="id",validate="many_to_one")
    s["exact"]=s.name.str.fullmatch(r"[a-z]+_[a-z-]+")
    s["matched"]=s.name.isin(nm)
    # Selection by monitored menu only. Detections do not affect tie-breaking.
    units=[]
    for _,g in s.groupby(["detId","year","month"],sort=False,observed=True):
        need(g.name.is_unique,"duplicate species names")
        choice=g.groupby("detectorNights").matched.sum()
        nights=max(choice.index,key=lambda n:(choice.loc[n],n))
        m=g[g.detectorNights.eq(nights)]
        k=m[m.matched]
        if k.empty:continue
        r=m.iloc[0][["detId","siteId","row","col","cell","lat","micHt","year","month","source","countType","dataset"]].to_dict()
        # Detection outcomes not used in the selection keys.
        det=k[k.detectionNights.gt(0)].name.tolist()
        n=len(k);j=len(det)
        z=np.sort(wl.loc[k.name].to_numpy())
        span=float(np.quantile(z[-j:],.9)-np.quantile(z[:j],.9)) if j else 0.
        need(len(z)==n and j<=n and span>=-1e-12,"menu")
        r.update(n=n,nights=int(nights),k=j,exact_labels=int(m.exact.sum()),complex_labels=int((~m.exact).sum()),coverage=float(n/m.exact.sum()),possible_q90_span=span,detected_names=det)
        units.append(r)
    need(bool(units),"no units")
    t=pd.DataFrame(units).sort_values(["n","nights","detId"],ascending=[False,False,True]).drop_duplicates(["siteId","source","countType","year","month"]).reset_index(drop=True)
    need(t.coverage.between(0,1).all(),"exact coverage")
    o["before_environment"]={"raw_detector_months":len(units),"deduplicated":len(t),"sites":int(t.siteId.nunique()),"cells":int(t.cell.nunique())}
    o["status"]="ENVIRONMENT_REPLAY";save()
    check_overlap();tx,ty=edges(T,shape)
    clim,cc=climate(o,tx,ty);need(o["climate"]["sha256"]==CLIM_HASH,"climate hash")
    veg,vc=gedi(o,tx,ty)
    need({k:v["sha256"] for k,v in o["GEDI"]["metrics"].items()}==ENV_HASH,"GEDI hash")
    cell=t.cell.to_numpy(int)
    ok=(cc[cell]>=.5)&(vc[cell]>=.5)&(veg[cell,2]>0)&np.isfinite(clim[cell]).all(1)&np.isfinite(veg[cell]).all(1)
    t=t.loc[ok].reset_index(drop=True)
    cell=t.cell.to_numpy(int);t["woody"]=(veg[cell,0]>5)&(veg[cell,1]>=.3)
    o["after_environment"]={"units":len(t),"sites":int(t.siteId.nunique()),"cells":int(t.cell.nunique()),"woody_units":int(t.woody.sum())}
    o["strata"]={}
    for label,q in [("forest",t[t.woody]),("all_vegetation",t)]:
        cov=q[q.coverage.ge(.8)]
        rec={"all_units":len(q),"coverage_pass":len(cov),"units_with_complex_labels":int(q.complex_labels.gt(0).sum()),"detected_richness_histogram":{str(int(k)):int(n) for k,n in cov.k.value_counts().sort_index().items()},"monitored_richness_histogram":{str(int(k)):int(n) for k,n in cov.n.value_counts().sort_index().items()},"censuses":{}}
        for k in (5,10):
            x=cov[cov.k.ge(k)]
            y=x[x.k.lt(x.n)]
            z=y[y.possible_q90_span.gt(1e-10)]
            rec["censuses"][str(k)]={"detected_threshold":len(x),"nonempty_complement":len(y),"variable_q90":census(z)}
        o["strata"][label]=rec
    o["primary_support_pass"]=o["strata"]["forest"]["censuses"]["5"]["variable_q90"]["gate"]
    o["status"]="SUPPORT_COMPLETE" if o["primary_support_pass"] else "FOREST_SUPPORT_STOP"
    save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):o["validation"]=str(e)[:180]
        save();raise
