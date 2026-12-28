#!/usr/bin/env python3
"""Reconstruct exact terrain pairs, audit sampling scale and fixed stratum loss curves."""
import argparse, json, inspect
from collections import Counter
from pathlib import Path
import numpy as np
import terrain_macro as tm
import wall_to_wall as wall
import partial_response as part
import source_preflight as pre
import nyctalus_extension as nyc
HERE=Path(__file__).resolve().parent
GRID=np.arange(-200,201,dtype=float)/100
def need(x,msg):
    if not x:raise ValueError(msg)
# Reuse the pinned original extraction algorithm verbatim except collecting dt.
# Refuse a modified source that does not match exactly one of each insertion point.
def instrument(fn,is_nyc=False):
    src=inspect.getsource(fn)
    marker="xy=[];z=[];ids=[]"
    append="ids.append(iid);k+=2" if is_nyc else "ids.append(i);k+=2"
    ret="return xy,z,ids" if is_nyc else "return np.asarray(xy,float),z,np.asarray(ids)"
    if not is_nyc:
        src=src.replace("xy,z,ids=nyc.source(report)","xy,z,ids,dt=nyc.source(report)").replace("return xy,z,ids","return xy,z,ids,dt")
    need(src.count(marker)==src.count(append)==src.count(ret)==1,"pair code insertion")
    src=src.replace(marker,marker+";gaps=[]").replace(append,append.replace(";k+=2",";gaps.append(dt);k+=2"))
    src=src.replace(ret,ret+",np.asarray(gaps,float)")
    ns=dict(fn.__globals__)
    exec(compile(src,"<exact pair replay plus dt>","exec"),ns)
    return ns[fn.__name__]
def extract(s,report):
    # patch only the imported source function, not the repository files.
    nyc.source=instrument(nyc.source,True)
    return instrument(tm.read_pairs)(s,report)

def qtile(x,w):
    ix=np.argsort(x);x=x[ix];w=w[ix]
    c=np.cumsum(w)/w.sum()
    return x[np.searchsorted(c,[.05,.25,.5,.75,.95])].tolist()
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",required=True);p.add_argument("--out",type=Path,required=True);args=p.parse_args()
    s=next(x for x in json.loads((HERE/"sources.json").read_text())["sources"] if x["id"]==args.panel)
    old=next(r for r in json.loads((HERE/"terrain_macro_receipts.json").read_text())["receipts"] if r["panel"]==args.panel)
    a0=next(a for a in old["analyses"] if a["setting"]=="native_all")
    report={"panel":args.panel,"taxon":s["taxon"],"marine":bool(s.get("marine_control",False)),"status":"START","strata":[]}
    try:
        xy,zraw,ids,dt=extract(s,report)
        need(len(dt)==len(ids)==old["candidate_pairs"] and report["raw_sha256"]==old["raw_sha256"],"raw/pair replay")
        need(np.isfinite(dt).all() and ((dt>0)&(dt<=1800)).all(),"dt bounds")
        G=wall.raster_join(xy,"G",report)
        need(report["G_tiles"]==old["G_tiles"] and report["G_tile_stops"]==old["G_tile_stops"],"terrain replay")
        N08=wall.geoid(xy,"us_nga_egm08_25.tif",report)
        need(report["us_nga_egm08_25.tif"]==old["us_nga_egm08_25.tif"],"geoid replay")
        z=np.array([pre.number(v) if pre.number(v) is not None else np.nan for v in zraw])
        Z=z-N08 if "ellipsoid" in s["height"] else z
        dif=lambda z:z.reshape(-1,2)[:,1]-z.reshape(-1,2)[:,0]
        g=dif(G[:,0]);y=dif(Z)
        m=part.eligible_mask(g[:,None],y,ids,np.isfinite(G[:,0]).reshape(-1,2).all(1))
        g,y,ids,dt=g[m],y[m],ids[m],dt[m]
        need(len(ids)==a0["pairs"] and len(set(ids))==a0["individuals"],"native roster replay")
        w=part.wt(ids);err=max(abs(w@abs(y)-a0["grid"]["mae"][200]),abs(w@abs(y-g)-a0["grid"]["mae"][300]))
        need(err<1e-7,"fixed score replay")
        tb=np.searchsorted([10,60,300],dt,side="left")
        gb=np.searchsorted([5,20],abs(g),side="right")
        report.update(native_pairs=len(g),native_individuals=len(set(ids)),fixed_replay_error=float(err),
                      interval_quantiles_s=qtile(dt,w),terrain_change_quantiles_m=qtile(abs(g),w))
        for t in range(4):
            for b in range(3):
                ix=(tb==t)&(gb==b);n=int(ix.sum());ni=len(set(ids[ix]))
                row={"time_bin":t,"terrain_bin":b,"pairs":n,"individuals":ni,"weight_mass":float(w[ix].sum()),"supported":False}
                if n>=30 and ni>=3:
                    ww=part.wt(ids[ix]);x=g[ix];v=y[ix];rms=float(np.sqrt(ww@(x*x)));row["terrain_rms"]=rms
                    if rms>1:
                        row["supported"]=True
                        h=[];mae=[]
                        for beta in GRID:
                            r=abs(v-beta*x);h.append(float(ww@np.where(r<=30,r*r/2,30*(r-15))/900));mae.append(float(ww@r))
                        j=min(range(401),key=lambda j:(h[j],abs(GRID[j]),GRID[j]))
                        row.update(huber=h,mae=mae,beta=float(GRID[j]),beta_boundary=j in (0,400))
                report["strata"].append(row)
        need(sum(r["pairs"] for r in report["strata"])==len(g),"strata pair total")
        need(abs(sum(r["weight_mass"] for r in report["strata"])-1)<1e-9,"strata weight total")
        report["status"]="EVALUATED"
    except Exception as e:
        report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):report["reason"]=str(e)[:160]
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("TERRAIN_SCALE_RESULT "+json.dumps(report,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
