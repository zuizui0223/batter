"""FD25C1 exact support geometry; optional FD25C2 archive-verified FD join."""
import argparse, hashlib, io, json, pathlib, zipfile
import numpy as np
import pandas as pd
from run_fd25b import ARCHIVES, read_archive, req, close
PINS={
 "annual":(15816194824,"a5593b9822e4796120838f78cfec29523db5a1cf17bb934418fa30bbbacfa608"),
 "range":(15743585403,"2840ee598d8436baa010829bf639498928d01675d2925daf72fbeb2a0a8be60e")}
CELLS="b208dfc41070ca7b0f3c5ea005eb940099fc12d61ae466564608c8d09c0b055d"
METRICS="3a7474827b822294181fa536696e7f11302d725e9bc40888eb02b940ce314c94"
OUT=pathlib.Path("fd25c_out")
def sha(b):return hashlib.sha256(b).hexdigest()
def member(z,name):
    k=[x for x in z.namelist() if x==name or x.endswith("/"+name)]
    req(len(k)==1,"unique member "+name)
    return z.read(k[0])
def pin(root,name,member_name):
    i,h=PINS[name];b=(root/f"{i}.zip").read_bytes()
    req(sha(b)==h,"pin "+name)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,"CRC "+name)
        return member(z,member_name)
def arrays(b):
    with np.load(io.BytesIO(b),allow_pickle=False) as a:
        return {k:a[k] for k in a.files}
def geometry(v,r):
    req(int(v["epsg"])==6933 and v["transform"][1]==0 and v["transform"][3]==0,"native EPSG/rotation")
    ra=r["transform"];er=v["transform"];shape=tuple(r["shape"])
    req(len(shape)==2 and ra[0]>0 and ra[4]<0 and ra[1]==0 and ra[3]==0,"range geometry")
    if "epsg" in r:req(int(r["epsg"])==6933,"range EPSG")
    xx=er[2]+(v["col"]+.5)*er[0];yy=er[5]+(v["row"]+.5)*er[4]
    rr=np.floor((yy-ra[5])/ra[4]).astype(int);cc=np.floor((xx-ra[2])/ra[0]).astype(int)
    req(np.all((rr>=0)&(rr<shape[0])&(cc>=0)&(cc<shape[1])),"coarse bounds")
    key=rr*shape[1]+cc
    ok=np.ones(len(key),bool)
    for y in (2020,2022):
        h,s,n=v[f"mean_{y}"],v[f"se_{y}"],v[f"count_{y}"]
        ok&=np.isfinite(h)&(h>0)&(h<=80)&np.isfinite(s)&(s>=0)&np.isfinite(n)&(n>=100)
    ok&=v["mean_2020"]>=5
    native=pd.DataFrame(dict(row=v["row"],col=v["col"],region_id=v["region"],cell=key,
        valid=ok,H20=v["mean_2020"],H22=v["mean_2022"],se20=v["se_2020"],se22=v["se_2022"],count20=v["count_2020"],count22=v["count_2022"]))
    req(not native.duplicated(["row","col"]).any(),"duplicate native")
    g=native.groupby("cell").size().rename("native_total").to_frame()
    a=native.loc[ok].groupby("cell").agg(annual_eligible=("valid","size"),H20=("H20","mean"),H22=("H22","mean"))
    g=g.join(a);g["annual_eligible"]=g.annual_eligible.fillna(0).astype(int);g["annual_coverage"]=g.annual_eligible/g.native_total
    g["geometry_candidate"]=(g.annual_eligible>=5)&(g.annual_coverage>=.5)
    return native,g
def pilot_join(root,region,v,native,g):
    d,receipt=read_archive(region,root)
    cols=["row","col","cell","valid","region_id","H20","H22","se20","se22","count20","count22"]
    j=d.merge(native[cols],on=["row","col"],how="left",validate="one_to_one",suffixes=("","_native"),indicator=True)
    req((j._merge=="both").all() and j.valid.all(),"exact annual join "+region)
    req((j.region_id==list(v["regions"]).index(region)).all(),"region ID "+region)
    for c in ["H20","H22","se20","se22","count20","count22"]:close(j[c],j[c+"_native"],"annual replay "+c,2e-5)
    # Reconstruct integer sample counts; not area-weighted loss.
    j["lost"]=np.rint(j.loss*j.forest_n).astype(int)
    close(j.loss*j.forest_n,j.lost,"loss integer",1e-8)
    z=j.groupby("cell").agg(pilot_native=("row","size"),sample_forest=("forest_n","sum"),sample_lost=("lost","sum"))
    z=z.join(g,how="left",validate="one_to_one");req((z.pilot_native<=z.annual_eligible).all(),"coverage count")
    z["pilot_coverage"]=z.pilot_native/z.annual_eligible;z["loss_proxy"]=z.sample_lost/z.sample_forest
    z["region"]=region
    # Exact mapping of prior primary native pairs, including within-coarse pairs.
    aid,_=ARCHIVES[region]
    with zipfile.ZipFile(root/f"{aid}.zip") as zp:
        p=pd.read_csv(io.BytesIO(member(zp,"pairs.csv")))
    p=p[(p.case=="primary")&np.isclose(p.threshold,.02)]
    look=j.set_index("sample_index").cell
    t=look.loc[p.treated].to_numpy();c=look.loc[p.control].to_numpy()
    req(len(t)==receipt["replayed_pairs"],"primary pair count")
    q=z[z.geometry_candidate]
    def coverage(t):
        x=q[q.pilot_coverage>=t-1e-12]
        return dict(cells=len(x),native=int(x.pilot_native.sum()),high=int((x.loss_proxy>=.02).sum()),zero=int((x.loss_proxy==0).sum()),intermediate=int(((x.loss_proxy>0)&(x.loss_proxy<.02)).sum()))
    s=dict(region=region,tile=receipt["tile"],pilot_native=len(j),mapped_coarse=len(z),candidate_cells=len(q),
        candidate_native=int(q.pilot_native.sum()),coverage={str(x):coverage(x) for x in [.5,.8,1.]},
        primary_pairs=len(p),same_coarse_pairs=int((t==c).sum()),different_coarse_pairs=int((t!=c).sum()),
        unique_treated_coarse=len(set(t)),unique_control_coarse=len(set(c)),unique_either_coarse=len(set(t)|set(c)))
    return z.reset_index(),s
def exact_fd(fdzip,g,pilots):
    with zipfile.ZipFile(fdzip) as z:
        b=member(z,"results/cells_primary.csv");m=member(z,"results/metrics_primary.npz")
    req(sha(b)==CELLS and sha(m)==METRICS,"FD24 member hash mismatch")
    f=pd.read_csv(io.BytesIO(b));a=arrays(m)
    req(len(f)==1925 and f.cell.is_unique and np.array_equal(f.cell,a["cell"]),"FD24 cell IDs")
    q=g.reindex(f.cell);req(q.geometry_candidate.all() and q.annual_eligible.sum()==53793,"FD24 support")
    req(np.array_equal(q.native_total,f.native_cells) and np.array_equal(q.annual_eligible,f.paired_native),"FD24 native support replay")
    for c in ["H20","H22"]:close(q[c],f[c],"FD24 "+c,1e-9)
    sc=list(a["scenarios"]);co=list(a["conditions"]);do=list(a["domains"]);me=list(a["metrics"]);coord=list(a["coordinate"])
    req(do==["F","A","T","I3"] and co==["baseline20","A22","B22","B_eq22","C22"],"FD labels")
    X=a["G"][:,sc.index("P3_reference"),:,coord.index("absolute"),:,:]
    for i,k in enumerate(co):
        for j,d in enumerate(do):
            for l,metric in enumerate(me):
                x=f[f"{k}_{d}_{metric}"].to_numpy();y=X[:,i,j,l]
                req(np.array_equal(np.isnan(x),np.isnan(y)),"FD NaN mask")
                good=np.isfinite(y);close(x[good],y[good],"FD CSV replay",1e-10)
    fields=[f"{k}_{d}_fraction" for k in co for d in do]
    p=pilots.merge(f[["cell"]+fields],on="cell",how="inner",validate="many_to_one")
    req(p.geometry_candidate.all(),"admission")
    out=[]
    for region,z in p.groupby("region"):
        for t in [.8,1.]:
            h=z[z.pilot_coverage>=t-1e-12]
            h=h[np.isfinite(h[fields]).all(axis=1)]
            for label,sel in [("high",h.loss_proxy>=.02),("zero",h.loss_proxy==0),("all",np.ones(len(h),bool))]:
                d=h.loc[sel];v=dict(region=region,coverage=t,exposure=label,n=len(d),domains={})
                if len(d):
                    for dom in do:
                        b=float(d[f"baseline20_{dom}_fraction"].mean())
                        v["domains"][dom]={k:dict(mean=float(d[f"{k}_{dom}_fraction"].mean()),relative_change_percent=(100*(float(d[f"{k}_{dom}_fraction"].mean())-b)/b if b>1e-10 else None)) for k in co}
                out.append(v)
    p.to_csv(OUT/"exact_fd24_overlap.csv",index=False)
    return dict(status="EXACT_FD24_OVERLAP",actual_overlap_rows=len(p),actual_overlap_unique_cells=int(p.cell.nunique()),by_region={k:int(v) for k,v in p.groupby("region").size().items()},summaries=out)
def selftest():
    v={"epsg":6933,"transform":np.array([1,0,0,0,-1,4]),"row":np.array([0,0,1,1]),"col":np.array([0,1,0,1]),"region":np.zeros(4,int)}
    for y in (2020,2022):
        v[f"mean_{y}"]=np.repeat(10.,4);v[f"se_{y}"]=np.ones(4);v[f"count_{y}"]=np.repeat(100.,4)
    r={"transform":np.array([2,0,0,0,-2,4]),"shape":np.array([2,2])}
    n,g=geometry(v,r)
    req(len(g)==1 and g.iloc[0].native_total==4 and not g.iloc[0].geometry_candidate,"synthetic geometry")
    print("FD25C_SELFTEST_OK",flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("input",type=pathlib.Path,nargs="?");ap.add_argument("--fd24",type=pathlib.Path);ap.add_argument("--selftest",action="store_true");args=ap.parse_args()
    selftest()
    if args.selftest:return
    OUT.mkdir(exist_ok=True)
    b=pin(args.input,"annual","annual_native.npz")
    req(sha(b)=="fca615b895a55730671029604a1beca16fc4a5f5795da6842412522559d92b44","annual inner")
    v=arrays(b);req(len(v["row"])==167361 and sha(np.c_[v["row"],v["col"],v["region"]].astype("<i4").tobytes())=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","native grid")
    r=arrays(pin(args.input,"range","source_ranges.npz"));n,g=geometry(v,r)
    frames=[];summaries=[]
    for region in ARCHIVES:
        z,s=pilot_join(args.input,region,v,n,g);frames.append(z);summaries.append(s)
    p=pd.concat(frames,ignore_index=True);req(not p.duplicated(["region","cell"]).any(),"duplicate pilot cell")
    p.to_csv(OUT/"geometry_overlap.csv",index=False)
    result=dict(status="GEOMETRY_AUDIT_COMPLETE",native_total=len(n),annual_eligible=int(n.valid.sum()),coarse_total=len(g),
        geometry_candidates=int(g.geometry_candidate.sum()),candidate_native=int(g.loc[g.geometry_candidate,"annual_eligible"].sum()),
        regions=summaries,fd24={"status":"NOT_RUN_MISSING_EXACT_ARCHIVE","required":"bat_vertical_fd_FD24.zip"} if args.fd24 is None else exact_fd(args.fd24,g,p),
        limitations="Geometry candidate is necessary only; no observed bat FD, no timing validation.")
    (OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD25C_RESULT "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
