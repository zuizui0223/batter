"""FD25B: frozen temporal diagnostic on exact completed FD25A archives."""
import hashlib, io, json, pathlib, zipfile, sys
import numpy as np
import pandas as pd

ARCHIVES = {
    "Africa": (15825590059, "40850c8df241a0c25325089dc8048fab7acdfd2756f6fca2edb6cebd761445ba"),
    "South_America": (15823912844, "aeb7b696f80c528f547c3c2275d02b8696458192f9e1ce813731ef7fdb464602"),
    "East_Asia": (15824447525, "8a785014290c7e1b233e956057d716ec425ef29bca43bb75613f65bafbfc7fa3"),
}
OUT = pathlib.Path("fd25b_out")

def req(ok, msg):
    if not ok:
        raise ValueError(msg)

def close(a,b,msg,tol=2e-5):
    req(np.allclose(a,b,rtol=0,atol=tol,equal_nan=False),msg)

def read_archive(region, root):
    aid,digest=ARCHIVES[region]
    raw=(root/f"{aid}.zip").read_bytes()
    req(hashlib.sha256(raw).hexdigest()==digest,"archive digest "+region)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,"ZIP CRC "+region)
        def read(name):
            keys=[x for x in z.namelist() if x.rsplit("/",1)[-1]==name]
            req(len(keys)==1,"unique member "+name)
            return z.read(keys[0])
        d=pd.read_csv(io.BytesIO(read("native_primary.csv")))
        p=pd.read_csv(io.BytesIO(read("pairs.csv")))
        s=pd.read_csv(io.BytesIO(read("summary.csv")))
        receipt=json.loads(read("receipt.json"))
        with np.load(io.BytesIO(read("samples.npz")),allow_pickle=False) as a:
            i=d.sample_index.to_numpy(dtype=int)
            req(len(i)==len(set(i)) and np.all((i>=0)&(i<len(a["row"]))),"sample index")
            req(np.array_equal(d.row,a["row"][i]) and np.array_equal(d.col,a["col"][i]),"native keys")
            y=a["lossyear"][i]; land=a["datamask"][i]==1
            t=a["treecover2000"][i]
            req(y.shape==(len(d),576) and land.shape==y.shape and t.shape==y.shape,"lattice shape")
            bf=land&(t>=30)&((y==0)|(y>=21))
            n=bf.sum(1)
            req(np.all(n>0),"forest support")
            close(d.land,land.mean(1),"land",1e-10)
            close(d.forest,n/576,"forest",1e-10)
            close(d.forest_n,n,"forest n",0)
            close(d.loss21,(bf&(y==21)).sum(1)/n,"loss21",1e-10)
            close(d.loss22,(bf&(y==22)).sum(1)/n,"loss22",1e-10)
    req(receipt["status"]=="PILOT_COMPLETE" and receipt["region"]==region,"receipt")
    req(not d.duplicated(["row","col"]).any(),"duplicate keys")
    req((d.land>=.8).all() and (d.forest>=.25).all(),"eligibility")
    close(d.loss,d.loss21+d.loss22,"loss sum",1e-10)
    req((d.block==d.row.floordiv(5).astype(str)+":"+d.col.floordiv(5).astype(str)).all(),"block IDs")
    close(d.delta,d.H22-d.H20,"delta")
    # Replay all archived primary 2% pair outcomes from native rows.
    a=p[(p.case=="primary")&np.isclose(p.threshold,.02)].copy()
    by=d.set_index("sample_index",verify_integrity=True)
    t=by.loc[a.treated.to_numpy()]; c=by.loc[a.control.to_numpy()]
    req(a.treated.is_unique and a.control.is_unique,"original match reuse")
    req((t.loss>=.02).all() and (c.loss==0).all(),"original exposure")
    req(np.array_equal(t.block,c.block) and np.array_equal(t.block,a.block),"original blocks")
    req(np.array_equal(t.row,a.row_t) and np.array_equal(c.row,a.row_c) and np.array_equal(t.col,a.col_t) and np.array_equal(c.col,a.col_c),"original pair keys")
    close(a.effect,t.delta.to_numpy()-c.delta.to_numpy(),"original effects")
    z=s[(s.case=="primary")&np.isclose(s.threshold,.02)]
    req(len(z)==1 and int(z.iloc[0].matched_n)==len(a),"original count")
    close(z.iloc[0].pair_effect,a.effect.mean(),"original pair mean")
    close(z.iloc[0].block_effect,a.groupby("block").effect.mean().mean(),"original block mean")
    return d,{"artifact":aid,"sha256":digest,"replayed_pairs":len(a),"tile":receipt["tile"],"eligible_20_22":len(d)}

def match(d, threshold):
    treat=d[(d.loss22>=threshold)&(d.loss21==0)].sort_values(["row","col"])
    ctrl=d[d.loss==0].sort_values(["row","col"])
    rows=[]
    for block,tt in treat.groupby("block",sort=True):
        cc=ctrl[ctrl.block==block].copy()
        for _,r in tt.iterrows():
            if cc.empty: break
            a=(cc.H20-r.H20).abs(); b=(cc.forest-r.forest).abs()
            ok=(a<=3)&(b<=.15)
            if not ok.any(): continue
            j=((a[ok]/3)**2+(b[ok]/.15)**2).idxmin()
            v=cc.loc[j];cc=cc.drop(j)
            early=(r.H21-r.H20)-(v.H21-v.H20)
            late=(r.H22-r.H21)-(v.H22-v.H21)
            rows.append(dict(block=block,treated=int(r.sample_index),control=int(v.sample_index),
                row_t=int(r.row),col_t=int(r.col),row_c=int(v.row),col_c=int(v.col),
                early=early,late=late,timing=late-early,total=early+late,
                H20diff=r.H20-v.H20,forestdiff=r.forest-v.forest,loss22=r.loss22,
                count20diff=r.count20-v.count20,count21diff=r.count21-v.count21,count22diff=r.count22-v.count22))
    p=pd.DataFrame(rows)
    out=dict(threshold=threshold,n_eligible=len(d),n_high=len(treat),n_zero=len(ctrl),matched_n=len(p))
    if p.empty: return out,p
    req(p.treated.is_unique and p.control.is_unique,"reused matches")
    req((p.H20diff.abs()<=3+1e-10).all() and (p.forestdiff.abs()<=.15+1e-10).all(),"calipers")
    cols=["early","late","timing","total"]
    blocks=p.groupby("block",sort=True)[cols].mean().to_numpy()
    n=len(blocks)
    out.update(n_blocks=n,pair_mean={k:float(v) for k,v in p[cols].mean().items()},
        block_mean=dict(zip(cols,blocks.mean(0).tolist())),
        balance={k:float(v) for k,v in p[["H20diff","forestdiff","count20diff","count21diff","count22diff"]].mean().items()})
    if n>=5:
        rng=np.random.default_rng(20261204)
        boot=blocks[rng.integers(n,size=(999,n))].mean(1)
        out["block_bootstrap_95"]=dict(zip(cols,np.quantile(boot,[.025,.975],axis=0).T.tolist()))
    return out,p

def selftest():
    rows=[]
    for k in range(6):
        for j in range(2):
            rows.append(dict(row=5*k,col=j,block=f"{k}:0",sample_index=2*k+j,
                H20=20,H21=20,H22=18 if j==0 else 20,forest=.5,
                loss=.03 if j==0 else 0,loss21=0,loss22=.03 if j==0 else 0,
                count20=100,count21=100,count22=100))
    d=pd.DataFrame(rows)
    s,p=match(d,.02)
    req(s["matched_n"]==6 and s["n_blocks"]==6,"synthetic count")
    close(s["block_mean"]["early"],0,"synthetic early",0)
    close(s["block_mean"]["timing"],-2,"synthetic timing",0)
    close(s["block_bootstrap_95"]["timing"],[-2,-2],"synthetic interval",0)
    s,_=match(d,.05);req(s["matched_n"]==0,"synthetic threshold")
    print("FD25B_SELFTEST_OK")

def main():
    selftest()
    if "--selftest" in sys.argv: return
    root=pathlib.Path(sys.argv[1]);OUT.mkdir(exist_ok=True)
    results=[];pairs=[];receipts=[]
    for region in ARCHIVES:
        d,r=read_archive(region,root)
        ok=d.H21.between(0,80,inclusive="right")&np.isfinite(d.H21)&np.isfinite(d.se21)&(d.se21>=0)&np.isfinite(d.count21)&(d.count21>=100)
        d=d.loc[ok].copy()
        r.update(region=region,eligible_three_year=len(d));receipts.append(r)
        for thr in [.02,.01,.05]:
            s,p=match(d,thr);s.update(region=region,tile=r["tile"]);results.append(s)
            if len(p): p["region"]=region;p["threshold"]=thr;pairs.append(p)
    primary=[r for r in results if r["threshold"]==.02]
    direction=all(r.get("block_mean",{}).get("timing",float("inf"))<0 and r.get("block_mean",{}).get("late",float("inf"))<0 for r in primary)
    strong=direction and all(r.get("block_bootstrap_95",{}).get("timing",[0,0])[1]<0 for r in primary)
    out=dict(status="COMPLETE",receipts=receipts,results=results,direction_all_regions=direction,strong_timing_gate=strong,
        interpretation="Timing diagnostic only; annual acquisition and exact loss dates unknown; no observed bat FD.")
    (OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    if pairs: pd.concat(pairs,ignore_index=True).to_csv(OUT/"pairs.csv",index=False)
    print("FD25B_RESULT "+json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__": main()
