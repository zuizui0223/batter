"""G29b: same-stream resource and guild contrast; processed indices, not raw count likelihood."""
from pathlib import Path
import sys,hashlib,io,json,zipfile
import numpy as np,pandas as pd
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="c49acf4dd939403a584e2fb9da63668cd7e1bd2ffdaeda3641bd6962fefe1091"
pins={"bats_biodiv.day.guilds.csv":"e339d274de6783f1f77dd3153bcb11328e4bae36d64c8f9ffeee332164df7e89",
"bats_biodiv.day.csv":"ef93631b7a10f837c084d66c185926524363f3c4fa1c0afdb7e71c5cb04eb152",
"arthropods_flying.csv":"84aa9b3690ade0487333fb8329a75355abbd8f16f890045c38c645d649c0e2bc",
"bats.environment.xlsx":"c6cf40bfde98960958ca25523e7d3ceb652f223579b89e2bbe2904361ff99904",
"dead_wood.csv":"90f916ceeec65b9279a321f55711c0b5a9d7dc4082bce377bd79100d23ffcd80",
"bats_data_cleaning.R":"360b9c16ed90d78326e1b22410bdd82fadcfa8ae78f7b412185a7e186675de47"}
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    files={}
    for k,h in pins.items():
        ns=[n for n in z.namelist() if Path(n).name==k];assert len(ns)==1
        b=z.read(ns[0]);assert sha(b)==h,k;files[k]=b
def read(n):return pd.read_csv(io.BytesIO(files[n]),sep=None,engine="python")
b=read("bats_biodiv.day.guilds.csv");p=read("bats_biodiv.day.csv");a=read("arthropods_flying.csv")
e=pd.read_excel(io.BytesIO(files["bats.environment.xlsx"]))
dead=read("dead_wood.csv")
assert (len(b),len(p),len(a),len(e))==(738,246,32,16)
keys=["laufnummer","site","sample","date","month"]
assert not b.duplicated(keys+["guild"]).any() and not p.duplicated(keys).any()
assert b.groupby(keys).guild.nunique().eq(3).all() and set(b.guild)=={"SRE","MRE","LRE"}
assert not a.duplicated(["laufnummer","site","sample","month"]).any() and not e.laufnummer.duplicated().any()
assert b[["abundance","feeding"]].notna().all().all() and (b[["abundance","feeding"]]>=0).all().all()
assert a.abundance.notna().all() and (a.abundance>=0).all()
assert set(a.month)=={"June","July"} and set(b.month)==set(a.month)
assert set(b["sample"])=={"Pool_aquatic","Control_aquatic"}
assert len(set(b.site))==8
assert set(e.laufnummer)==set(b.laufnummer)==set(a.laufnummer)
assert a.groupby(["site","month"]).size().eq(2).all()
assert b.groupby("laufnummer")[["site","sample"]].nunique().eq(1).all().all()
siteid=b[["laufnummer","site","sample"]].drop_duplicates()
assert len(siteid)==16
assert set(map(tuple,siteid.to_numpy()))==set(map(tuple,a[["laufnummer","site","sample"]].drop_duplicates().to_numpy()))
ee=siteid.merge(e,on="laufnummer",suffixes=("","_short"),validate="one_to_one")
assert (ee["sample"].str.split("_").str[0]==ee.location).all()
assert ee[["canopy","vegetation_ruggedness"]].notna().all().all()
g=b.groupby(keys)[["abundance","feeding"]].sum().reset_index().merge(p,on=keys,suffixes=("_guild","_all"),validate="one_to_one")
assert len(g)==246
src={"guild_rows":len(b),"night_rows":len(p),"prey_rows":len(a),"streams":8,
     "pool_sum_differences":{k:{"n":int((g[k+"_guild"]!=g[k+"_all"]).sum()),"max":float(abs(g[k+"_guild"]-g[k+"_all"]).max())} for k in ["abundance","feeding"]},
     "feeding_exceeds_activity":int((b.feeding>b.abundance).sum()),"zero_activity_guild_rows":int((b.abundance==0).sum()),
     "deadwood_types":sorted(dead.type.unique().tolist()),"deadwood_missing_volume":int(dead.volume.isna().sum())}
# Only use exact named standing wood, known area and verified complete volumes.
standing=dead[dead.type.astype(str).str.lower()=="standing"]
dead_ok=bool(len(standing)>0 and standing.volume.notna().all() and ee.area_deadwood_monitoring.notna().all() and (ee.area_deadwood_monitoring>0).all() and set(standing.laufnummer)==set(ee.laufnummer))
if dead_ok:
    ee=ee.merge(standing.groupby("laufnummer").volume.sum().rename("standing_volume"),on="laufnummer",validate="one_to_one")
    ee["standing_density"]=ee.standing_volume/ee.area_deadwood_monitoring
src["deadwood_extension_admitted"]=dead_ok
checks=0;maxerr=0.
def eq(a,b,tol=1e-9):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(abs(a-b),initial=0));checks+=a.size;maxerr=max(maxerr,e);assert e<tol,(e,tol)
def build(pseudo=.5,mode="paired",minnight=2,omit=False):
    rows=[];drop=[]
    for (s,m),z in b.groupby(["site","month"]):
        if omit and "gaebel" in s.lower():continue
        z1=z[z["sample"]=="Pool_aquatic"];z0=z[z["sample"]=="Control_aquatic"]
        dates=sorted(set(z1.date)&set(z0.date))
        if mode=="paired":z1=z1[z1.date.isin(dates)];z0=z0[z0.date.isin(dates)]
        if len(dates)<minnight or min(z1.date.nunique(),z0.date.nunique())<minnight:
            drop.append([s,m]);continue
        i1=int(z1.laufnummer.iloc[0]);i0=int(z0.laufnummer.iloc[0])
        q=a[(a.site==s)&(a.month==m)].set_index("laufnummer")
        assert set(q.index)=={i0,i1}
        x1=ee.set_index("laufnummer").loc[i1];x0=ee.set_index("laufnummer").loc[i0]
        def summ(z):
            k=z.groupby("guild")[["abundance","feeding"]].mean()
            assert len(k)==3 and z.groupby("guild").date.nunique().nunique()==1
            return {**{g+"_A":float(k.loc[g,"abundance"]) for g in ["SRE","MRE","LRE"]},
                    **{g+"_F":float(k.loc[g,"feeding"]) for g in ["SRE","MRE","LRE"]},
                    "total_A":float(k.abundance.sum()),"total_F":float(k.feeding.sum())}
        L,H=summ(z0),summ(z1)
        o={k:float(np.log((H[k]+pseudo)/(L[k]+pseudo))) for k in L}
        o["mix_A"]=o["MRE_A"]-o["SRE_A"];o["rel_F"]=o["total_F"]-o["total_A"];o["mix_F"]=o["MRE_F"]-o["SRE_F"]
        eq(o["mix_A"],np.log((H["MRE_A"]+pseudo)/(H["SRE_A"]+pseudo))-np.log((L["MRE_A"]+pseudo)/(L["SRE_A"]+pseudo)))
        eq(o["rel_F"],np.log((H["total_F"]+pseudo)/(H["total_A"]+pseudo))-np.log((L["total_F"]+pseudo)/(L["total_A"]+pseudo)))
        rows.append({"site":s,"month":m,"paired_nights":len(dates),"pool_nights":z1.date.nunique(),"control_nights":z0.date.nunique(),
            "resource":float(np.log((q.loc[i1,"abundance"]+.5)/(q.loc[i0,"abundance"]+.5))),
            "canopy":float(x1.canopy-x0.canopy),"rugged":float(x1.vegetation_ruggedness-x0.vegetation_ruggedness),
            **({"deadwood":float(np.log1p(x1.standing_density)-np.log1p(x0.standing_density))} if dead_ok else {}),
            **o})
    return pd.DataFrame(rows),drop
def predict(tr,te,cols,endpoint,lam):
    # Center by month if present; no outcome or test-site data used in training transforms.
    y=tr[endpoint].to_numpy(float);x=tr[cols].to_numpy(float);t=te[cols].to_numpy(float)
    if "month" in tr:
        levels=tr.month.unique();yc=y.copy();xc=x.copy();base=np.empty(len(te));tc=t.copy()
        for m in levels:
            m1=tr.month.to_numpy()==m;m2=te.month.to_numpy()==m
            base[m2]=y[m1].mean();yc[m1]-=y[m1].mean();tc[m2]-=x[m1].mean(0);xc[m1]-=x[m1].mean(0)
        assert set(te.month)<=set(levels)
    else:
        base=np.full(len(te),y.mean());yc=y-y.mean();xc=x-x.mean(0);tc=t-x.mean(0)
    if not cols:return base
    sd=x.std(0);sd=np.where(sd>1e-10,sd,1)
    xc=xc/sd;tc=tc/sd
    M=xc.T@xc+lam*np.eye(len(cols));rhs=xc.T@yc
    beta=np.linalg.solve(M,rhs);eq(M@beta,rhs)
    return base+tc@beta
def run(d,lam,temporal=False,habitat=None):
    if temporal:
        v=[]
        for s,z in d.groupby("site"):
            if set(z.month)!={"June","July"}:continue
            x=z.set_index("month")
            cols=[k for k in d.columns if k not in ["site","month","paired_nights","pool_nights","control_nights"]]
            v.append({"site":s,**{k:float(x.loc["July",k]-x.loc["June",k]) for k in cols}})
        d=pd.DataFrame(v)
        if len(d)<6:return {"status":"support_stop","n":len(d)}
        eq(d[["canopy","rugged"]].to_numpy(),np.zeros((len(d),2)))
        models={"B":[],"R":["resource"]}
    else:
        if d.site.nunique()<6:return {"status":"support_stop","n":int(d.site.nunique())}
        h=habitat or ["canopy","rugged"]
        models={"B":[],"R":["resource"],"E":h,"ER":h+["resource"]}
    endpoints=["total_A","mix_A","rel_F","total_F","SRE_A","MRE_A","LRE_A","SRE_F","MRE_F","mix_F"]
    ledger=[]
    for site,te in d.groupby("site"):
        tr=d[d.site!=site];assert site not in set(tr.site)
        for ep in endpoints:
            row={"site":site,"endpoint":ep,"n":len(te),"scores":{}}
            for model,cols in models.items():
                y=te[ep].to_numpy(float);pred=predict(tr,te,cols,ep,lam);er=y-pred
                row["scores"][model]={"MAE":float(np.mean(abs(er))),"MSE":float(np.mean(er**2))}
            ledger.append(row)
    out={"status":"ok","n_streams":int(d.site.nunique()),"n_rows":len(d),"scores":{},"comparisons":{},"pearson":{}}
    for ep in endpoints:
        z=[v for v in ledger if v["endpoint"]==ep]
        out["scores"][ep]={m:{k:float(np.mean([r["scores"][m][k] for r in z])) for k in ["MAE","MSE"]} for m in models}
        out["comparisons"][ep]={}
        for k,m in ([("B","R")] if temporal else [("B","R"),("B","E"),("E","ER"),("R","ER")]):
            a={}
            for met in ["MAE","MSE"]:
                g=np.array([r["scores"][k][met]-r["scores"][m][met] for r in z])
                a[met]={"gain":float(g.mean()),"wins":int((g>1e-12).sum()),"delete_min":float(min(np.delete(g,i).mean() for i in range(len(g))))}
            out["comparisons"][ep][k+"_"+m]=a
        x=d.resource.to_numpy();y=d[ep].to_numpy();out["pearson"][ep]=float(np.corrcoef(x,y)[0,1]) if x.std()>0 and y.std()>0 else None
    return out
res={"source":src,"arms":{}}
for name,lam,pseudo,mode,mn,omit in [("main",2,.5,"paired",2,False),("lambda05",.5,.5,"paired",2,False),("lambda8",8,.5,"paired",2,False),("pseudo025",2,.25,"paired",2,False),("pseudo1",2,1,"paired",2,False),("all_nights",2,.5,"all",2,False),("min4",2,.5,"paired",4,False),("omit_gaebel",2,.5,"paired",2,True)]:
    d,drop=build(pseudo,mode,mn,omit)
    res["arms"][name]={"support":{"rows":len(d),"sites":int(d.site.nunique()),"paired_nights":int(d.paired_nights.sum()),"min_paired":int(d.paired_nights.min()),"max_paired":int(d.paired_nights.max()),"drop":drop},"cross":run(d,lam),"temporal":run(d,lam,True)}
    if dead_ok:res["arms"][name]["deadwood"]=run(d,lam,False,["canopy","rugged","deadwood"])
    if name=="main":
        res["primary_rows"]=d.to_dict("records")
        res["descriptive"]={k:{"mean":float(d[k].mean()),"positive":int((d[k]>0).sum()),"negative":int((d[k]<0).sum())} for k in ["resource","total_A","mix_A","rel_F","total_F","SRE_A","MRE_A","LRE_A","SRE_F","MRE_F","mix_F"]}
res["audit"]={"checks":checks,"max_error":maxerr}
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("G29B_SOURCE="+json.dumps({"source":src,"audit":res["audit"],"descriptive":res["descriptive"],"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False))
for k,v in res["arms"].items():print("G29B_ARM="+json.dumps({"id":k,**v},separators=(",",":"),allow_nan=False))
