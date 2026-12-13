"""G31b: relative microphone height distributions, classifier marks; no actual attack localization."""
from pathlib import Path
import sys,hashlib,io,json,zipfile
import numpy as np,pandas as pd
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="9b700a95a0d3c575c6a7450d60c296f400ce55c0e0edab14dce3db0952400e83"
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    n=[n for n in z.namelist() if Path(n).name=="barre.csv"];assert len(n)==1
    raw=z.read(n[0])
assert sha(raw)=="5425b39d4c36184567ec22b38a871ee27a7cf02834e021de4da82f6d0f065cdf"
assert hashlib.md5(raw).hexdigest()=="60ce63b79fd8a5b9bc4771997de97839"
d=pd.read_csv(io.BytesIO(raw),sep=None,engine="python",dtype=str)
assert len(d)==15346
for x in ["x (m)","y (m)","z (m)","-dz (m)","+dz (m)","buzz_proba","mean_buzz_proba","Imprecision"]:
    d[x]=pd.to_numeric(d[x].str.replace(",",".",regex=False),errors="coerce")
d=d.rename(columns={"Trajectory_identifier":"traj","Species_corrected":"label","id_site":"site","typeSite":"type","z (m)":"z","buzz_proba":"s"})
assert d[["site","date","traj","label","guild","type","time"]].notna().all().all()
idkeys=["site","date","label","guild","type"]
assert d.groupby("traj")[idkeys].nunique().eq(1).all().all()
assert d.groupby("site")[["date","type"]].nunique().eq(1).all().all()
d["valid"]=d.s.between(0,1)&np.isfinite(d.z)&np.isfinite(d["-dz (m)"])&np.isfinite(d["+dz (m)"])&(d["-dz (m)"]<=d.z)&(d.z<=d["+dz (m)"])
d["width"]=d["+dz (m)"]-d["-dz (m)"]
d["horizontal"]=np.hypot(d["x (m)"],d["y (m)"])
d["radius"]=np.hypot(d.horizontal,d.z)
assert np.isfinite(d[["horizontal","radius","z"]]).all().all()
audit={"source_rows":len(d),"source_trajectories":int(d.traj.nunique()),"sites":int(d.site.nunique()),"dates":int(d.date.nunique()),"labels":int(d.label.nunique()),"exact_duplicate_rows":int(d.duplicated().sum()),
"repeated_traj_time_rows":int(d.duplicated(["traj","time"]).sum()),"invalid_score_values":d.loc[~d.s.between(0,1),"s"].astype(str).value_counts().to_dict(),"invalid_z_bounds":int((~((d["-dz (m)"]<=d.z)&(d.z<=d["+dz (m)"]))).sum()),"valid_points":int(d.valid.sum()),"guilds":d.groupby("guild").agg(points=("traj","size"),trajectories=("traj","nunique"),valid=("valid","sum")).to_dict("index")}
arch=[]
for t,g in d.groupby("traj"):
    x=g.loc[g.valid,"s"];a=g.mean_buzz_proba.dropna().unique()
    if len(a)==1 and len(x):arch.append(float(abs(x.mean()-a[0])))
audit["archived_mean_score_check"]={"comparable":len(arch),"exact_1e8":sum(x<1e-8 for x in arch),"median_abs":float(np.median(arch)),"max_abs":max(arch)}
checks=0;maxerror=0.
def eq(a,b,tol=1e-9):
    global checks,maxerror
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(np.abs(a-b),initial=0));checks+=a.size;maxerror=max(maxerror,e);assert e<tol,(e,tol)
# Coordinates and threshold bands are microphone-relative.
bands=[2,5,10]
def vec(z):
    return np.column_stack([z,*[(z>=b).astype(float) for b in bands]])
def mean(x):return float(np.mean(x))
def prep(guild="MRE",typ=None,label=None,minn=3,quality=None,collapse=False,hard=False):
    D=d[d.guild==guild] if guild!="all" else d[d.guild.isin(["MRE","SRE","LRE"])]
    if typ is not None:D=D[D.type==typ]
    if label is not None:D=D[D.label==label]
    rows=[];zeros=[];excluded={"insufficient":0,"height_constant":0,"zero_score":0}
    for t,g in D.groupby("traj"):
        q=g[g.valid].copy()
        if quality=="width":q=q[q.width<=2]
        if quality=="radius":q=q[q.radius<=30]
        if hard:q["s"]=(q.s>=.5).astype(float)
        if collapse:q=q.groupby("time",as_index=False)[["z","s","horizontal","width"]].mean()
        if len(q)<minn:excluded["insufficient"]+=1;continue
        z=q.z.to_numpy();s=q.s.to_numpy();X=vec(z)
        if np.unique(z).size<2:excluded["height_constant"]+=1;continue
        meta={k:str(g[k].iloc[0]) for k in idkeys}
        a=X.mean(0)
        row={**meta,"traj":str(t),"n":len(q),"n_all":len(g),"mean_score":mean(s),"a":a.tolist(),"missing_shift":float(z.mean()-g.z.mean())}
        if s.sum()==0:
            excluded["zero_score"]+=1;zeros.append(row);continue
        b=(s@X)/s.sum();delta=b-a
        eq(delta[0],np.mean((s-s.mean())*(z-z.mean()))/s.mean())
        # Four height-band probabilities.
        U=np.r_[1-a[1],a[1:-1]-a[2:],a[-1]]
        V=np.r_[1-b[1],b[1:-1]-b[2:],b[-1]]
        eq(U.sum(),1.);eq(V.sum(),1.)
        assert np.all(U>=-1e-10) and np.all(V>=-1e-10)
        row.update(b=b.tolist(),delta=delta.tolist(),TV=float(.5*abs(U-V).sum()))
        rows.append(row)
    return rows,zeros,{"source_trajectories":int(D.traj.nunique()),"source_points":len(D),"excluded":excluded,"eligible_points":sum(r["n"] for r in rows),"eligible_zero_points":sum(r["n"] for r in zeros)}
def agg_site(rows,mode="date"):
    if not rows:return None
    v=pd.DataFrame(rows)
    cols=["delta","abs_delta","TV","positive","missing_shift","score"]
    arr=np.array(v.delta.tolist())
    v["delta"]=arr[:,0];v["abs_delta"]=abs(arr[:,0]);v["positive"]=(arr[:,0]>1e-12).astype(float);v["score"]=v.mean_score
    for j,b in enumerate(bands):v["upper_"+str(b)]=arr[:,j+1];cols.append("upper_"+str(b))
    s=v.groupby(["date","site"])[cols].mean().reset_index()
    a=s.groupby("date")[cols].mean() if mode=="date" else s[cols] if mode=="site" else v[cols]
    return {k:mean(a[k].to_numpy()) for k in cols}
def geometry(rows,zeros):
    out=[]
    for site,rr in pd.DataFrame(rows).groupby("site"):
        A=np.array(rr.a.tolist());C=np.array(rr.b.tolist());m=rr.mean_score.to_numpy();p=m/m.sum()
        a=A.mean(0);b=p@A;c=C.mean(0);e=p@C
        between=.5*(b-a+e-c);within=.5*(c-a+e-b);eq(e-a,between+within)
        zr=[r for r in zeros if r["site"]==site]
        if zr:
            za=np.array([r["a"] for r in zr]);a0=np.concatenate([A,za]).mean(0)
        else:a0=a
        eq(e-a0,(b-a0)+(e-b))
        out.append({"site":site,"date":rr.date.iloc[0],"n":len(rr),"zero":len(zr),"baseline":a.tolist(),"marked":e.tolist(),"between":between.tolist(),"within":within.tolist(),"total":(e-a).tolist(),"zero_inclusive_baseline":a0.tolist(),"ordered_between":(b-a0).tolist(),"ordered_within":(e-b).tolist()})
    def weighted(field,absolute=False):
        q=pd.DataFrame(out);arr=np.array(q[field].tolist());arr=abs(arr) if absolute else arr
        df=pd.DataFrame(arr);df["date"]=q.date
        return df.groupby("date").mean().mean().to_numpy()
    b=weighted("between");w=weighted("within");t=weighted("total");eq(b+w,t)
    ab=weighted("between",True);aw=weighted("within",True)
    share=np.divide(aw,ab+aw,out=np.zeros_like(aw),where=ab+aw>0)
    return {"site_count":len(out),"date_count":len(set(x["date"] for x in out)),"between":b.tolist(),"within":w.tolist(),"total":t.tolist(),"abs_between":ab.tolist(),"abs_within":aw.tolist(),"within_abs_share":share.tolist(),"ordered_between":weighted("ordered_between").tolist(),"ordered_within":weighted("ordered_within").tolist(),"sites":out}
def summary(rows,zeros,info):
    z={"trajectories":len(rows),"zero_score":len(zeros),**info}
    if not rows:return z
    dates=sorted(set(r["date"] for r in rows));sites=sorted(set(r["site"] for r in rows))
    z.update(dates=len(dates),sites=len(sites),labels=len(set(r["label"] for r in rows)),mean=agg_site(rows),site_equal=agg_site(rows,"site"),trajectory_equal=agg_site(rows,"trajectory"))
    z["date_values"]={k:agg_site([r for r in rows if r["date"]==k]) for k in dates}
    z["site_values"]={k:agg_site([r for r in rows if r["site"]==k]) for k in sites}
    z["positive_dates"]=sum(v["delta"]>0 for v in z["date_values"].values())
    z["positive_sites"]=sum(v["delta"]>0 for v in z["site_values"].values())
    for k,ids in [("date",dates),("site",sites)]:
        dd=[agg_site([r for r in rows if r[k]!=v]) for v in ids]
        dd=[v["delta"] for v in dd if v is not None]
        z[k+"_delete_range"]=[min(dd),max(dd)] if dd else None
    z["geometry"]=geometry(rows,zeros)
    return z
arms={}
for tag,kwargs in [("main",{}),("min5",{"minn":5}),("width2",{"quality":"width"}),("radius30",{"quality":"radius"}),("time_collapse",{"collapse":True}),("control",{"typ":"C"}),("solar",{"typ":"T"}),("hard05",{"hard":True}),("SRE",{"guild":"SRE"}),("LRE",{"guild":"LRE"}),("all",{"guild":"all"}),*[(s,{"label":s}) for s in ["Pipnat","Pippyg","Pipkuh","Pippip"]]]:
    r,z,info=prep(**kwargs);a=summary(r,z,info);arms[tag]=a
    if tag=="main":pd.DataFrame(r+z).to_csv(OUT/"primary_trajectory_ledger.csv",index=False)
# Optional centered mark prediction, same known observed trajectory support; no cold target mean prediction.
def diagnostic(split,lam=2):
    rows=[]
    D=d[(d.guild=="MRE")&d.valid].copy()
    for t,g in D.groupby("traj"):
        if len(g)<3 or g.z.nunique()<2 or g.s.sum()<=0:continue
        y=g.s.to_numpy();x=g[["horizontal","width","z"]].to_numpy(float)
        rows.append({"traj":t,"site":g.site.iloc[0],"date":g.date.iloc[0],"y":y-y.mean(),"x":x-x.mean(0)})
    groups=sorted(set(r[split] for r in rows));folds=[]
    for key in groups:
        tr=[r for r in rows if r[split]!=key];te=[r for r in rows if r[split]==key]
        # Equal trajectory, no target score in fitted parameters. Centered outcome uses target mean as diagnostic.
        x=np.concatenate([r["x"] for r in tr]);y=np.concatenate([r["y"] for r in tr]);w=np.concatenate([np.full(len(r["y"]),1/len(r["y"])) for r in tr])
        sd=np.sqrt((w[:,None]*x*x).sum(0)/w.sum());sd=np.where(sd>1e-12,sd,1)
        x=x/sd;fits={}
        for name,n in [("G",2),("GZ",3)]:
            a=x[:,:n];m=a.T@(w[:,None]*a)+lam*np.eye(n);b=a.T@(w*y);coef=np.linalg.solve(m,b);eq(m@coef,b);fits[name]=coef
        for r in te:
            a=r["x"]/sd;y=r["y"]
            loss={"P0":mean(y*y),**{k:mean((y-a[:,:len(v)]@v)**2) for k,v in fits.items()}}
            folds.append({"site":r["site"],"date":r["date"],**loss})
    q=pd.DataFrame(folds);v=q.groupby(["date","site"])[["P0","G","GZ"]].mean().groupby("date").mean();loss=v.mean().to_dict()
    gains=v.G-v.GZ
    return {"split":split,"trajectories":len(rows),"folds":len(groups),"loss":loss,"G_GZ_gain":float(gains.mean()),"date_wins":int((gains>0).sum()),"date_delete_min":float(min(np.delete(gains.to_numpy(),i).mean() for i in range(len(gains))))}
result={"source":audit,"arms":arms,"diagnostic":[diagnostic(s,l) for s in ["date","site"] for l in [2,.5,8]],"checks":checks,"max_error":maxerror}
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("G31B_SOURCE="+json.dumps({"source":audit,"checks":checks,"max_error":maxerror,"diagnostic":result["diagnostic"],"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False))
for k,v in arms.items():
    vv={**v}
    if "geometry" in vv:vv["geometry"]={j:y for j,y in vv["geometry"].items() if j!="sites"}
    if k!="main":vv.pop("site_values",None);vv.pop("date_values",None)
    print("G31B_ARM="+json.dumps({"id":k,**vv},separators=(",",":"),allow_nan=False))
