"""G34b: bounds with one-sided recorded positive labels; no imputed failures."""
import sys,io,json,hashlib,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="9f3bf67551962e4a02d7106b5ced827eef61a66b1e3ebd41ba1b55c005d5a3b6"
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    ns=[n for n in z.namelist() if Path(n).name=="Figure01Data.xlsx"];assert len(ns)==1
    raw=z.read(ns[0])
assert sha(raw)=="65948f2737d90309a7dcb2cab4d34d6ae893468596fbb1d55a764c01a4d91b10"
d=pd.read_excel(io.BytesIO(raw))
assert len(d)==611 and d.Bird.eq(0).sum()==609 and d.Bird.eq(1).sum()==2
assert set(d.Success.dropna().unique())=={1} and d.Success.isna().sum()==439
assert np.isfinite(d.CaptureAltitude).all() and d.AnimalNo.notna().all()
checks=0;maxerr=0.
def eq(a,b,tol=1e-10):
    global checks,maxerr
    e=abs(a-b);checks+=1;maxerr=max(maxerr,e);assert e<tol,(a,b)
d=d.assign(mark=d.Success.eq(1),high=d.CaptureAltitude.ge(100))
def row(g):
    n=len(g);s=int(g.mark.sum())
    return {"n":n,"mark":s,"unknown":n-s,"mark_fraction":s/n if n else None,"success_bounds":[s/n,1.] if n else None,"chewing_measured":int(g.ChewingTime.notna().sum()),"duration_measured":int(g.DurationInSeconds.notna().sum())}
x=d[d.Bird==0].copy()
def paired(cut):
    rows=[]
    for b,g in x.groupby("AnimalNo"):
        lo,hi=[row(g[g.high==k]) for k in [False,True]]
        if min(lo["n"],hi["n"])<cut:continue
        p,q=lo["mark_fraction"],hi["mark_fraction"]
        rows.append({"id":int(b),"low":lo,"high":hi,"mark_diff":q-p,"bounds":[q-1,1-p]})
    if not rows:return {"n":0,"rows":[]}
    dm=np.array([r["mark_diff"] for r in rows]);bb=np.array([r["bounds"] for r in rows])
    assert (bb[:,0]<=dm).all() and (dm<=bb[:,1]).all()
    return {"n":len(rows),"rows":rows,"events":sum(r["low"]["n"]+r["high"]["n"] for r in rows),"mark_diff":float(dm.mean()),"positive":int((dm>0).sum()),"bounds":bb.mean(0).tolist(),"delete_range":[float(min(np.delete(dm,i).mean() for i in range(len(dm)))),float(max(np.delete(dm,i).mean() for i in range(len(dm))))] if len(dm)>1 else None}
rank=[]
for b,g in x.groupby("AnimalNo"):
    u=g[g.mark].CaptureAltitude.to_numpy();v=g[~g.mark].CaptureAltitude.to_numpy()
    if min(len(u),len(v))<3:continue
    dd=u[:,None]-v[None,:];a=float(np.mean((dd>0)+.5*(dd==0)))
    rr=rankdata(np.r_[u,v]);eq(a,(rr[:len(u)].sum()-len(u)*(len(u)+1)/2)/(len(u)*len(v)))
    rank.append({"id":int(b),"n_mark":len(u),"n_unknown":len(v),"mark_auc":a,"mean_difference_m":float(u.mean()-v.mean())})
lo,hi=[row(x[x.high==k]) for k in [False,True]]
eq(lo["n"]+hi["n"],609);eq(lo["mark"]+hi["mark"],int(x.mark.sum()))
p,q=lo["mark_fraction"],hi["mark_fraction"]
byid=[{"id":int(b),"all":row(g),"low":row(g[~g.high]),"high":row(g[g.high])} for b,g in x.groupby("AnimalNo")]
m=x.mark.to_numpy();c=x.ChewingTime.notna().to_numpy()
source={"events":len(d),"source_ids":int(d.AnimalNo.nunique()),"bird_rows":d[d.Bird==1][["AnimalNo","CaptureAltitude","Success","DurationInSeconds","AltitudeChange","NumberOfBuzzes","ChewingTime"]].astype(object).where(pd.notna(d[d.Bird==1][["AnimalNo","CaptureAltitude","Success","DurationInSeconds","AltitudeChange","NumberOfBuzzes","ChewingTime"]]),None).to_dict("records"),
"nonbird":row(x),"nonbird_source_ids":int(x.AnimalNo.nunique()),
"mark_chewing_crosstab":{"mark_and_chewing":int((m&c).sum()),"mark_without_chewing":int((m&~c).sum()),"unknown_with_chewing":int((~m&c).sum()),"unknown_without_chewing":int((~m&~c).sum())},"by_id":byid}
eq(sum(source["mark_chewing_crosstab"].values()),609)
res={"source":source,"pooled":{"low":lo,"high":hi,"mark_diff":q-p,"success_diff_bounds":[q-1,1-p],"successful_event_high_share_bounds":[hi["mark"]/(hi["mark"]+lo["n"]),hi["n"]/(hi["n"]+lo["mark"])]},"paired":{str(k):paired(k) for k in [5,3,10]},"mark_rank":{"n":len(rank),"rows":rank,"equal_id_auc":float(np.mean([r["mark_auc"] for r in rank])) if rank else None,"above_half":sum(r["mark_auc"]>.5 for r in rank)},"audit":{"checks":checks,"max_error":maxerr}}
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
print("G34B_RESULT="+json.dumps({**res,"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x)),flush=True)
