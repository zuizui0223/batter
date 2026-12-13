"""G35e: controlled prey capture outcomes, held-bat transfer; no field exposure."""
from pathlib import Path
import sys,hashlib,io,zipfile,json
import numpy as np,pandas as pd
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
sha=lambda x:hashlib.sha256(x).hexdigest()
assert sha(SRC.read_bytes())=="d57af1e8cff46e874ee01d18da927131a68b48e51a84b58804c8ae63b9855553"
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    n=[n for n in z.namelist() if Path(n).name=="moth.xlsx"];assert len(n)==1
    raw=z.read(n[0])
assert sha(raw)=="2f99fa20780ec7be2549622f7623b37793f32abd5730e86554ccecf41ae77474"
assert hashlib.md5(raw).hexdigest()=="561bedd6f1e3cac9aa0a31f4acb00efa"
w=pd.ExcelFile(io.BytesIO(raw))
i=pd.read_excel(w,sheet_name="Bat-Intact A. luna")
a=pd.read_excel(w,sheet_name="Bat-Ablated A. luna")
l=pd.read_excel(w,sheet_name="Attack Latency")
assert (len(i),len(a),len(l))==(87,75,75)
assert i[["body capture","tail capture","body aim","tail aim"]].isin([0,1]).all().all()
assert a.capture.isin([0,1]).all()
assert (i["body aim"]+i["tail aim"]==1).all()
assert (int(i["body capture"].sum()),int(a.capture.sum()))==(30,61)
assert int(i["tail aim"].sum())==48 and int(i["body aim"].sum())==39
assert int(i.loc[i["tail aim"]==1,"body capture"].sum())==2 and int(i.loc[i["body aim"]==1,"body capture"].sum())==28
src={"intact_n":87,"ablated_n":75,"intact_success":30,"ablated_success":61,"tail_aim_n":48,"tail_aim_success":2,"body_aim_n":39,"body_aim_success":28}
checks=0;maxerr=0.
def eq(x,y,tol=1e-10):
    global checks,maxerr
    e=float(np.max(np.abs(np.asarray(x)-np.asarray(y)),initial=0));checks+=np.asarray(x).size;maxerr=max(maxerr,e);assert e<tol
def keys(d):
    assert d[["bat","date"]].notna().all().all()
    b=d.bat.astype(str)
    d=d.copy();d["bat"]=b.str.strip();d["date"]=pd.to_datetime(d.date,errors="raise").dt.strftime("%Y-%m-%d")
    return d,int((b!=d.bat).sum())
i,si=keys(i);a,sa=keys(a);l,sl=keys(l)
i["condition"]="intact";i["y"]=i["body capture"];i["aim"]=np.where(i["body aim"].eq(1),"body","tail")
a["condition"]="ablated";a["y"]=a.capture
d=pd.concat([i[["date","bat","condition","y"]],a[["date","bat","condition","y"]]],ignore_index=True)
src.update(bats=sorted(d.bat.unique().tolist()),trimmed_ids=si+sa+sl,
    intact_dates=int(i.date.nunique()),ablated_dates=int(a.date.nunique()),capture_batdates=int(d.groupby(["bat","date"]).ngroups),
    repeated_capture_group_rows=int(d.duplicated(["bat","date","condition"]).sum()))
def matched(d,condition="condition",cut=1,dates=False):
    groups=["bat","date"] if dates else ["bat"]
    z=d.groupby(groups+[condition]).size().unstack(fill_value=0)
    assert z.shape[1]==2
    good=z.index[z.min(axis=1)>=cut]
    if dates:return d.set_index(groups).loc[d.set_index(groups).index.isin(good)].reset_index()
    return d[d.bat.isin(good)].copy()
def ag_rates(g,col,dateweight=False):
    if dateweight:return g.groupby(["date",col]).y.mean().groupby(col).mean().to_dict()
    return g.groupby(col).y.mean().to_dict()
def summarize(d,col,dateweight=False):
    bats=sorted(d.bat.unique());rows=[]
    levels=sorted(d[col].unique())
    if len(levels)!=2:return {"bats":len(bats),"events":len(d)}
    low,high=levels
    for b,g in d.groupby("bat"):
        p=ag_rates(g,col,dateweight);assert len(p)==2
        rows.append({"bat":b,"n":len(g),"dates":int(g.date.nunique()),"rates":p,"counts":g.groupby(col).size().to_dict(),"diff":p[low]-p[high]})
    v=np.array([x["diff"] for x in rows])
    r={k:float(np.mean([x["rates"][k] for x in rows])) for k in levels}
    dele=[float(np.delete(v,i).mean()) for i in range(len(v)) if len(v)>1]
    return {"bats":len(bats),"events":len(d),"rows":rows,"rates":r,"contrast":low+" minus "+high,"diff":float(v.mean()),"positive":int((v>0).sum()),"delete_range":[min(dele),max(dele)] if dele else None}
def fit_score(d,col,eps=.01,dateweight=False,countweighted=False):
    bats=sorted(d.bat.unique());levels=sorted(d[col].unique())
    if len(bats)<5:return {"status":"support_stop","bats":len(bats),"events":len(d)}
    rows=[]
    for b in bats:
        tr=d[d.bat!=b];te=d[d.bat==b];assert b not in tr.bat.unique()
        probs={k:float(np.mean([ag_rates(g,col,dateweight)[k] for _,g in tr.groupby("bat")])) for k in levels}
        base=np.mean(list(probs.values()));pp={k:eps+(1-2*eps)*v for k,v in probs.items()}
        base=eps+(1-2*eps)*base
        ledger=[]
        for _,r in te.iterrows():
            v={"bat":b,"date":r.date,"condition":r[col]}
            for m,p in [("B",base),("D",pp[r[col]])]:
                v[m+"_CE"]=float(-(r.y*np.log(p)+(1-r.y)*np.log1p(-p)))
                v[m+"_Brier"]=float((r.y-p)**2)
            ledger.append(v)
        q=pd.DataFrame(ledger);cols=["B_CE","D_CE","B_Brier","D_Brier"]
        if countweighted:s=q[cols].mean()
        elif dateweight:s=q.groupby(["date","condition"])[cols].mean().groupby("date").mean().mean()
        else:s=q.groupby("condition")[cols].mean().mean()
        rows.append({"bat":b,"n":len(te),"probs":pp,"base":base,"scores":s.to_dict()})
    out={}
    for k in ["CE","Brier"]:
        v=np.array([x["scores"]["B_"+k]-x["scores"]["D_"+k] for x in rows]);p={m:float(np.mean([x["scores"][m+"_"+k] for x in rows])) for m in ["B","D"]};eq(v.mean(),p["B"]-p["D"])
        out[k]={"scores":p,"gain":float(v.mean()),"relative":float(v.mean()/p["B"]),"wins":int((v>1e-12).sum()),"delete_min":float(min(np.delete(v,i).mean() for i in range(len(v))))}
    return {"status":"ok","bats":len(bats),"events":len(d),"metrics":out,"rows":rows}
res={"source":src,"capture_arms":{},"aim":{}}
for name,cut,dates,eps,cw in [("main",1,False,.01,False),("strict3",3,False,.01,False),("strict5",5,False,.01,False),("matched_batdate",1,True,.01,False),("eps005",1,False,.005,False),("eps05",1,False,.05,False),("count_weighted",1,False,.01,True)]:
    z=matched(d,cut=cut,dates=dates)
    res["capture_arms"][name]={"summary":summarize(z,"condition",dates),"held":fit_score(z,"condition",eps,dates,cw)}
q=matched(i,"aim");common=sorted(set(q.bat)&set(matched(d).bat));q=q[q.bat.isin(common)]
res["aim"]["summary"]=summarize(q,"aim");res["aim"]["held"]=fit_score(q,"aim")
mi=[]
for b in common:
    g=q[q.bat==b];v=g.groupby("aim").y.mean();p=float(g.aim.eq("tail").mean())
    observed=float(g.y.mean());body=float(v["body"]);tail=float(v["tail"])
    eq(observed,(1-p)*body+p*tail)
    loss=p*(body-tail);eq(body-observed,loss)
    ablated=float(a[a.bat==b].y.mean())
    eq(ablated-observed,(ablated-body)+loss)
    mi.append({"bat":b,"tail_aim_fraction":p,"intact_capture":observed,"body_aim_capture":body,"tail_aim_capture":tail,"ablated_capture":ablated,"target_mixture_component":loss,"remaining_ablated_minus_body":ablated-body,"total_gap":ablated-observed})
res["aim"]["mixture"]={"bats":len(mi),"rows":mi,"mean":{k:float(np.mean([r[k] for r in mi])) for k in mi[0] if k!="bat"} if mi else None}
literal_codes={str(k):int(v) for k,v in l.moth.value_counts(dropna=False).items()}
normalized=set(l.moth.astype(str).str.strip().str.lower())
print("G35E_LATENCY_SCHEMA="+json.dumps({"literal_moth_codes":literal_codes,"normalized_codes":sorted(normalized)}),flush=True)
if normalized!={"intact","no tail"} or not l["attack latency (sec)"].notna().all() or not (l["attack latency (sec)"]>0).all():
    res["latency"]={"status":"support_stop","literal_moth_codes":literal_codes,"normalized_codes":sorted(normalized),"rows":len(l),"reason":"unexpected source treatment codes or nonpositive/missing duration; no alias guessed; capture analysis remains separate"}
else:
    assert l["attack latency (sec)"].notna().all() and (l["attack latency (sec)"]>0).all()
    l["condition"]=l.moth.astype(str).str.strip().str.lower().map({"intact":"intact","no tail":"ablated"});l["logtime"]=np.log(l["attack latency (sec)"])
    counts=d.groupby(["bat","date","condition"]).size().rename("captures")
    lc=l.groupby(["bat","date","condition"]).size().rename("latencies")
    join=pd.concat([counts,lc],axis=1).fillna(0)
    res["latency"]={"literal_moth_codes":literal_codes,"rows":len(l),"bats":int(l.bat.nunique()),"repeated_latency_group_rows":int(l.duplicated(["bat","date","condition"]).sum()),"overlapping_keys":int(((join.captures>0)&(join.latencies>0)).sum()),"overlap_singleton_keys":int(((join.captures==1)&(join.latencies==1)).sum()),"exact_trial_id":False,"arms":{}}
    for name,dates in [("bat",False),("batdate",True)]:
        z=matched(l,dates=dates);rr=[]
        for b,g in z.groupby("bat"):
            p=(g.groupby(["date","condition"]).logtime.mean().groupby("condition").mean() if dates else g.groupby("condition").logtime.mean())
            rr.append({"bat":b,"n":len(g),"intact_geomean":float(np.exp(p["intact"])),"ablated_geomean":float(np.exp(p["ablated"])),"logratio":float(p["intact"]-p["ablated"])})
        if rr:
            v=np.array([r["logratio"] for r in rr]);delv=[np.delete(v,i).mean() for i in range(len(v))] if len(v)>1 else []
            res["latency"]["arms"][name]={"bats":len(rr),"n":len(z),"rows":rr,"logratio":float(v.mean()),"ratio":float(np.exp(v.mean())),"positive":int((v>0).sum()),"delete_range":[float(min(delv)),float(max(delv))] if delv else None}
res["audit"]={"checks":checks,"max_error":maxerr}
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("G35E_RESULT="+json.dumps({**res,"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False))
