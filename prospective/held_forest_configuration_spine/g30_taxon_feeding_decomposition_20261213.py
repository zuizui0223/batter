"""G30: source-reconciled acoustic label accounting, not individual behavior."""
from pathlib import Path
import sys,io,json,hashlib,zipfile
import requests
import numpy as np,pandas as pd
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="c49acf4dd939403a584e2fb9da63668cd7e1bd2ffdaeda3641bd6962fefe1091"
pins={"bats_biodiv.day.guilds.csv":"e339d274de6783f1f77dd3153bcb11328e4bae36d64c8f9ffeee332164df7e89",
"bats_biodiv.day.csv":"ef93631b7a10f837c084d66c185926524363f3c4fa1c0afdb7e71c5cb04eb152",
"arthropods_flying.csv":"84aa9b3690ade0487333fb8329a75355abbd8f16f890045c38c645d649c0e2bc",
"gewichtungsfaktor.csv":"080dcf3a4940c4c79d0416ab292ce6580a2f0b211306a6a655786db963755d08",
"bat_guilds.CSV":"fbc86f9a6e8c306ea250c0c88a50bd1ea461bea1ba762a8df733b71b5dc56ecf",
"bats_data_cleaning.R":"360b9c16ed90d78326e1b22410bdd82fadcfa8ae78f7b412185a7e186675de47"}
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None;files={}
    for name,h in pins.items():
        ns=[n for n in z.namelist() if Path(n).name==name];assert len(ns)==1
        b=z.read(ns[0]);assert sha(b)==h,name;files[name]=b
def read(n):return pd.read_csv(io.BytesIO(files[n]),sep=None,engine="python",encoding="utf-8-sig")
g=read("bats_biodiv.day.guilds.csv")
p=read("bats_biodiv.day.csv")
a=read("arthropods_flying.csv")
w=read("gewichtungsfaktor.csv");w.columns=[c.lstrip("\ufeff") for c in w.columns]
m=read("bat_guilds.CSV").fillna("")
assert len(g)==738 and len(p)==246 and len(a)==32 and len(w)==253
assert not g.duplicated(["laufnummer","date","guild"]).any()
assert not w.duplicated(["Project","treatment","date"]).any()
assert not m.SP.duplicated().any()
assert (w.gew>0).all()
w["date"]=pd.to_datetime(w.date,format="%d.%m.%Y").dt.strftime("%Y-%m-%d")
uri="https://www.envidat.ch/dataset/a7d16ee7-974d-42e4-a16c-36351a0ee09c/resource/bab1affd-1f46-41bd-b405-364af91da886/download/data_bats.xlsx"
with requests.get(uri,timeout=(10,90),stream=True) as resp:
    resp.raise_for_status();buf=bytearray()
    for chunk in resp.iter_content(65536):
        buf.extend(chunk)
        if len(buf)>8000000:raise ValueError("byte cap")
raw=bytes(buf);assert len(raw)==7453297
with zipfile.ZipFile(io.BytesIO(raw)) as z:assert z.testzip() is None
(OUT/"data_bats.xlsx").write_bytes(raw)
xls=pd.ExcelFile(io.BytesIO(raw));d=pd.read_excel(xls,sheet_name=0,keep_default_na=False)
audit={"source_bytes":len(raw),"source_sha256":sha(raw),"sheets":xls.sheet_names,"rows":len(d),"columns":d.columns.tolist(),
"catalogue_checksum":None}
def emit(x):
    print("G30_AUDIT="+json.dumps(x,default=str,separators=(",",":")),flush=True)
    (OUT/"audit.json").write_text(json.dumps(x,default=str,indent=2)+"\n")
emit(audit)
req=["Categories","Timestamp","Project","treatment","Laufnummer","slot","Verification.1"]
assert set(req)<=set(d.columns)
d=d[req].copy()
d["time"]=pd.to_datetime(d.Timestamp,errors="raise")
assert d.time.notna().all() and d.time.dt.year.eq(2022).all()
d["date"]=( (d.time+pd.Timedelta(hours=12)).dt.floor("D")-pd.Timedelta(days=1)).dt.strftime("%Y-%m-%d")
d["bin"]=(d.time+pd.Timedelta(seconds=150)).dt.floor("5min")
d["label"]=d["Verification.1"].astype(str)
d["guild"]=d.label.map(m.set_index("SP").EndGuilde)
d["feed"]=d.Categories.eq("Feeding Buzz")
audit.update(categories=d.Categories.value_counts().to_dict(),raw_label_n=int(d.label.nunique()),raw_guild_counts=d.guild.fillna("UNMAPPED").value_counts().to_dict())
D=d[d.guild.isin(["SRE","MRE","LRE"])].copy()
D["laufnummer"]=D.Laufnummer.astype(int)
keys=["laufnummer","Project","treatment","date","slot","label","guild"]
u=D.groupby(keys+["bin"],dropna=False).feed.max().reset_index()
night=u.groupby(keys,dropna=False).agg(A=("feed","size"),F=("feed","sum")).reset_index()
assert (night.F<=night.A).all()
night=night.merge(w[["Project","treatment","date","gew"]],on=["Project","treatment","date"],how="left",validate="many_to_one")
valid=g[["laufnummer","date","site","sample","month"]].drop_duplicates()
assert len(valid)==246 and not valid.duplicated(["laufnummer","date"]).any()
before=night.copy()
night=night.merge(valid,on=["laufnummer","date"],how="inner",validate="many_to_one")
audit.update(classified_raw_rows=len(D),classified_bins=int(night.A.sum()),classified_feeding_bins=int(night.F.sum()),outside_processed_label_nights=len(before)-len(night),missing_weights_admitted=int(night.gew.isna().sum()),label_n=int(night.label.nunique()),
night_keys=int(night[["laufnummer","date"]].drop_duplicates().shape[0]))
assert not night.gew.isna().any()
assert (night["sample"].map({"Pool_aquatic":"pool","Control_aquatic":"ctrl"})==night.treatment).all()
assert (night.slot.map({"t1":"June","t2":"June","t3":"July","t4":"July"})==night.month).all()
night["Aw"]=night.A*night.gew;night["Fw"]=night.F*night.gew
# Reproduce author aggregation: sum within guild then multiply and round; absent guild on valid night zero.
k=["laufnummer","date","guild"]
v=night.groupby(k)[["Aw","Fw"]].sum().reset_index()
v[["Aw","Fw"]]=np.rint(v[["Aw","Fw"]])
replay=g.merge(v,on=k,how="left",validate="one_to_one")
replay[["Aw","Fw"]]=replay[["Aw","Fw"]].fillna(0)
replay["da"]=replay.Aw-replay.abundance;replay["df"]=replay.Fw-replay.feeding
audit["replay"]={"rows":len(replay),"activity_exact":int((replay.da==0).sum()),"feeding_exact":int((replay.df==0).sum()),
"max_activity_error":float(abs(replay.da).max()),"max_feeding_error":float(abs(replay.df).max()),
"nights_with_raw":int(night[["laufnummer","date"]].drop_duplicates().shape[0])}
replay.to_csv(OUT/"replay.csv",index=False)
emit(audit)
assert (replay.da==0).all() and (replay.df==0).all(),"processed guild reconciliation failed"
assert night[["laufnummer","date"]].drop_duplicates().shape[0]==246
night.to_csv(OUT/"classified_label_nights.csv",index=False)
# The primary denominator is actual paired nights; no inference of absent surveys.
exact=set("Barbastella barbastellus|Eptesicus nilssonii|Eptesicus serotinus|Hypsugo savii|Miniopterus schreibersii|Myotis alcathoe|Myotis bechsteinii|Myotis blythii|Myotis brandtii|Myotis capaccinii|Myotis crypticus|Myotis daubentonii|Myotis emarginatus|Myotis myotis|Myotis mystacinus|Myotis nattereri|Nyctalus lasiopterus|Nyctalus leisleri|Nyctalus noctula|Pipistrellus kuhlii|Pipistrellus nathusii|Pipistrellus pipistrellus|Pipistrellus pygmaeus|Plecotus auritus|Plecotus austriacus|Plecotus macrobullaris|Rhinolophus ferrumequinum|Rhinolophus hipposideros|Tadarida teniotis|Vespertilio murinus".split("|"))
checks=0;maxerr=0.
def eq(a,b,tol=1e-9):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(abs(a-b),initial=0));checks+=a.size;maxerr=max(maxerr,e);assert e<tol,(e,tol)
def state(z,dates,kind,weighted):
    zz=z[z.date.isin(dates)].copy()
    if kind=="exact":zz=zz[zz.label.isin(exact)]
    if kind=="guild":zz["label"]=zz.guild
    q=zz.groupby("label")[["A","F","Aw","Fw"]].sum()
    q=q[q.A>0]
    return {"rawA":q.A.to_dict(),"A":(q.Aw if weighted else q.A).to_dict(),
            "F":(q.Fw if weighted else q.F).to_dict(),"n":len(dates)}
def subset(v,roster):
    A=np.array([v["A"][x] for x in roster]);F=np.array([v["F"][x] for x in roster])
    assert (A>0).all() and (F<=A+1e-9).all()
    w=A/A.sum();r=F/A
    return w,r,float(F.sum()/A.sum())
def full(v):
    A=sum(v["A"].values());F=sum(v["F"].values())
    if A<=0:return None
    return F/A,A/v["n"],F/v["n"]
def decomp(v0,v1,roster):
    p0,r0,c0=subset(v0,roster);p1,r1,c1=subset(v1,roster)
    C=float((p1-p0)@((r1+r0)/2));B=float(((p1+p0)/2)@(r1-r0))
    R0,A0,F0=full(v0);R1,A1,F1=full(v1)
    E=(R1-c1)-(R0-c0);eq(c1-c0,C+B);eq(R1-R0,C+B+E)
    z={"C":C,"B":B,"E":E,"full":R1-R0,"common":c1-c0}
    if R0>0 and R1>0:
        diff=R1-R0;fac=(np.log(R1)-np.log(R0))/diff if abs(diff)>1e-12 else 1/R0
        Q=float(np.log((F1+.5)/(A1+.5))-np.log((F0+.5)/(A0+.5)))
        log={"C":C*fac,"B":B*fac,"E":E*fac,"P":Q-(np.log(R1)-np.log(R0)),"full":Q}
        eq(log["full"],sum(log[k] for k in ["C","B","E","P"]))
        z["log"]=log
    return z
def build(kind,weighted,cut,month_roster=False,omit=False):
    rows=[];stops=[]
    for s,h in valid.groupby("site"):
        if omit and "gaebel" in s.lower():continue
        states={};ds={};x={};rounded={}
        for mo in ["June","July"]:
            z=h[h.month==mo];pool=z[z["sample"]=="Pool_aquatic"];ctrl=z[z["sample"]=="Control_aquatic"]
            dates=sorted(set(pool.date)&set(ctrl.date));assert 6<=len(dates)<=8
            ds[mo]=len(dates)
            for tag,ss in [("P",pool),("C",ctrl)]:
                pid=int(ss.laufnummer.iloc[0])
                states[mo,tag]=state(night[night.laufnummer==pid],dates,kind,weighted)
                gg=g[(g.laufnummer==pid)&g.date.isin(dates)]
                assert len(gg)==3*len(dates)
                rounded[mo,tag]=float(np.log((gg.feeding.sum()/len(dates)+.5)/(gg.abundance.sum()/len(dates)+.5)))
            aa=a[(a.site==s)&(a.month==mo)].set_index("sample").abundance
            x[mo]=float(np.log((aa["Pool_aquatic"]+.5)/(aa["Control_aquatic"]+.5)))
        def roster(conditions):
            return sorted(set.intersection(*[set(k for k,a0 in states[t]["rawA"].items() if a0>=cut) for t in conditions]))
        common=roster(list(states));z={};cov=[]
        for mo in ["June","July"]:
            r=roster([(mo,"P"),(mo,"C")]) if month_roster else common
            if len(r)<3:break
            v0=states[mo,"C"];v1=states[mo,"P"]
            for v in [v0,v1]:
                cov.append({"A":sum(v["A"][k] for k in r)/sum(v["A"].values()),"F":sum(v["F"][k] for k in r)/sum(v["F"].values()) if sum(v["F"].values())>0 else None})
            z[mo]=decomp(v0,v1,r);z[mo]["roster"]=r
        if len(z)!=2:
            stops.append({"site":s,"common_labels":len(common)});continue
        v={k:z["July"][k]-z["June"][k] for k in ["C","B","E","full","common"]}
        eq(v["full"],v["C"]+v["B"]+v["E"])
        lg=None
        if all("log" in z[mo] for mo in z):
            lg={k:z["July"]["log"][k]-z["June"]["log"][k] for k in ["C","B","E","P","full"]}
            eq(lg["full"],sum(lg[k] for k in ["C","B","E","P"]))
        yy=rounded["July","P"]-rounded["July","C"]-rounded["June","P"]+rounded["June","C"]
        rows.append({"site":s,"resource":x["July"]-x["June"],"rounded_log":yy,"n_common":len(common),"paired_nights":sum(ds.values()),
            "coverage":cov,"months":z,"raw":v,"log":lg})
    return rows,stops
def scores(x,y,lam):
    rows=[]
    for i in range(len(x)):
        keep=np.arange(len(x))!=i;u=x[keep];v=y[keep];sd=u.std()
        if sd<1e-12:pred=v.mean()
        else:
            t=(u-u.mean())/sd
            beta=t@(v-v.mean())/(t@t+lam)
            pred=v.mean()+beta*(x[i]-u.mean())/sd
        rows.append([abs(y[i]-v.mean()),abs(y[i]-pred)])
    er=np.array(rows);g=er[:,0]-er[:,1];m=er.mean(0);sq=(er**2).mean(0)
    return {"base_MAE":float(m[0]),"resource_MAE":float(m[1]),"gain":float(g.mean()),"relative":float(g.mean()/m[0]) if m[0]>0 else None,"wins":int((g>1e-12).sum()),
        "delete_min":float(min(np.delete(g,i).mean() for i in range(len(g)))),"base_MSE":float(sq[0]),"resource_MSE":float(sq[1]),
        "r":float(np.corrcoef(x,y)[0,1]) if x.std()>0 and y.std()>0 else None}
def summary(rows,lam):
    out={"streams":len(rows),"paired_nights":sum(r["paired_nights"] for r in rows),"common_label_range":[min(r["n_common"] for r in rows),max(r["n_common"] for r in rows)] if rows else None}
    if len(rows)<6:return out
    out["coverage"]={k:float(np.mean([v[k] for r in rows for v in r["coverage"] if v[k] is not None])) for k in ["A","F"]}
    x=np.array([r["resource"] for r in rows]);out["rounded_log"]=scores(x,np.array([r["rounded_log"] for r in rows]),lam)
    for mode,keys in [("raw",["C","B","E"]),("log",["C","B","E","P"])]:
        rs=[r for r in rows if r[mode] is not None]
        if len(rs)<6:continue
        xx=np.array([r["resource"] for r in rs]);Y=np.array([[r[mode][k] for k in keys+["full"]] for r in rs]);eq(Y[:,:-1].sum(1),Y[:,-1])
        cv=(xx-xx.mean())@(Y-Y.mean(0))/len(rs);eq(cv[:-1].sum(),cv[-1])
        ab=abs(Y[:,:-1]).mean(0)
        out[mode]={"n":len(rs),"abs_component":dict(zip(keys,ab.tolist())),"abs_shares":dict(zip(keys,(ab/ab.sum()).tolist())) if ab.sum()>0 else None,
        "covariance":dict(zip(keys+["full"],cv.tolist())),"cov_shares":dict(zip(keys,(cv[:-1]/cv[-1]).tolist())) if abs(cv[-1])>1e-12 else None,
        "scores":{k:scores(xx,Y[:,i],lam) for i,k in enumerate(keys+["full"])}}
    return out
result={"audit":audit,"arms":{}}
for tag,kind,weight,cut,monthly,omit,lam in [("main","label",True,1,False,False,2),("lambda05","label",True,1,False,False,.5),("lambda8","label",True,1,False,False,8),("raw_bins","label",False,1,False,False,2),("min5","label",True,5,False,False,2),("exact","exact",True,1,False,False,2),("month_roster","label",True,1,True,False,2),("guild","guild",True,1,False,False,2),("omit_gaebel","label",True,1,False,True,2)]:
    rows,stop=build(kind,weight,cut,monthly,omit)
    result["arms"][tag]={"summary":summary(rows,lam),"stops":stop,"rows":rows}
    if tag=="main":
        assert len(rows)==8 and sum(r["paired_nights"] for r in rows)==118
        eq(result["arms"][tag]["summary"]["rounded_log"]["base_MAE"],.8829685617198575)
        eq(result["arms"][tag]["summary"]["rounded_log"]["resource_MAE"],.5792172114283864)
result["checks"]=checks;result["max_error"]=maxerr
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("G30_SOURCE="+json.dumps({"audit":audit,"checks":checks,"max_error":maxerr,"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False),flush=True)
for k,v in result["arms"].items():
    print("G30_ARM="+json.dumps({"id":k,"summary":v["summary"],"stops":v["stops"]},separators=(",",":"),allow_nan=False),flush=True)
