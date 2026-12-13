"""G34: individual-blocked association with recorded success, no flight-exposure denominator."""
import sys,io,json,hashlib,zipfile,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata
SRC,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="9f3bf67551962e4a02d7106b5ced827eef61a66b1e3ebd41ba1b55c005d5a3b6"
pins={"Figure01Data.xlsx":"65948f2737d90309a7dcb2cab4d34d6ae893468596fbb1d55a764c01a4d91b10",
      "Figure03Data.xlsx":"4c4400bfe6e640371e9e889d01de41bb347401ab2c241d0b72571d976032288f",
      "Figure01.m":"bdd28786701e0a362f29805108b6d9fe2a47906165d47d6d29cb982fbb469f12",
      "A_Load_and_extractData.m":"86101b6b28885dac1f9e8998a916bbb7d7ad4ae047ad7c360f5552839f255146"}
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None;files={}
    for k,h in pins.items():
        ns=[n for n in z.namelist() if Path(n).name==k];assert len(ns)==1,(k,ns)
        b=z.read(ns[0]);assert sha(b)==h,k;files[k]=b
    manifest=json.loads(z.read(next(n for n in z.namelist() if Path(n).name=="receipt.json")))
    all_records=[r for r in manifest["files"] if r.get("dataset")=="9gnxdgxm95.4" and not r.get("stop")]
    file_checks=0
    filemap={(m["path"],m["name"]):m["id"] for m in manifest["datasets"]["9gnxdgxm95.4"]["manifest"]}
    for r in all_records:
        fid=filemap[(r["path"],r["name"])]
        name=f'{r["dataset"]}/{fid}/{r["name"]}'
        assert name in z.namelist(),r["name"]
        assert sha(z.read(name))==r["sha256"]==r["expected"]
        file_checks+=1
d=pd.read_excel(io.BytesIO(files["Figure01Data.xlsx"]))
d3=pd.read_excel(io.BytesIO(files["Figure03Data.xlsx"]))
fig=files["Figure01.m"].decode("utf8",errors="replace")
extract=files["A_Load_and_extractData.m"].decode("utf8",errors="replace")
def codes(s):
    return [{"value":str(k),"n":int(v)} for k,v in s.value_counts(dropna=False).items()]
source={"rows":len(d),"columns":list(d),"fig03_rows":len(d3),"fig03_columns":list(d3),
"file_checks":file_checks,"nulls":d.isna().sum().to_dict(),"duplicate_full_rows":int(d.duplicated().sum()),
"codes":{k:codes(d[k]) for k in ["Success","Bird","AnimalNo"]},
"ranges":{k:[float(d[k].min()),float(d[k].max())] for k in ["CaptureAltitude","TimeInSeconds","DurationInSeconds","ChewingTime","AltitudeChange"]},
"figure_code_lines":[l for l in fig.splitlines() if re.search(r"Success|Bird|Altitude|DurationInSeconds",l)],
"extraction_code_lines":[l for l in extract.splitlines() if re.search(r"strategy|bird_success|bird_failed|captureIndex",l)],
"fig03_id_counts":{k:int(d3[k].nunique()) for k in ["batId","tagDeployment","captureIndex"]},
"animal_timelines":[{"id":str(k),"n":len(g),"unique_times":int(g.TimeInSeconds.nunique()),"strict_monotone":bool((g.TimeInSeconds.diff().dropna()>0).all())} for k,g in d.groupby("AnimalNo")]}
print("G34_SCHEMA="+json.dumps(source,separators=(",",":"),default=str),flush=True)
(OUT/"schema.json").write_text(json.dumps(source,indent=2,default=str)+"\n")
assert len(d)==611 and len(d3)==372
assert d.Bird.notna().all() and set(d.Bird.unique())=={0,1} and int(d.Bird.sum())==2
assert set(d.Success.dropna().unique())=={0,1}
assert d.AnimalNo.notna().all()
assert "Altitude at prey detection" in fig
assert "DurationInSeconds" in fig
d0=d[(d.Bird==0)&d.Success.isin([0,1])&np.isfinite(d.CaptureAltitude)].copy()
assert len(d0)>0
d0=d0.rename(columns={"CaptureAltitude":"z","Success":"y","AnimalNo":"bat","DurationInSeconds":"duration"})
d0["bat"]=d0.bat.astype(str);d0["y"]=d0.y.astype(int)
checks=0;maxerr=0.
def eq(a,b,tol=1e-8):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(np.abs(a-b),initial=0));checks+=a.size;maxerr=max(maxerr,e);assert np.isfinite(e) and e<tol,(e,tol)
def auc(g):
    y=g.y.to_numpy();z=g.z.to_numpy();n=int(y.sum());m=len(y)-n
    if n*m==0:return None
    a=(rankdata(z,method="average")[y==1].sum()-n*(n+1)/2)/(n*m)
    v=z[y==1,None]-z[y==0][None,:];eq(a,np.mean((v>0)+.5*(v==0)))
    return float(a)
def agg(rows,keys):
    if not rows:return None
    r={k:float(np.mean([v[k] for v in rows])) for k in keys}
    r["n"]=len(rows)
    for k in keys:
        x=np.array([v[k] for v in rows]);dele=[np.delete(x,i).mean() for i in range(len(x))] if len(x)>1 else []
        r[k+"_delete"]=[float(min(dele)),float(max(dele))] if dele else None
        r[k+"_positive"]=int((x>(.5 if k=="auc" else 0)).sum())
    return r
def rankings(d,cut):
    r=[]
    for b,g in d.groupby("bat"):
        a=g[g.y==1];c=g[g.y==0]
        if min(len(a),len(c))<cut:continue
        r.append({"bat":b,"success":len(a),"failure":len(c),"auc":auc(g),"mean_diff":float(a.z.mean()-c.z.mean()),"median_diff":float(a.z.median()-c.z.median())})
    admitted=d[d.bat.isin([v["bat"] for v in r])]
    return {"summary":agg(r,["auc","mean_diff","median_diff"]),"rows":r,"eligible_events":len(admitted),"pooled_auc_same_support":auc(admitted) if len(admitted) else None,"pooled_auc_all":auc(d)}
def heights(d,cut=5):
    rows=[];through=[]
    for b,g in d.groupby("bat"):
        a=g[g.z<100];c=g[g.z>=100]
        if min(len(a),len(c))<cut:continue
        rows.append({"bat":b,"low_n":len(a),"high_n":len(c),"low_success":int(a.y.sum()),"high_success":int(c.y.sum()),"diff":float(c.y.mean()-a.y.mean())})
        if not (np.isfinite(g.duration).all() and (g.duration>0).all()):continue
        lo,hi=[{"n":len(v),"c":int(v.y.sum()),"T":float(v.duration.sum())} for v in [a,c]]
        for v in [lo,hi]:
            v["attempt_density"]=v["n"]/v["T"];v["success_fraction"]=v["c"]/v["n"];v["success_density"]=v["c"]/v["T"]
            eq(v["success_density"],v["attempt_density"]*v["success_fraction"])
        p=(hi["attempt_density"]-lo["attempt_density"])*(hi["success_fraction"]+lo["success_fraction"])/2
        q=(hi["success_fraction"]-lo["success_fraction"])*(hi["attempt_density"]+lo["attempt_density"])/2
        dd=hi["success_density"]-lo["success_density"];eq(dd,p+q)
        through.append({"bat":b,"low":lo,"high":hi,"delta":dd,"duration_component":p,"success_component":q})
    return {"summary":agg(rows,["diff"]),"rows":rows,"chase_duration_accounting":{"summary":agg(through,["delta","duration_component","success_component"]),"rows":through}}
def getx(g,kind):
    h=g.z.to_numpy(float)
    if kind=="Z":return h[:,None]
    m=g.groupby("bat").z.transform("mean").to_numpy(float)
    return np.column_stack([h-m,m])
def loso(d,lam):
    out=[];bats=sorted(d.bat.unique());opt=[]
    if len(bats)<5:return {"status":"insufficient_animals"}
    for b in bats:
        tr=d[d.bat!=b];te=d[d.bat==b];assert b not in set(tr.bat)
        w=(1/tr.groupby("bat").z.transform("size")).to_numpy(float);w*=len(tr)/w.sum()
        y=tr.y.to_numpy();yt=te.y.to_numpy()
        p0=(w@y+.5)/(w.sum()+1)
        scores={}
        def score(p):
            p=np.clip(p,1e-12,1-1e-12)
            return {"CE":float(np.mean(-yt*np.log(p)-(1-yt)*np.log1p(-p))),"Brier":float(np.mean((yt-p)**2))}
        scores["B"]=score(np.full(len(te),p0))
        for kind in ["Z","W"]:
            X=getx(tr,kind);T=getx(te,kind);mu=(w[:,None]*X).sum(0)/w.sum();sd=np.sqrt((w[:,None]*(X-mu)**2).sum(0)/w.sum());sd=np.where(sd>1e-10,sd,1)
            X=np.column_stack([np.ones(len(tr)),(X-mu)/sd]);T=np.column_stack([np.ones(len(te)),(T-mu)/sd])
            penalty=np.r_[.01,np.full(X.shape[1]-1,lam)]
            def obj(a):
                u=X@a;val=(w@(np.logaddexp(0,u)-y*u)+.5*(penalty*a)@a)/w.sum()
                grad=(X.T@(w*(expit(u)-y))+penalty*a)/w.sum()
                return val,grad
            aa=np.linspace(-.1,.1,X.shape[1]);an=obj(aa)[1];fd=[]
            for i in range(len(aa)):
                k=np.zeros(len(aa));k[i]=1e-5;fd.append((obj(aa+k)[0]-obj(aa-k)[0])/2e-5)
            eq(an,np.array(fd),1e-7)
            fit=minimize(obj,np.zeros(X.shape[1]),jac=True,method="BFGS",options={"gtol":1e-8,"maxiter":500})
            gr=float(max(abs(obj(fit.x)[1])));assert gr<1e-6
            opt.append(gr)
            scores[kind]=score(expit(T@fit.x))
        out.append({"bat":b,"n":len(te),"success":int(yt.sum()),"scores":scores})
    metrics={}
    for k in ["CE","Brier"]:
        scores={m:float(np.mean([v["scores"][m][k] for v in out])) for m in ["B","Z","W"]}
        inc={}
        for first,second in [("B","Z"),("Z","W"),("B","W")]:
            gain=np.array([r["scores"][first][k]-r["scores"][second][k] for r in out]);eq(gain.mean(),scores[first]-scores[second])
            inc[first+"_"+second]={"gain":float(gain.mean()),"relative":float(gain.mean()/scores[first]),"wins":int((gain>1e-12).sum()),"delete_min":float(min(np.delete(gain,i).mean() for i in range(len(gain))))}
        metrics[k]={"scores":scores,"comparisons":inc}
    return {"status":"ok","n":len(out),"events":len(d),"metrics":metrics,"rows":out,"fits":len(opt),"max_gradient":max(opt)}
# Source code semantics: duration is buzz duration in seconds, not total chase/exposure unless independently confirmed.
# Report exact recorded-duration identity under that label only.
result={"source":source,"admitted":{"n":len(d0),"animals":int(d0.bat.nunique()),"success":int(d0.y.sum()),"failure":int((1-d0.y).sum()),
"excluded_insect_rows":609-len(d0),"negative_height":int((d0.z<0).sum()),"nonpositive_or_missing_duration":int((~np.isfinite(d0.duration)|(d0.duration<=0)).sum()),
"bird_rows":d[d.Bird==1][["AnimalNo","CaptureAltitude","Success","DurationInSeconds","AltitudeChange","NumberOfBuzzes","ChewingTime"]].replace({np.nan:None}).to_dict("records"),
"by_animal":[{"bat":b,"n":len(g),"success":int(g.y.sum()),"high":int((g.z>=100).sum()),"negative":int((g.z<0).sum()),"mean_altitude":float(g.z.mean())} for b,g in d0.groupby("bat")]},
"arms":{}}
for name,d,cut,lam in [("main",d0,3,2),("rank_min5",d0,5,2),("nonnegative",d0[d0.z>=0],3,2),
("min10",d0[d0.groupby("bat").z.transform("size")>=10],3,2),("lambda05",d0,3,.5),("lambda8",d0,3,8)]:
    result["arms"][name]={"ranking":rankings(d,cut),"height_bins":heights(d),"held_animal":loso(d,lam)}
result["audit"]={"checks":checks,"max_error":maxerr}
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
print("G34_RESULT="+json.dumps({"admitted":result["admitted"],"audit":result["audit"],"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x)),flush=True)
for k,v in result["arms"].items():
    print("G34_ARM="+json.dumps({"id":k,**v},separators=(",",":"),allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x)),flush=True)
