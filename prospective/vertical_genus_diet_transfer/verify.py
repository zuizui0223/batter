import json,csv,math,hashlib,collections,itertools
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
source=Path("source")
r=json.load(open("scores/result.json"))
assert hashlib.sha256(Path("scores/result.json").read_bytes()).hexdigest()=="ba5cd6162af418371f5c72f5007c7853c45487097865a01165eb50a698018737"
traits=json.load(open(source/"traits.json"))["source"]["roster"]
diet=dict(r["diet"])
T={x["species"]:x for x in traits}
xx={x["species"]:[math.log(x["LD3"]/x["FL"]),math.log(x["LD5"]/x["FL"]),math.log(x["PF"])] for x in traits}
scale=np.std(list(xx.values()),axis=0)
xx={k:np.array(v)/scale for k,v in xx.items()}
checks=0;maxerr=0.;lp_count=0;max_lp=0.;max_gradient=0.
def ck(a,b,tol=1e-8):
    global checks,maxerr
    if a is None or b is None:
        assert a is None and b is None,(a,b)
        return
    d=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert math.isfinite(d) and d<=tol,(a,b,d)
    checks+=int(np.asarray(a).size);maxerr=max(maxerr,d)
def avg(v):
    return math.fsum(v)/len(v) if len(v) else None
raw=list(csv.DictReader(open(source/"field.csv")))
specs={"all_primary":(5,5,1,False),"all_count10":(10,5,1,False),"all_vouchers2":(5,5,2,False),"all_shared7":(5,7,1,False),"diet_primary":(5,5,1,True),"diet_count10":(10,5,1,True),"diet_vouchers2":(5,5,2,True),"diet_shared7":(5,7,1,True)}
panels={}
for arm,(n,ns,v,complete) in specs.items():
    d=collections.defaultdict(dict)
    for x in raw:
        s=x["species"]
        if x["method"]!="capture" or x["forest"]=="PedrasGrandes" or s not in T or not x["records"].strip() or int(x["records"])<n or T[s]["vouchers"]<v or (complete and s not in diet):continue
        k=x["forest"]+"|"+x["condition"]
        assert s not in d[k]
        d[k][s]=(int(x["low"]),int(x["high"])/float(x["effort_ratio"]))
    panels[arm]=d
def prob(panel,sp,h):
    a=np.array([panel[s][0 if h=="L" else 1] for s in sp],float)
    return a/a.sum() if a.sum()>0 else None
def feature(s,m):
    g="g:"+s.split("_")[0]
    return ["s:"+s] if m=="S" else [g] if m=="G" else ["t:"+diet[s]] if m=="T" else [g,"t:"+diet[s]]
def predict(f,sp):
    b=dict(zip(f["levels"],f["b"]))
    v=np.array([sum(b.get(k,0.) for k in feature(s,f["m"])) for s in sp])
    v=np.exp(v-v.max());return v/v.sum()
fits={f["key"]:f for f in r["fits"]}
for k,f in fits.items():
    arm=k.split("|")[0];d=panels[arm]
    tr=[]
    for pn,p in d.items():
        fs=pn.split("|")[0]
        if fs==f["held"] or len(p)<2:continue
        sp=list(p);y=prob(p,sp,f["h"])
        if y is not None:tr.append((pn,sp,y))
    fs=collections.Counter(pn.split("|")[0] for pn,sp,y in tr)
    assert f["held"] not in fs and set(fs)==set(f["trainForests"])
    ck(len(fs),f["nForests"]);ck(len(tr),f["nPanels"])
    ix={x:i for i,x in enumerate(f["levels"])};grad=np.array(f["b"])*f["lambda"]
    for pn,sp,y in tr:
        p=predict(f,sp);w=1/(len(fs)*fs[pn.split("|")[0]])
        for i,s in enumerate(sp):
            for feat in feature(s,f["m"]):
                grad[ix[feat]]+=w*(p[i]-y[i])
    d=float(np.abs(grad).max());assert d<1e-7;max_gradient=max(max_gradient,d)
    ck(d,f["gradient"])
def tv(a,b):return .5*np.abs(np.asarray(a)-np.asarray(b)).sum()
def W(a,b,sp):
    global lp_count
    a=np.asarray(a);b=np.asarray(b);n=len(sp)
    x=np.array([xx[s] for s in sp]);C=np.sqrt(((x[:,None,:2]-x[None,:,:2])**2).sum(axis=2)/4+(x[:,None,2]-x[None,:,2])**2/2)
    A=np.zeros((2*n,n*n))
    for i in range(n):A[i,i*n:(i+1)*n]=1;A[n+i,i::n]=1
    z=linprog(C.ravel(),A_eq=A,b_eq=np.r_[a,b],bounds=(0,None),method="highs")
    assert z.success,z.message
    lp_count+=1
    return z.fun
for ix,z in enumerate(r["predictions"]):
    d=panels[z["arm"]];sp=z["sp"];h=z["h"]
    assert z["target"]!=z["ref"] and z["targetPanel"].split("|")[0]==z["target"]
    a=prob(d[z["refPanel"]],sp,h);b=prob(d[z["targetPanel"]],sp,h)
    ck(a,z["refP"]);ck(b,z["targetP"]);ck(tv(a,b),z["obs"]["tv"])
    if z["obs"]["B"] is not None:ck(1-z["obs"]["W"]/z["obs"]["ref"],z["obs"]["B"])
    if z["lambda"]==.01 and z["arm"] in ["all_primary","diet_primary"] and h=="L":
        v=W(a,b,sp);ck(v,z["obs"]["W"]);max_lp=max(max_lp,abs(v-z["obs"]["W"]))
    for m,v in z["models"].items():
        p=np.array(v["p"]);ck(p.sum(),1)
        if m=="U":ck(p,np.ones(len(sp))/len(sp))
        elif m=="R":ck(p,a)
        elif m=="N":
            donor=collections.defaultdict(list)
            for pn,panel in d.items():
                f=pn.split("|")[0]
                if f==z["target"] or not all(s in panel for s in sp):continue
                q=prob(panel,sp,h)
                if q is not None:donor[f].append(q)
            assert len(donor)>=2
            ck(p,np.mean([np.mean(x,axis=0) for x in donor.values()],axis=0))
        else:
            f=fits[v["fit"]];assert f["held"]==z["target"] and f["h"]==h and f["m"]==m and z["target"] not in f["trainForests"]
            ck(p,predict(f,sp));assert sorted(v["unsupported"])==sorted(s for s in sp if any(k not in f["levels"] for k in feature(s,m)))
        ck(tv(a,p),v["tv"])
        loss=v["loss"]
        ck(-np.dot(b,np.log((1-1e-6)*p+1e-6/len(sp))),loss["CE"])
        ck(.5*np.square(np.sqrt(b)-np.sqrt(p)).sum(),loss["Hellinger"])
        ck(abs(v["tv"]-z["obs"]["tv"]),loss["TVerr"])
        ck(abs(v["W"]-z["obs"]["W"]),loss["Werr"])
        if v["B"] is None:assert v["tv"]==0 or v["ref"] is None or v["ref"]<=1e-12*v["tv"]
        else:ck(1-v["W"]/v["ref"],v["B"])
        ck(abs(v["B"]-z["obs"]["B"]) if v["B"] is not None and z["obs"]["B"] is not None else None,loss["Berr"])
        if z["lambda"]==.01 and z["arm"] in ["all_primary","diet_primary"] and h=="L":
            c=W(p,b,sp);e=W(a,p,sp);ck(c,loss["Wcomp"]);ck(e,v["W"]);max_lp=max(max_lp,abs(c-loss["Wcomp"]),abs(e-v["W"]))
def aggregate(rows,keys):
    group=collections.defaultdict(lambda:collections.defaultdict(list))
    for a,b,v in rows:group[b][a].append(v)
    by={f:{k:avg([avg([v[k] for v in rr]) for rr in g.values()]) for k in keys} for f,g in group.items()}
    return {k:avg([v[k] for v in by.values()]) for k in keys},by
for a in r["arms"]:
    for h,z in a["by"].items():
        q=[x for x in r["predictions"] if x["arm"]==a["name"] and x["lambda"]==a["lambda"] and x["h"]==h]
        for m,s in z["models"].items():
            rows=[(x["ref"],x["target"],{k:v for k,v in x["models"][m]["loss"].items() if k!="Berr"}) for x in q if m in x["models"]]
            mu,by=aggregate(rows,list(s["means"]));ck(len(rows),s["rows"]);ck(len(by),s["forests"])
            for k in mu:ck(mu[k],s["means"][k])
            b=[(x["ref"],x["target"],{"Berr":x["models"][m]["loss"]["Berr"],"predB":x["models"][m]["B"],"observedB":x["obs"]["B"]}) for x in q if m in x["models"] and x["models"][m]["loss"]["Berr"] is not None]
            mu,by=aggregate(b,list(s["B"]["means"]));ck(len(b),s["B"]["rows"])
            for k in mu:ck(mu[k],s["B"]["means"][k])
        for k,s in z["comp"].items():
            m,n=k.split("_");rows=[(x["ref"],x["target"],{t:x["models"][m]["loss"][t]-x["models"][n]["loss"][t] for t in s["means"]}) for x in q if m in x["models"] and n in x["models"]]
            mu,by=aggregate(rows,list(s["means"]));ck(len(rows),s["rows"])
            for t in mu:ck(mu[t],s["means"][t]);ck(sum(v[t]>1e-12 for v in by.values()),s["wins"][t])
        # shared scalar rows: same set for all non-N/R models
        base=[m for m in a["modelList"] if m not in ["R","N"]]
        b=[x for x in q if x["obs"]["B"] is not None and x["scalarB"] is not None and all(m in x["models"] and x["models"][m]["loss"]["Berr"] is not None for m in base)]
        for k,s in z["Bcomp"].items():
            m,n=k.split("_")
            rows=[]
            for x in b:
                e=x["models"][n]["loss"]["Berr"]
                if m=="scalar":
                    ref=abs(x["scalarB"]-x["obs"]["B"]);v={"gain":ref-e,"scalarError":ref,"modelError":e,"predB":x["models"][n]["B"],"observedB":x["obs"]["B"]}
                else:v={"gain":x["models"][m]["loss"]["Berr"]-e}
                rows.append((x["ref"],x["target"],v))
            mu,by=aggregate(rows,list(s["means"]));ck(len(rows),s["rows"])
            for t in mu:ck(mu[t],s["means"][t]);ck(sum(v[t]>1e-12 for v in by.values()),s["wins"][t])
print("VERIFY_JSON",json.dumps({"checks":checks,"max_error":maxerr,"independent_LP_solves":lp_count,"max_LP_error":max_lp,"fit_gradients":len(fits),"max_gradient":max_gradient,"all_prediction_rows":len(r["predictions"]),"sha256":hashlib.sha256(Path("scores/result.json").read_bytes()).hexdigest(),"limitation":"Independent source, prediction, gradient, aggregation and primary lower LP checks, not refitting every model or every null permutation."}))
