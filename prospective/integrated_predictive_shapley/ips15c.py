"""IPS15B: held cage-date experiment diagnostics; no field or height fit."""
import csv,io,zipfile,hashlib,urllib.request,json,math,pathlib,re,datetime,collections,itertools
import numpy as np
OUT=pathlib.Path("ips15c_output");OUT.mkdir(exist_ok=True)
PINS={
"AmidesAndBats_FruitChoiceByBat.csv":"7950946f8b7152e570607791b0d277b5a327cc58632f823811c028283971a114",
"AmidesAndBats_FruitChoiceByFruit.csv":"6b13d21419aadf691276853f472716bfcf4fdb1bd6c0dcc0d82c8a6550f28e41",
"AmidesAndBats_FruitChoiceByGroup.csv":"9acf61446dbe0ae8f4c89253b534a8bec0b8a7d117d657c2d4b4a7bd521a0353",
"AmidesAndBats_NoChoice.csv":"3ad3deaeaa0004317dd54be84fef1d29c503683a7478987a81bc4eabe08abda0",
"README_for_AmidesAndBats_FruitChoiceByGroup.txt":"1d653e0bb07821e88fde71427ebfc9083a1a7365cd612a37cf5d59cb67b4c434"}
SP=["Cc","Cp","Cs"];TX=["pip","pipl","pandp","pretu","pretr"]
AUD=collections.Counter();MAXERR=0.
def check(a,b,tol=1e-8):
    global MAXERR
    e=abs(float(a)-float(b));assert math.isfinite(e) and e<=tol,(a,b,e)
    AUD["numeric_checks"]+=1;MAXERR=max(MAXERR,e)
def group(rows,key):
    d=collections.defaultdict(list)
    for r in rows:d[key(r)].append(r)
    return d
def mean(x):return float(np.mean(list(x)))
def num(x):
    if x is None or str(x).strip() in ["","NA"]:return None
    v=float(x);assert math.isfinite(v);return v
def integer(x):
    v=num(x);assert v is not None and v==int(v);return int(v)
def datekey(s,c):
    m=re.fullmatch(re.escape(s)+r"_(\d{4})[abc]?",c)
    if not m:return None
    try:datetime.date(2000,int(m[1][:2]),int(m[1][2:]))
    except ValueError:return None
    return m[1]
def read():
    url="https://datadryad.org/api/v2/versions/13711/download"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public dataset audit"}),timeout=45) as r:b=r.read(2_000_001)
    assert len(b)<=2_000_000
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        files={pathlib.Path(v.filename).name:z.read(v) for v in z.infolist() if not v.is_dir()}
    assert set(files)==set(PINS) and all(hashlib.sha256(files[k]).hexdigest()==PINS[k] for k in files)
    def table(n):return list(csv.DictReader(io.StringIO(files[n].decode("utf-8-sig"))))
    return hashlib.sha256(b).hexdigest(),[table("AmidesAndBats_"+n+".csv") for n in ["FruitChoiceByGroup","FruitChoiceByFruit","FruitChoiceByBat","NoChoice"]]
def sign(x):return 0 if abs(x)<1e-12 else (1 if x>0 else -1)
def agree(a,b):return .5 if not sign(a) or not sign(b) else float(sign(a)==sign(b))
def loss(y,p,logistic=False):
    return -y*math.log(max(p,1e-15))-(1-y)*math.log(max(1-p,1e-15)) if logistic else (y-p)**2
def fit(X,y,w,lam,logistic=False):
    X=np.asarray(X,float);y=np.asarray(y,float);w=np.asarray(w,float);assert abs(w.sum()-1)<1e-10
    pen=np.eye(X.shape[1])*lam;pen[0,0]=0
    if not logistic:
        b=np.linalg.solve(X.T@(w[:,None]*X)+pen,X.T@(w*y))
        g=X.T@(w*(X@b-y))+pen@b
        check(np.max(np.abs(g)),0,1e-7);AUD["linear_fits"]+=1
    else:
        b=np.zeros(X.shape[1])
        def ev(b):
            u=X@b;p=1/(1+np.exp(-np.clip(u,-700,700)))
            val=float(np.sum(w*(np.logaddexp(0,u)-y*u))+.5*b@pen@b)
            g=X.T@(w*(p-y))+pen@b;H=X.T@((w*p*(1-p))[:,None]*X)+pen
            return val,g,H
        v,g,H=ev(b)
        for _ in range(100):
            if np.max(np.abs(g))<1e-10:break
            d=np.linalg.solve(H,g);step=1.
            for _ in range(50):
                nb=b-step*d;nv,ng,nh=ev(nb)
                if nv<=v+1e-14:b,v,g,H=nb,nv,ng,nh;break
                step/=2
        check(np.max(np.abs(g)),0,1e-7);AUD["logistic_fits"]+=1
    return b
def design(rows,model,mu,sd):
    out=[]
    for r in rows:
        a=[1.]
        if model in ["S","TS","X","XG"]:a += [float(r["sp"]==s) for s in SP]
        if model in ["T","TS","X","XG"]:a += [float(r["tx"]==t) for t in TX]
        if model in ["X","XG"]:a += [float(r["sp"]==s and r["tx"]==t) for s in SP for t in TX]
        if model in ["G","XG"]:a += [(r["size"]-mu)/sd]
        out.append(a)
    return np.array(out)
def describe(rows,logistic=False):
    def one(a):
        y=[r["y"] for r in a];return {"n":len(a),"dates":len({r["date"] for r in a}),"mean":mean(y),"sd":float(np.std(y))}
    return {"overall":one(rows),"species":{s:one(a) for s,a in sorted(group(rows,lambda r:r["sp"]).items())},"treatment":{t:one(a) for t,a in sorted(group(rows,lambda r:r["tx"]).items())},"cells":{"|".join(k):one(a) for k,a in sorted(group(rows,lambda r:(r["sp"],r["tx"])).items())}}
def crossval(rows,logistic=False):
    models=["I","T","S","TS","X"]+([] if logistic else ["G","XG"])
    base="N" if logistic else "Z";allmodels=[base]+models
    by=group(rows,lambda r:r["date"]);eligible=[];skipped=[]
    for d,te in sorted(by.items()):
        tr=[r for r in rows if r["date"]!=d]
        for r in te:
            ds={v["date"] for v in tr if v["sp"]==r["sp"] and v["tx"]==r["tx"]}
            if len(ds)<2 or r["sp"] not in {v["sp"] for v in tr} or r["tx"] not in {v["tx"] for v in tr}:
                skipped.append(r["cage"]);continue
            eligible.append(r)
    out={"n":len(rows),"test_n":len(eligible),"test_dates":len({r["date"] for r in eligible}),"test_species":len({r["sp"] for r in eligible}),"test_treatments":len({r["tx"] for r in eligible}),"skipped_cages":skipped,"penalties":{}}
    out["support_pass"]=out["test_n"]>=40 and out["test_dates"]>=20 and out["test_species"]==3 and out["test_treatments"]>=4
    if not eligible:return {**out,"status":"support_stop"}
    for lam in [.1,.01,1.]:
        ledger=[]
        for d,te in sorted(group(eligible,lambda r:r["date"]).items()):
            tr=[r for r in rows if r["date"]!=d]
            counts=collections.Counter(r["date"] for r in tr)
            w=np.array([1/(len(counts)*counts[r["date"]]) for r in tr])
            y=np.array([r["y"] for r in tr])
            mu=float(w@np.array([r["size"] for r in tr]));sd=max(1e-8,float(np.sqrt(w@((np.array([r["size"] for r in tr])-mu)**2))))
            preds={base:np.full(len(te),.5 if logistic else 0.)}
            for m in models:
                b=fit(design(tr,m,mu,sd),y,w,lam,logistic);q=design(te,m,mu,sd)@b
                preds[m]=1/(1+np.exp(-np.clip(q,-700,700))) if logistic else np.clip(q,-1,1)
            for i,r in enumerate(te):ledger.append({**r,"p":{m:float(v[i]) for m,v in preds.items()}})
        def metric(rs,m):
            y=[r["y"] for r in rs];p=[r["p"][m] for r in rs]
            return {"loss":mean(loss(a,b,logistic) for a,b in zip(y,p)),"mae":mean(abs(a-b) for a,b in zip(y,p)),"accuracy":mean(agree(a-(.5 if logistic else 0),b-(.5 if logistic else 0)) for a,b in zip(y,p))}
        dates=group(ledger,lambda r:r["date"])
        ds=[{"date":d,"n":len(rs),"models":{m:metric(rs,m) for m in allmodels}} for d,rs in sorted(dates.items())]
        summ={m:{k:mean(r["models"][m][k] for r in ds) for k in ["loss","mae","accuracy"]} for m in allmodels}
        by_species={s:{m:{k:mean(metric(a,m)[k] for a in group(rs,lambda r:r["date"]).values()) for k in ["loss","mae","accuracy"]} for m in allmodels} for s,rs in group(ledger,lambda r:r["sp"]).items()}
        contrasts={}
        for a,b in [(base,"I"),("I","T"),("I","S"),("T","TS"),("S","TS"),("TS","X")]+([] if logistic else [("I","G"),("X","XG")]):
            g=[r["models"][a]["loss"]-r["models"][b]["loss"] for r in ds];mae=summ[a]["mae"]-summ[b]["mae"]
            omit=[mean(g[:i]+g[i+1:]) for i in range(len(g))] if len(g)>1 else []
            avg=mean(g);check(avg,summ[a]["loss"]-summ[b]["loss"])
            contrasts[a+"->"+b]={"gain":avg,"mae_gain":mae,"positive_dates":sum(v>0 for v in g),"dates":len(g),"min_omit":min(omit) if omit else None,"max_omit":max(omit) if omit else None,"equal_species_gain":mean(v[a]["loss"]-v[b]["loss"] for v in by_species.values()),"gate":bool(avg>0 and mae>0 and sum(v>0 for v in g)>len(g)/2 and omit and min(omit)>0)}
        out["penalties"][str(lam)]={"scores":summ,"contrasts":contrasts,"by_species":by_species,"by_date":ds,"ledger":ledger}
    out["status"]="scored"
    return out
def dose(rows):
    by=group(rows,lambda r:r["BatID"]);obs=[];bad=[];missing=0
    dose_values={0:0.,1:.1,2:1.,3:2.}
    for bat,a in sorted(by.items()):
        vv=[]
        for r in a:
            c=num(r["Conc"]);l=num(r["TotalLength"]);k=num(r["LengthCons"]);m=num(r["MassCons"])
            if c is None:
                assert l is None and k is None and m is None;missing+=1;continue
            assert c in dose_values and l>0 and 0<=k<=l and m>=0
            vv.append({"bat":bat,"dose":int(c),"conc":dose_values[c],"length_fraction":k/l,"mass":m,"date":r["Date"]})
        if len(vv)!=4 or {r["dose"] for r in vv}!={0,1,2,3}:bad.append(bat);continue
        obs.extend(vv)
    assert len(by)==7
    out={"bats":len(obs)//4,"missing_rows":missing,"excluded_bats":bad,"observed":obs,"metrics":{}}
    if not obs:return out
    by=group(obs,lambda r:r["bat"])
    for metric in ["length_fraction","mass"]:
        high=[next(r[metric] for r in a if r["dose"]==3)-next(r[metric] for r in a if r["dose"]==0) for a in by.values()]
        low=[next(r[metric] for r in a if r["dose"]==1)-next(r[metric] for r in a if r["dose"]==0) for a in by.values()]
        flips=sum(abs(mean(v*s for v,s in zip(high,ss)))>=abs(mean(high))-1e-12 for ss in itertools.product([-1,1],repeat=len(high)))
        d={"dose_means":{str(c):mean(r[metric] for r in obs if r["dose"]==c) for c in dose_values},"high_control":high,"low_control":low,"mean_high_control":mean(high),"mean_low_control":mean(low),"high_lower_n":sum(v<0 for v in high),"sign_flip_fraction":flips/(2**len(high)),"penalties":{}}
        for lam in [.1,.01,1.]:
            preds=[]
            for bat,te in by.items():
                tr=[r for r in obs if r["bat"]!=bat];w=np.ones(len(tr))/len(tr);y=np.array([r[metric] for r in tr])
                mu=mean(r["conc"] for r in tr);sd=float(np.std([r["conc"] for r in tr]))
                def X(a,m):
                    return np.array([[1.]+([] if m=="I" else [(r["conc"]-mu)/sd] if m=="L" else [float(r["dose"]==c) for c in dose_values]) for r in a])
                pp={}
                for m in ["I","L","C"]:
                    q=X(te,m)@fit(X(tr,m),y,w,lam)
                    pp[m]=np.clip(q,0,1) if metric=="length_fraction" else np.maximum(q,0)
                for i,r in enumerate(te):preds.append({**r,"p":{m:float(v[i]) for m,v in pp.items()}})
            d["penalties"][str(lam)]={"mse":{m:mean(mean((r[metric]-r["p"][m])**2 for r in a) for a in group(preds,lambda r:r["bat"]).values()) for m in ["I","L","C"]},"ledger":preds}
        out["metrics"][metric]=d
    return out
def main():
    sha,(g,f,b,n)=read()
    assert [len(x) for x in [g,f,b,n]]==[85,432,180,31]
    duplicates={k:len(v) for k,v in group(g,lambda r:r["CageID"]).items() if len(v)>1}
    admitted=[];unparsed=[];cons=[];joint=[];missing_consumption=[]
    for r in g:
        cage=r["CageID"];s=r["Sp"];t=r["AmideTx"]
        if cage in duplicates:continue
        assert s in SP and t in TX
        d=datekey(s,cage)
        if not d:unparsed.append(cage);continue
        size=integer(r["GroupSize"]);tr=integer(r["TxRem"]);cr=integer(r["ContRem"])
        assert 1<=size<=6 and 0<=tr<=5 and 0<=cr<=5
        check(tr-cr,num(r["DiffRem"]))
        x={"cage":cage,"date":d,"sp":s,"tx":t,"size":size,"tr":tr,"cr":cr}
        admitted.append({**x,"y":(tr-cr)/5})
        v=num(r["AvgPropTxCons"]);u=num(r["AvgPropContCons"])
        assert all(z is None or 0<=z<=1 for z in [v,u])
        if tr>0 and cr>0 and v is not None and u is not None:
            check(v-u,num(r["DiffPropCons"]));cons.append({**x,"y":v-u})
        else:missing_consumption.append(cage)
        if (tr==0 or v is not None) and (cr==0 or u is not None):
            joint.append({**x,"y":(tr*(v if v is not None else 0)-cr*(u if u is not None else 0))/5})
    events=group(f,lambda r:r["CageID"]);first=[];fruit_reject=collections.Counter()
    for r in admitted:
        a=events.get(r["cage"],[])
        if not a:fruit_reject["no_events"]+=1;continue
        if any(x["Sp"]!=r["sp"] or x["AmideTx"]!=r["tx"] or integer(x["GroupSize"])!=r["size"] for x in a):
            fruit_reject["identity"]+=1;continue
        a=sorted(a,key=lambda x:integer(x["PrevRemGroup"]))
        if [integer(x["PrevRemGroup"]) for x in a]!=list(range(len(a))) or len({x["FruitID"] for x in a})!=len(a):
            fruit_reject["sequence"]+=1;continue
        tx=[integer(x["Tx"]) for x in a];assert all(v in [0,1] for v in tx)
        if sum(tx)!=r["tr"] or len(tx)-sum(tx)!=r["cr"]:
            fruit_reject["count_mismatch"]+=1;continue
        if any(abs(num(x["PropTxRemain"])-(5-sum(tx[:i]))/(10-i))>1e-7 for i,x in enumerate(a)):
            fruit_reject["availability_mismatch"]+=1;continue
        AUD["first_choice_reconciled_events"]+=len(a)
        first.append({**r,"y":tx[0]})
    endpoints={"removal":admitted,"conditional_consumption":cons,"realized_length_index":joint,"first_choice":first}
    result={}
    for k,rs in endpoints.items():
        result[k]={"descriptive":describe(rs,k=="first_choice") if rs else None,"validation":crossval(rs,k=="first_choice"),"rows":rs}
    out={"protocol":"4bb12a5f2f0d8143e3b977e72d4c6da6dac41daf","status":"COMPLETE_EXPERIMENT_NOT_HEIGHT","source":{"version":13711,"archive_sha256":sha,"member_pins":PINS,"original_rows":{"group":len(g),"fruit":len(f),"bat":len(b),"dose":len(n)},"duplicate_cages":duplicates,"unparsed_date_cages":unparsed,"missing_or_one_sided_consumption":len(missing_consumption),"fruit_reject":dict(fruit_reject),"first_choice_cages":len(first),"bat_file_used_for_scoring":False},"endpoints":result,"no_choice":dose(n),"audit":dict(AUD),"max_numeric_error":MAXERR,"scope":"Cage-level experimental contrasts and leave calendar-date-out, no repeated bat or geographic transfer validation. No actual height or resource supply effect."}
    (OUT/"full_result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    def strip(x):
        if isinstance(x,dict):return {k:strip(v) for k,v in x.items() if k not in ["ledger","by_date","rows","observed"]}
        if isinstance(x,list):return [strip(v) for v in x]
        return x
    compact=strip(out)
    (OUT/"summary.json").write_text(json.dumps(compact,indent=2,allow_nan=False))
    print("IPS15C_REPORT="+json.dumps(compact,separators=(",",":"),allow_nan=False),flush=True)
if __name__=="__main__":main()
