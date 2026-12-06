"""B59M: paired resource/observed acoustic activity, strict year-reach transfer.
No feeding-height, occupancy, causal resource selection, or abundance inference.
"""
import hashlib,io,json,zipfile,sys,collections,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit,xlogy
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def save(p,o):p.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def emit(k,o):print(k,json.dumps(o,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def load(f,pin,ns):
    raw=(ROOT/f).read_bytes();req(sha(raw)==pin,f+" archive pin")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,"CRC "+f);d={}
        for n in ns:
            a=[k for k in z.namelist() if k.endswith(n)];req(len(a)==1,n+" unique");d[n]=z.read(a[0])
        return d
K=load("b59k.zip","4d04eb71187a179ed959522d170fe59ec683027493ba3758553abbe4a382a3df",["usgs_Bat_Activity_Insect_Abundance_Data.csv","usgs_Bat_Activity_Insect_Abundance_Metadata.xml"])
L=load("b59l2.zip","598ace9484ad2cd0b11dddb7358105312768ba5883626c3738791ec67cb0ab04",["schema.json"])
raw=K["usgs_Bat_Activity_Insect_Abundance_Data.csv"];xml=K["usgs_Bat_Activity_Insect_Abundance_Metadata.xml"]
req(sha(raw)=="324add05470a59d60fd3de25137e6e6c91735ed0011d18c16be9f4ff7330ef45" and hashlib.md5(raw).hexdigest()=="5772384f5da4f8244acd5b28f0d43881","official CSV")
req(sha(xml)=="41affa86b6f005ff1afa07723a46e9cdc4c7c5232f27ac9afbbf9b46203d32c1","exact downloaded XML")
D=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
req(len(D)==1428 and D.BarcodeID.is_unique,"source key")
SC=json.loads(L["schema.json"]);defs=SC["definitions"];sp=SC["support"]["species_codes"]
req("all aquatic insects" in defs["AquaticPreyRate"]["definition"] and "all terrestrial insects" in defs["TerrestrialPreyRate"]["definition"],"aggregate prey definitions")
req("river mile" in defs["Site"]["definition"] and any("<attrunit>hour</attrunit>" in v for v in defs["BatDuration"]["domains"]),"site and effort units")
D["date"]=pd.to_datetime(D.Date,format="%m/%d/%Y").dt.strftime("%Y-%m-%d")
D["year"]=pd.to_datetime(D.date).dt.year;D["reach"]=D.GeoReach
req(D.date.nunique()==611 and D.Site.nunique()==178 and D.reach.nunique()==13 and set(D.year)=={2017,2018,2019,2020},"original support")
num=["Jul","MinStartPostSunset","DailyTemp","MonthlyTemp","Site","TribDist","RapidDist","RivWidth","RivWidthGeoreach","TallVegByMSU","BatDuration","BugDuration","TotalCalls","AquaDipCR","AquaTriCR","AquaOtherCR","AquaticPreyRate","TerrMothCR","TerrOtherCR","TerrestrialPreyRate","TotalPreyRate"]+sp
for k in num:D[k]=pd.to_numeric(D[k],errors="raise");req(np.isfinite(D[k]).all(),k+" complete")
req((D[sp+["TotalCalls"]]>=0).all().all() and np.equal(D[sp+["TotalCalls"]],np.floor(D[sp+["TotalCalls"]])).all().all(),"integer calls")
req((D[["BatDuration","BugDuration","RivWidth"]]>0).all().all() and (D[["AquaticPreyRate","TerrestrialPreyRate","TotalPreyRate","TribDist","RapidDist","TallVegByMSU"]]>=0).all().all(),"valid domains")
errors={"total_calls":float(np.max(abs(D[sp].sum(1)-D.TotalCalls))),
 "aquatic":float(np.max(abs(D[["AquaDipCR","AquaTriCR","AquaOtherCR"]].sum(1)-D.AquaticPreyRate))),
 "terrestrial":float(np.max(abs(D[["TerrMothCR","TerrOtherCR"]].sum(1)-D.TerrestrialPreyRate))),
 "total_prey":float(np.max(abs(D.AquaticPreyRate+D.TerrestrialPreyRate-D.TotalPreyRate)))}
req(all(errors[k]<=.0300001 for k in ["aquatic","terrestrial","total_prey"]),"prey sum closure")
D["small_myotis"]=D.MYCA+D.MYYU;D["canyon"]=D.PAHE;D["pair_total"]=D.small_myotis+D.canyon
D["small_share"]=np.divide(D.small_myotis,D.pair_total,out=np.zeros(len(D),float),where=D.pair_total>0)
req((D.pair_total<=D.TotalCalls).all(),"pair counts within total")
src={"rows":len(D),"dates":D.date.nunique(),"river_mile_localities":D.Site.nunique(),"coordinate_pairs":len(D[["Latitude","Longitude"]].drop_duplicates()),"year_counts":D.year.value_counts().sort_index().to_dict(),"reach_counts":D.reach.value_counts().to_dict(),"closure_max_abs":errors,"NOID_fraction":float(D.NOID.sum()/D.TotalCalls.sum()),"call_count":int(D.TotalCalls.sum()),"small_myotis_calls":int(D.small_myotis.sum()),"canyon_calls":int(D.canyon.sum()),"pair_events_at_least5":int((D.pair_total>=5).sum()),"zero_prey":int((D.TotalPreyRate==0).sum()),"tallveg_above_one":int((D.TallVegByMSU>1).sum()),"site_date_repeated_events":int(D.duplicated(["Site","date"],keep=False).sum()),"metadata_md5_discrepancy_unresolved":True,"individual_insect_orders_not_scored":True}
emit("B59M_SOURCE",src)
# Literal source covariates. No inference from individual aquatic subclass headers.
day=D.Jul.to_numpy(float);theta=2*np.pi*day/365.25
C0=pd.DataFrame({"sin_Jul":np.sin(theta),"cos_Jul":np.cos(theta),"Jul":day,"DailyTemp":D.DailyTemp,"MinStartPostSunset":D.MinStartPostSunset,
    "BugDuration":D.BugDuration,"Site_mile":D.Site,"logTribDist":np.log1p(D.TribDist),"logRapidDist":np.log1p(D.RapidDist),
    "logRivWidth":np.log(D.RivWidth),"RivWidthGeoreach":D.RivWidthGeoreach,"logTallVeg_literal":np.log1p(D.TallVegByMSU)})
resource=pd.DataFrame({"total":np.log1p(D.TotalPreyRate),"balance":np.log1p(D.AquaticPreyRate)-np.log1p(D.TerrestrialPreyRate),
    "aquatic":np.log1p(D.AquaticPreyRate),"terrestrial":np.log1p(D.TerrestrialPreyRate)})
def categories(collector=False):
    cols=["LunarPhase","Bank","GeoReach"]+(["BatCollector","BugCollector"] if collector else [])
    # Source-wide known vocabulary, all-zero training columns discarded; no target response use.
    return pd.get_dummies(D[cols],dtype=float)
def count_weights(ix):
    day=D.date.to_numpy()[ix];u,c=np.unique(day,return_counts=True)
    m=dict(zip(u,c));w=np.array([1/(len(u)*m[k]) for k in day]);req(abs(w.sum()-1)<1e-10,"date weights");return w
def support(ix):
    a=D.iloc[ix]
    return {"rows":len(a),"dates":a.date.nunique(),"years":a.year.nunique(),"reaches":a.reach.nunique(),"river_miles":a.Site.nunique()}
def make_folds(ix,mode,response):
    ans=[];pool=D.iloc[ix];reachsites={g:set(q.Site) for g,q in D.groupby("reach")}
    if mode=="crossed":groups=sorted(set(zip(pool.year,pool.reach)))
    elif mode=="year":groups=[(int(y),None) for y in sorted(set(pool.year))]
    else:groups=[(None,g) for g in sorted(set(pool.reach))]
    for year,g in groups:
        te=np.ones(len(ix),bool)
        if year is not None:te &= pool.year.to_numpy()==year
        if g is not None:te &= pool.reach.to_numpy()==g
        a=ix[te];tr=np.ones(len(ix),bool)
        if year is not None:tr &= pool.year.to_numpy()!=year
        if g is not None:tr &= (pool.reach.to_numpy()!=g)&~pool.Site.isin(reachsites[g]).to_numpy()
        if mode=="reach":tr &= ~pool.date.isin(D.iloc[a].date).to_numpy()
        b=ix[tr]
        req(not set(a)&set(b),"row leakage")
        if year is not None:req(year not in set(D.iloc[b].year),"year leakage")
        if g is not None:req(g not in set(D.iloc[b].reach) and not set(D.iloc[b].Site)&reachsites[g],"reach and river-mile leakage")
        if mode=="reach":req(not set(D.iloc[a].date)&set(D.iloc[b].date),"same-night leakage")
        u,v=support(b),support(a)
        min_test=v["rows"]>=10 and v["dates"]>=5
        train_ok=u["rows"]>=300 and u["dates"]>=100 and u["years"]>=2 and u["reaches"]>=5
        if response=="small_share":train_ok &= D.iloc[b].small_myotis.sum()>0 and D.iloc[b].canyon.sum()>0
        else:train_ok &= D.iloc[b][response].sum()>0
        ans.append({"year":year,"reach":g,"train":b,"test":a,"train_support":u,"test_support":v,"admitted":bool(min_test and train_ok)})
    return ans
# Freeze outcomes-independent source rows and fold membership before optimization.
arms={}
for response in ["TotalCalls","small_myotis","canyon","small_share"]:
    configs=[("primary",5,False,False)]
    if response=="small_share":configs += [("pair1",1,False,False),("pair20",20,False,False)]
    configs += [("collector",5,True,False),("omit_veg",5,False,True)]
    for tag,threshold,coll,omit in configs:
        ix=np.flatnonzero(D.pair_total.to_numpy()>=threshold) if response=="small_share" else np.arange(len(D))
        for mode in (["crossed","year","reach"] if tag=="primary" else ["crossed"]):
            fs=make_folds(ix,mode,response)
            good=[f for f in fs if f["admitted"]];te=np.concatenate([f["test"] for f in good]) if good else np.array([],int)
            req(len(set(te))==len(te),"test rows unique")
            su=support(te);cover=len(te)/len(ix)
            ok=cover>=.8 and ((len(good)>=20 and su["years"]>=3 and su["reaches"]>=8) if mode=="crossed" else (len(good)>=3 if mode=="year" else len(good)>=8))
            name=response+"_"+tag+"_"+mode
            arms[name]={"response":response,"config":tag,"mode":mode,"collector":coll,"omit_veg":omit,"threshold":threshold,
               "input_rows":len(ix),"support":su,"coverage":cover,"admitted":bool(ok),"folds":fs}
plan={}
for k,a in arms.items():
    plan[k]={x:v for x,v in a.items() if x!="folds"}
    plan[k]["folds"]=[{**{x:v for x,v in f.items() if x not in ["train","test"]},
        "train_ids":D.BarcodeID.iloc[f["train"]].tolist(),"test_ids":D.BarcodeID.iloc[f["test"]].tolist()} for f in a["folds"]]
save(OUT/"support_plan.json",plan)
emit("B59M_SUPPORT",{k:{x:v for x,v in a.items() if x!="folds"} for k,a in arms.items()})
# Fit predeclared simple penalized mean models, no new optimized hyperparameters.
def design(train,test,coll,omit,model):
    c=C0.drop(columns=["logTallVeg_literal"]) if omit else C0
    r={"E":[],"T":["total"],"C":["total","balance"],"rates":["aquatic","terrestrial"]}[model]
    x=pd.concat([c,resource[r]],axis=1);w=count_weights(train)
    u=x.to_numpy(float);mu=w@u[train];sd=np.sqrt(w@((u[train]-mu)**2));ok=sd>1e-12
    X=(u[:,ok]-mu[ok])/sd[ok]
    cat=categories(coll);v=cat.to_numpy(float);active=np.any(v[train]!=0,axis=0);v=v[:,active]
    A=np.column_stack([np.ones(len(D)),X,v]);names=["intercept"]+list(x.columns[ok])+list(cat.columns[active])
    req(np.isfinite(A).all(),"finite design")
    return A[train],A[test],names
def fit(train,test,response,coll,omit,model):
    X,Z,names=design(train,test,coll,omit,model);w=count_weights(train)
    y=D[response].to_numpy(float)[train];yy=D[response].to_numpy(float)[test]
    p0=np.zeros(X.shape[1]);pen=np.r_[0.,np.full(len(p0)-1,.05)]
    binary=response=="small_share"
    if binary:
        p0[0]=np.log(np.clip(w@y,1e-6,1-1e-6)/(1-np.clip(w@y,1e-6,1-1e-6)))
        def loss(b):
            q=X@b;v=float(w@(np.logaddexp(0.,q)-y*q)+.5*(pen*b)@b)
            g=X.T@(w*(expit(q)-y))+pen*b;return v,g
        off0=np.zeros(len(train));off1=np.zeros(len(test))
    else:
        off0=np.log(D.BatDuration.to_numpy(float)[train]);off1=np.log(D.BatDuration.to_numpy(float)[test])
        scl=max(1.,float(w@y));p0[0]=np.log(max(w@y,1e-6)/(w@np.exp(off0)))
        def loss(b):
            q=X@b+off0;mu=np.exp(np.clip(q,-50,50))
            v=float(w@(mu-y*q)/scl+.5*(pen*b)@b);g=X.T@(w*(mu-y)/scl)+pen*b
            return v,g
    sol=minimize(loss,p0,jac=True,method="L-BFGS-B",options={"maxiter":1000,"gtol":1e-8,"ftol":1e-13,"maxls":50})
    val,grad=loss(sol.x);req(np.isfinite(sol.x).all() and np.max(abs(grad))<1e-5,"optimizer "+model+" "+str(sol.message)+" grad "+str(np.max(abs(grad))))
    eta=Z@sol.x+off1
    if binary:
        p=expit(eta);err=np.logaddexp(0.,eta)-yy*eta
        req((err>=-1e-12).all(),"CE nonnegative")
    else:
        req(np.max(abs(eta))<50,"extreme extrapolation")
        p=np.exp(eta);err=2*(xlogy(yy,yy/p)-yy+p)
        req((err>=-1e-9).all(),"Poisson deviance")
    req(np.isfinite(p).all() and np.isfinite(err).all(),"finite prediction")
    return p,err,{"coef":dict(zip(names,map(float,sol.x))),"objective":val,"gradient_max":float(np.max(abs(grad))),"iterations":int(sol.nit)}
def group_average(f,mode,cols):
    if mode=="crossed":return f.groupby("reach")[cols].mean().mean()
    return f[cols].mean()
def marginal(f,mode,key):
    return f.groupby(key)[["quantity_gain","composition_gain"]].mean().to_dict("index") if key in f and f[key].notna().any() else {}
def evaluate_folds(f,mode):
    v=group_average(f,mode,["E","T","C","rates"]);out={"loss":v.to_dict(),"folds":len(f)}
    for tag,aa,bb in [("quantity","E","T"),("composition","T","C")]:
        g=f[aa]-f[bb];gain=float(v[aa]-v[bb])
        rr=f.assign(g=g)
        byreach=rr.groupby("reach").g.mean() if rr.reach.notna().any() else pd.Series(dtype=float)
        byyear=rr.groupby("year").g.mean() if rr.year.notna().any() else pd.Series(dtype=float)
        omit={}
        for key in ["reach","year"]:
            xx=[]
            for k in rr[key].dropna().unique():
                sub=rr[rr[key]!=k]
                if len(sub):vv=group_average(sub,mode,[aa,bb]);xx.append(float(vv[aa]-vv[bb]))
            omit[key]=[min(xx),max(xx)] if xx else None
        gates=[gain>0,int((g>0).sum())>=2*len(g)/3]
        for q in [byreach,byyear]:
            if len(q):gates.append(int((q>0).sum())>=2*len(q)/3)
        for q in omit.values():
            if q is not None:gates.append(q[0]>0)
        out[tag]={"gain":gain,"percent_gain":100*gain/float(v[aa]) if v[aa]>1e-14 else None,"positive_folds":int((g>0).sum()),
                  "positive_reaches":int((byreach>0).sum()),"reach_count":len(byreach),"positive_years":int((byyear>0).sum()),"year_count":len(byyear),
                  "omit_one_ranges":omit,"screen_pass":bool(all(gates))}
    return out
result={"stage":"B59M independent corridor predictive transfer","height_calibrated":False,"source":src,"arms":{}}
predrows=[];foldrows=[];coefrows=[]
for name,a in arms.items():
    if not a["admitted"]:
        result["arms"][name]={"status":"SUPPORT_STOP","support":a["support"],"coverage":a["coverage"]};continue
    out=[]
    for j,f in enumerate(a["folds"]):
        if not f["admitted"]:continue
        tr,te=f["train"],f["test"];ww=count_weights(te);y=D[a["response"]].to_numpy(float)[te]
        pred={"arm":name,"fold":j,"year":f["year"],"reach":f["reach"]}
        row={**pred,"test_rows":len(te),"test_dates":D.date.iloc[te].nunique(),"train_rows":len(tr)}
        pr={}
        for model in ["E","T","C","rates"]:
            p,e,rec=fit(tr,te,a["response"],a["collector"],a["omit_veg"],model)
            row[model]=float(ww@e);pr[model]=(p,e)
            for k,v in rec["coef"].items():coefrows.append({**pred,"model":model,"term":k,"coefficient":v,"gradient_max":rec["gradient_max"],"iterations":rec["iterations"]})
            if model=="C":row["balance_coefficient"]=rec["coef"].get("balance",0.)
        row["quantity_gain"]=row["E"]-row["T"];row["composition_gain"]=row["T"]-row["C"];out.append(row);foldrows.append(row)
        for i,j0 in enumerate(te):
            predrows.append({**pred,"BarcodeID":D.BarcodeID.iloc[j0],"Date":D.date.iloc[j0],"Site":D.Site.iloc[j0],"observed":float(y[i]),"weight":float(ww[i]),
                **{model+"_prediction":float(pr[model][0][i]) for model in pr},**{model+"_loss":float(pr[model][1][i]) for model in pr}})
    f=pd.DataFrame(out);ans=evaluate_folds(f,a["mode"]);ans.update(status="COMPUTED",support=a["support"],coverage=a["coverage"],
          balance_coefficients={"positive_folds":int((f.balance_coefficient>0).sum()),"range":[float(f.balance_coefficient.min()),float(f.balance_coefficient.max())]})
    result["arms"][name]=ans
    emit("B59M_ARM",{"arm":name,**ans})
    save(OUT/"result.json",result)
pd.DataFrame(predrows).to_csv(OUT/"held_predictions.csv.gz",index=False,compression={"method":"gzip","mtime":0})
pd.DataFrame(foldrows).to_csv(OUT/"fold_scores.csv",index=False)
pd.DataFrame(coefrows).to_csv(OUT/"fold_coefficients.csv.gz",index=False,compression={"method":"gzip","mtime":0})
# Recompute scores directly from saved event-level predictions and fixed date weights.
for r in foldrows:
    pass
P=pd.DataFrame(predrows);F=pd.DataFrame(foldrows)
for (a,j),q in P.groupby(["arm","fold"]):
    row=F[(F.arm==a)&(F.fold==j)].iloc[0]
    req(abs(q.weight.sum()-1)<1e-10,"saved fold weights")
    for m in ["E","T","C","rates"]:req(abs(q.weight@q[m+"_loss"]-row[m])<1e-9,"saved prediction score replay")
result["audit"]={"saved_fold_replays":len(F),"prediction_rows":len(P),"max_gradient":float(pd.DataFrame(coefrows).gradient_max.max())}
result["limits"]="Single 470-km river campaign; acoustic activity and light-trap catch rates are observation measures. No causal, global, feeding-height or species abundance inference. Aggregate aquatic/terrestrial prey only; original detailed order definitions inconsistent."
save(OUT/"result.json",result);emit("B59M_AUDIT",result["audit"]);print("B59M_DONE",flush=True)
