"""EXT15 fixed, exploratory ecological contrasts; no prediction fitting or height inference."""
import hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
OUT=Path(sys.argv[1]);OUT.mkdir(exist_ok=True,parents=True)
def req(ok,msg):
    if not bool(ok):raise ValueError(msg)
def read(name,pin):
    raw=(ROOT/"ext11_source_admission/hendel"/name).read_bytes()
    req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==pin,name+" git blob")
    return pd.read_csv(ROOT/"ext11_source_admission/hendel"/name)
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),flush=True)
d=read("hendel_original_values.csv","ef95410544acaa3edee6c482d915c0f5e64690b4")
s=read("hendel_sampling_support.csv","6d131e639735c7352becbd0bab8eb75e687ec51d")
req(d.shape==(65,23) and d.plotID.is_unique and s.site_id.is_unique and set(d.plotID)==set(s.site_id),"source roster")
req(np.isfinite(d.drop(columns="plotID").to_numpy(float)).all(),"finite original values")
req((d[["SRE","MRE","LRE","Ppip","mothcount_total","moth_richness"]]>=0).all().all(),"nonnegative responses")
req(d.DOY.nunique()>=10 and (d.SRE>0).sum()>=20,"primary support")
x=pd.DataFrame({"moth":np.log1p(d.mothcount_total),"richness":np.log1p(d.moth_richness),"openness":d.Opn_mean,"understory":d.understory_cover,"DOY":d.DOY,"temp":d.temp_min,"elevation":d.elevation})
extra=["ndsm_sd","ForMI","cf_share","SR_trees","DBHMean","ndead","TreMs_bat_A"]
for k in extra:x[k]=d[k]
mu=x.mean();sd=x.std(ddof=0);req((sd>0).all(),"constant predictors")
z=(x-mu)/sd
dates=sorted(set(d.DOY));groups=[np.flatnonzero(d.DOY.to_numpy()==g) for g in dates]
rng=np.random.default_rng(20261206)
boot=rng.integers(0,len(groups),(1999,len(groups)))
np.savetxt(OUT/"bootstrap_date_group_indices.csv",boot,fmt="%d",delimiter=",",header=",".join(f"draw_{i}" for i in range(len(groups))),comments="")
def config(access,rich,extras,under):
    k=["moth",access]
    if rich:k+=["richness"]
    k+=["DOY","temp","elevation"]
    if extras:k+=extra
    if under:k+=["understory"]
    names=["intercept","moth",access,"moth_x_access"]+k[2:]
    X=np.column_stack([np.ones(len(z)),z.moth,z[access],z.moth*z[access],z[k[2:]].to_numpy()])
    req(X.shape[1]==len(names),"design names")
    return X,names
y={k:np.log1p(d[k].to_numpy(float)) for k in ["SRE","MRE","LRE","Ppip"]}
y["SRE_minus_MRE"]=y["SRE"]-y["MRE"];y["SRE_minus_LRE"]=y["SRE"]-y["LRE"]
arms=[("primary","openness",True,False,False,list(y)[:3]+["SRE_minus_MRE","SRE_minus_LRE"]),("omit_richness","openness",False,False,False,["SRE"]),("expanded","openness",True,True,False,["SRE"]),("expanded_understory","openness",True,True,True,["SRE"]),("understory_interaction","understory",True,True,False,["SRE"])]
summary={"stage":"EXT15 exploratory within-campaign ecological association","source":{"plots":len(d),"dates":dates,"date_group_sizes":[len(g) for g in groups],"nonzero":{k:int((d[k]>0).sum()) for k in ["SRE","MRE","LRE","Ppip"]},"published_roster_resolved":False,"actual_uptime_known":False,"spatial_coordinates_known":False,"new_macro_replication":False},"scales":{k:{"mean":float(mu[k]),"sd":float(sd[k])} for k in x},"arms":{}}
# Resource overlap defined separately within the two access halves; no outcome selection.
def support(access):
    a=x[access].to_numpy();q=np.quantile(a,[.25,.5,.75]);m=d.mothcount_total.to_numpy();m0=float(np.median(m));m1=2*m0
    low=m[a<=q[1]];high=m[a>q[1]]
    req(len(low)>0 and len(high)>0,"both access halves")
    overlap=[float(max(low.min(),high.min())),float(min(low.max(),high.max()))]
    middle=[float(max(np.quantile(low,.1),np.quantile(high,.1))),float(min(np.quantile(low,.9),np.quantile(high,.9)))]
    ok=overlap[0]<=m0<=m1<=overlap[1]
    return {"quartiles":q.tolist(),"lower_half_n":len(low),"upper_half_n":len(high),"low_catch_range":[int(low.min()),int(low.max())],"high_catch_range":[int(high.min()),int(high.max())],"common_observed_range":overlap,"common_middle80_range":middle,"median_to_double":[m0,m1],"median_double_in_common_range":bool(ok),"median_double_in_middle80":bool(middle[0]<=m0<=m1<=middle[1])}
def fit(X,Y):
    c,res,rank,sv=np.linalg.lstsq(X,Y,rcond=None)
    if rank<X.shape[1]:return None
    return c
drawrows=[];delrows=[];maxerr=0.
for tag,access,rich,extras,under,outcomes in arms:
    X,names=config(access,rich,extras,under);Y=np.column_stack([y[k] for k in outcomes])
    c=fit(X,Y);req(c is not None,tag+" full rank")
    direct=np.linalg.solve(X.T@X,X.T@Y);maxerr=max(maxerr,float(np.max(np.abs(direct-c))));req(maxerr<1e-8,"independent normal equation")
    su=support(access);q0,q1,q2=su["quartiles"];a0=(q0-mu[access])/sd[access];a2=(q2-mu[access])/sd[access]
    factor=float((np.log1p(su["median_to_double"][1])-np.log1p(su["median_to_double"][0]))/sd["moth"])
    def contrasts(co):
        low=co[1]+a0*co[3];high=co[1]+a2*co[3]
        out={"interaction":co[3],"moth_at_low":low,"moth_at_high":high,"high_minus_low":high-low,"access_at_mean_moth":co[2]}
        if su["median_double_in_common_range"]:
            out.update(double_low=low*factor,double_high=high*factor,double_difference=(high-low)*factor)
        return out
    obs=contrasts(c)
    store={k:[] for k in obs}
    valid=0
    for i,br in enumerate(boot):
        ix=np.concatenate([groups[g] for g in br]);b=fit(X[ix],Y[ix])
        if b is None:
            drawrows.append({"arm":tag,"draw_id":i,"valid":False})
            continue
        valid+=1;v=contrasts(b)
        for k in store:store[k].append(v[k])
        for j,outcome in enumerate(outcomes):
            drawrows.append({"arm":tag,"draw_id":i,"valid":True,"outcome":outcome,**{k:float(vv[j]) for k,vv in v.items()},**{f"coef_{n}":float(b[h,j]) for h,n in enumerate(names)}})
    deletion={}
    for mode,indices in [("plot",[[i] for i in range(len(d))]),("date",groups)]:
        vv=[]
        for rem in indices:
            keep=np.ones(len(d),bool);keep[rem]=False;b=fit(X[keep],Y[keep])
            if b is None:continue
            o=contrasts(b);vv.append(o["interaction"])
            for j,outcome in enumerate(outcomes):
                delrows.append({"arm":tag,"mode":mode,"omitted":"|".join(d.plotID.iloc[rem]),"outcome":outcome,**{k:float(v[j]) for k,v in o.items()}})
        deletion[mode]=np.asarray(vv)
    rs={}
    for j,outcome in enumerate(outcomes):
        rs[outcome]={"coefficients":dict(zip(names,c[:,j].tolist())),"contrasts":{},"deletion":{}}
        for k,v in obs.items():
            vals=np.asarray(store[k])[:,j] if valid else np.array([])
            rs[outcome]["contrasts"][k]={"estimate":float(v[j]),"ci95":np.quantile(vals,[.025,.975]).tolist() if valid>=.95*len(boot) else None}
        for k,v in deletion.items():
            a=v[:,j] if len(v) else np.array([]);rs[outcome]["deletion"][k]={"valid":len(a),"interaction_range":[float(a.min()),float(a.max())] if len(a) else None,"positive":int((a>0).sum())}
    summary["arms"][tag]={"design":names,"n":len(d),"rank":int(np.linalg.matrix_rank(X)),"condition_number":float(np.linalg.cond(X)),"access_support":su,"valid_bootstrap":valid,"outcomes":rs}
    emit("EXT15_ARM",{"arm":tag,**summary["arms"][tag]})
req(np.allclose(y["SRE_minus_MRE"],y["SRE"]-y["MRE"]),"response closure")
# Regression and bootstrap contrasts must close exactly when applied to the shared rows.
P=pd.DataFrame(drawrows)
for a,b in [("SRE_minus_MRE","MRE"),("SRE_minus_LRE","LRE")]:
    q=P[(P.arm=="primary")&P.valid].pivot(index="draw_id",columns="outcome",values="interaction")
    err=float(np.max(np.abs(q[a]-(q["SRE"]-q[b]))));maxerr=max(maxerr,err);req(err<1e-9,"paired bootstrap closure")
P.to_csv(OUT/"joint_bootstrap.csv.gz",index=False,compression={"method":"gzip","mtime":0});pd.DataFrame(delrows).to_csv(OUT/"deletion_sensitivity.csv",index=False)
d.to_csv(OUT/"original_65_plots.csv",index=False)
summary["verification"]={"status":"PASS","max_independent_arithmetic_error":maxerr,"joint_draw_ids_retained":True,"new_predictions":0,"new_height_calibration":False}
(OUT/"result.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
emit("EXT15_RESULT",{"source":summary["source"],"scales":summary["scales"],"verification":summary["verification"]})
