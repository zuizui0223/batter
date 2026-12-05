"""MD4D: grouped transfer of effective time-dependent acoustic matching models."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize,minimize_scalar
from scipy.special import expit,logit

p,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
assert sha(p.read_bytes())=="37f7aeefda54d97a7e6c12ffe8938597da109585a99b7d09e752095388347f69"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    b=z.read("osf/BioSounds tags.csv")
    assert sha(b)=="542098535ef1e95cf19494b7475ed806ea6d79e7108a11a5b9ba9b4156b96b7e"
    a=pd.read_csv(io.BytesIO(b))
t=a.loc[a.thermal_ID.notna()].copy()
assert len(a)==919 and a.tag_id.is_unique and len(t)==109 and t.thermal_ID.is_unique
assert t.binomial.notna().all() and t.number_of_individuals.eq(1).all()
t["y"]=t.binomial.ne("thermal bat detection").astype(int)
assert t.y.sum()==94 and t.Plot.nunique()==3 and t.Date.nunique()==9
assert a.thermal_ID.isna().sum()==810 and np.isfinite(t.activity_s).all() and (t.activity_s>0).all()
assert t.groupby("Date").Plot.nunique().eq(1).all()
models=["C","H","W","HC","HF","L"]
bounds={"C":[(-15,15)],"H":[(-12,8)],"W":[(-12,8),(0,4)],
        "HC":[(-12,8),(.01,1)],"HF":[(-12,8),(0,.999)],"L":[(-15,15),(-8,8)]}
def pg(m,b,x):
    v=np.log(x/10)
    if m in ("C","L"):
        h=expit(b[0]+(b[1]*v if m=="L" else np.zeros_like(v)))
        d=h*(1-h)
        return h,np.c_[d,d*v] if m=="L" else d[:,None]
    f=np.exp(b[0]+(b[1]*v if m=="W" else v))
    h=-np.expm1(-f);d=f*np.exp(-f)
    if m=="H":return h,d[:,None]
    if m=="W":return h,np.c_[d,d*v]
    if m=="HC":return b[1]*h,np.c_[b[1]*d,h]
    if m=="HF":return b[1]+(1-b[1])*h,np.c_[(1-b[1])*d,1-h]
    raise ValueError(m)
def pred(m,b,x):return np.clip(pg(m,np.asarray(b),np.asarray(x,float))[0],1e-12,1-1e-12)
def loss(y,p):return -y*np.log(p)-(1-y)*np.log1p(-p)
def obj(m,b,x,y,smooth=True):
    if smooth:
        x=np.r_[x,10.];y=np.r_[y,.5]
    q,J=pg(m,np.asarray(b),x)
    # Floor only the probability of the observed outcome, not both tails at once.
    # At HC c=1, saturated matched events still have a nonzero feasible derivative
    # with respect to c. Masking the entire Jacobian at q≈1 was incorrect.
    ep=1e-12
    u=np.maximum(q,ep);v=np.maximum(1-q,ep)
    value=float((-y*np.log(u)-(1-y)*np.log(v)).sum())
    slope=-y/u*(q>ep)+(1-y)/v*((1-q)>ep)
    return value,J.T@slope
def scalar_opt(fun,lo,hi):
    grid=np.linspace(lo,hi,81);vals=np.array([fun(v) for v in grid]);cand=[(vals[0],lo),(vals[-1],hi)]
    # bracket every grid local minimum; retain endpoints and exact grid minima.
    for i in range(1,len(grid)-1):
        if vals[i]<=vals[i-1] and vals[i]<=vals[i+1] and (vals[i]<vals[i-1] or vals[i]<vals[i+1]):
            opt=minimize_scalar(fun,bounds=(grid[i-1],grid[i+1]),method="bounded",options={"xatol":1e-10})
            cand.extend([(float(opt.fun),float(opt.x)),(vals[i],grid[i])])
    i=int(np.argmin(vals));cand.append((vals[i],grid[i]))
    f,v=min(cand)
    return float(f),float(v)
audit={"nesting_error":0.,"constant_formula_error":0.,"gradient_error":0.,"projected_gradient_max":0.,"scalar_H_error":0.,"profile_points":0,"fits":0}
def fit(m,x,y):
    assert len(y)>=10 and 0<y.sum()<len(y)
    cp=(y.sum()+.5)/(len(y)+1)
    ci=float(logit(cp));eta=float(np.log(-np.log1p(-cp)))
    if m=="C":b=np.array([ci]);f=obj(m,b,x,y)[0]
    else:
        starts={"H":[[eta],[-3],[0],[2]],"W":[[eta,k] for k in [0,.25,1,2,4]],
                "HC":[[e,c] for e in [-1,eta,3] for c in [.5,cp,1]],
                "HF":[[e,c] for e in [-3,eta,2] for c in [0,.5,cp]],
                "L":[[ci,k] for k in [-2,0,.5,1,3]]}[m]
        cand=[]
        for start in starts:
            fit_=minimize(lambda b:obj(m,b,x,y),start,jac=True,bounds=bounds[m],method="L-BFGS-B",options={"ftol":1e-14,"gtol":1e-9,"maxiter":1000,"maxls":60})
            if np.isfinite(fit_.fun):
                cand.append(fit_)
        assert cand
        def pgerr(b):
            g=obj(m,b,x,y)[1]
            return float(abs(b-np.clip(b-g,np.array(bounds[m])[:,0],np.array(bounds[m])[:,1])).max())
        fit_=min(cand,key=lambda f:f.fun)
        if pgerr(fit_.x)>=2e-5:
            # Boundary convergence is not sufficient. Recover with a derivative-free
            # multistart and a nested 1D profile of the same fixed objective.
            alt=[minimize(lambda b:obj(m,b,x,y)[0],start,bounds=bounds[m],
                          method="Nelder-Mead",options={"maxiter":2500,"xatol":1e-10,"fatol":1e-12})
                 for start in starts+[fit_.x.tolist()]]
            cand.extend(v for v in alt if np.isfinite(v.fun))
            if m in ("HC","HF","W"):
                low,high=bounds[m][1]
                def profile(v):return scalar_opt(lambda e:obj(m,[e,v],x,y)[0],-12,8)
                _,v=scalar_opt(lambda v:profile(v)[0],low,high)
                _,e=profile(v)
                from scipy.optimize import OptimizeResult
                cand.append(OptimizeResult(x=np.array([e,v]),fun=obj(m,[e,v],x,y)[0],message="nested scalar profile"))
            fit_=min(cand,key=lambda f:f.fun)
            # Prefer a stationary solution at numerical objective ties.
            near=[v for v in cand if v.fun<=fit_.fun+1e-9]
            fit_=min(near,key=lambda v:pgerr(v.x))
        b=fit_.x;f=float(fit_.fun)
        err=pgerr(b)
        audit["projected_gradient_max"]=max(audit["projected_gradient_max"],err)
        assert err<2e-5,(m,b,err,fit_.message)
        if m=="H":
            s,v=scalar_opt(lambda e:obj(m,[e],x,y)[0],-12,8)
            audit["scalar_H_error"]=max(audit["scalar_H_error"],abs(s-f))
            assert abs(s-f)<1e-7
    if m=="C":
        audit["constant_formula_error"]=max(audit["constant_formula_error"],abs(pred(m,b,[10])[0]-cp))
    # finite difference at unconstrained interior; evaluate both directions in the formula,
    # not at hard clipping boundaries in parameter space.
    if m=="L" or m=="C" or m=="H" or m=="W" or m in ("HC","HF"):
        g=obj(m,b,x,y)[1]
        for j,(lo,hi) in enumerate(bounds[m]):
            h=1e-5
            if b[j]-lo<=h or hi-b[j]<=h:continue
            e=np.eye(len(b))[j]*h
            err=abs((obj(m,b+e,x,y)[0]-obj(m,b-e,x,y)[0])/(2*h)-g[j])
            audit["gradient_error"]=max(audit["gradient_error"],float(err))
    audit["fits"]+=1
    return b,f
xx=np.geomspace(.37,343,100)
for eta in [-2,0,2]:
    v=pred("H",[eta],xx);c=pred("W",[eta,0],xx)
    for m,b in [("W",[eta,1]),("HC",[eta,1]),("HF",[eta,0])]:
        audit["nesting_error"]=max(audit["nesting_error"],float(abs(v-pred(m,b,xx)).max()))
    audit["nesting_error"]=max(audit["nesting_error"],float(abs(c-pred("C",[logit(pred("W",[eta,0],[10])[0])],xx)).max()))
assert audit["nesting_error"]<1e-10
R={"status":"CONDITIONAL_TIME_MODELS_COMPLETE_NO_VERTICAL_CALIBRATION","source_sha256":sha(p.read_bytes()),"calibration_gate":False,
   "protocol":"cc49b97a346d4c4e2ee1dc0de6b2152106b34138","models":models,"audit":audit,"scenarios":{}}
predrows=[];foldrows=[];profiles=[]
points=np.array([1,3,6,10,12,20,24,60],float)
for tag,data in [("all",t),("duration_1_60",t.loc[t.activity_s.between(1,60)].copy())]:
    x=data.activity_s.to_numpy(float);y=data.y.to_numpy(float)
    Q={"events":len(data),"matches":int(y.sum()),"dates":data.Date.nunique(),"plots":data.Plot.nunique(),"full":{},"splits":{}}
    for m in models:
        b,f=fit(m,x,y);pv=pred(m,b,points)
        Q["full"][m]={"parameters":b.tolist(),"objective":f,"unpenalized_loss_sum":obj(m,b,x,y,False)[0],
          "curve":{str(int(v)):float(w) for v,w in zip(points,pv)},
          "match_ratio_12_over_6":float(pv[4]/pv[2]),"match_ratio_24_over_3":float(pv[6]/pv[1]),"match_ratio_20_over_10":float(pv[5]/pv[3]),
          "boundary":[i for i,(lo,hi) in enumerate(bounds[m]) if min(b[i]-lo,hi-b[i])<1e-6]}
    for key in ["Date","Plot"]:
        frows=[];erows=[]
        for group in sorted(data[key].unique()):
            train=data.loc[data[key]!=group];test=data.loc[data[key]==group]
            tx=train.activity_s.to_numpy(float);ty=train.y.to_numpy(float);ex=test.activity_s.to_numpy(float);ey=test.y.to_numpy(float)
            assert len(tx)>=10 and 0<ty.sum()<len(ty)
            for m in models:
                b,_=fit(m,tx,ty);pv=pred(m,b,ex);ls=loss(ey,pv)
                frows.append({"scenario":tag,"split":key,"group":group,"model":m,"n":len(test),"matches":int(ey.sum()),"loss":float(ls.mean()),"parameters":json.dumps(b.tolist())})
                erows.extend({"scenario":tag,"split":key,"group":group,"model":m,"duration_s":float(v),"matched":int(yy),"p":float(pr),"loss":float(l)} for v,yy,pr,l in zip(ex,ey,pv,ls))
        f=pd.DataFrame(frows);e=pd.DataFrame(erows);foldrows.extend(frows);predrows.extend(erows)
        assert e.groupby("model").size().eq(len(data)).all()
        fw=f.pivot(index="group",columns="model",values="loss")
        Q["splits"][key]={"group_equal":f.groupby("model").loss.mean().to_dict(),"event_equal":e.groupby("model").loss.mean().to_dict(),
           "wins_vs_C":{m:int((fw[m]<fw.C-1e-10).sum()) for m in models if m!="C"},
           "wins_vs_H":{m:int((fw[m]<fw.H-1e-10).sum()) for m in models if m!="H"},"groups":len(fw)}
        if key=="Plot":
            for m in models:
                v=np.array([json.loads(v) for v in f.loc[f.model==m,"parameters"]])
                Q["splits"][key].setdefault("parameter_ranges",{})[m]=np.c_[v.min(0),v.max(0)].tolist()
    if tag=="all":
        Q["profiles"]={}
        for m,grid in [("W",np.linspace(0,4,161)),("HC",np.linspace(.01,1,100)),("HF",np.linspace(0,.999,101))]:
            rec=[]
            for value in grid:
                row={"model":m,"fixed_parameter":float(value)}
                for sm,nm in [(True,"smoothed"),(False,"raw")]:
                    f,eta=scalar_opt(lambda eta:obj(m,[eta,value],x,y,sm)[0],-12,8)
                    row[nm+"_loss"]=f;row[nm+"_eta"]=eta
                rec.append(row);audit["profile_points"]+=1
            profiles.extend(rec);f=pd.DataFrame(rec)
            best=Q["full"][m]["objective"];assert f.smoothed_loss.min()>=best-1e-6
            good=f.loc[f.smoothed_loss<=best+2]
            raw=f.loc[f.raw_loss<=f.raw_loss.min()+2]
            Q["profiles"][m]={"best_grid_fixed":float(f.loc[f.smoothed_loss.idxmin(),"fixed_parameter"]),"best_grid_delta":float(f.smoothed_loss.min()-best),
               "within_2_smoothed":[float(good.fixed_parameter.min()),float(good.fixed_parameter.max())],
               "within_2_raw_grid":[float(raw.fixed_parameter.min()),float(raw.fixed_parameter.max())]}
    R["scenarios"][tag]=Q
    print("MD4D",tag,json.dumps(Q["splits"],allow_nan=False),flush=True)
R["duration_bins"]=[]
for lo,hi in [(0,3),(3,6),(6,12),(12,24),(24,np.inf)]:
    g=t.loc[(t.activity_s>=lo)&(t.activity_s<hi)]
    R["duration_bins"].append({"lo_s":lo,"hi_s":None if not np.isfinite(hi) else hi,"events":len(g),"matches":int(g.y.sum())})
assert audit["constant_formula_error"]<1e-12 and audit["gradient_error"]<2e-4 and audit["scalar_H_error"]<1e-7
pd.DataFrame(predrows).to_csv(out/"held_predictions.csv",index=False)
pd.DataFrame(foldrows).to_csv(out/"fold_scores.csv",index=False)
pd.DataFrame(profiles).to_csv(out/"profiles.csv",index=False)
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4D_COMPLETE",json.dumps(audit),flush=True)
