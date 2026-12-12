"""G22 fixed total-amount / relative-allocation diagnostic."""
import sys, json, hashlib
from pathlib import Path
import requests
import numpy as np
import pandas as pd
from scipy.special import gammaln, betaln, digamma, expit
from scipy.optimize import minimize

OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
URL="https://www.sciencebase.gov/catalog/file/get/62eafa71d34eacf53971d30b?f=__disk__62%2Ffd%2F03%2F62fd03b914f9b6dc2e04295182812b893ebff861"
r=requests.get(URL,timeout=(10,60));r.raise_for_status();raw=r.content
assert len(raw)==372982 and hashlib.md5(raw).hexdigest()=="5772384f5da4f8244acd5b28f0d43881"
(OUT/"source.csv").write_bytes(raw)
d=pd.read_csv(OUT/"source.csv")
assert len(d)==1428 and d.BarcodeID.is_unique
d["year"]=pd.to_datetime(d.Date,format="%m/%d/%Y").dt.year
dur=d.BatDuration.to_numpy(float)
assert np.isfinite(dur).all() and ((dur>=.49)&(dur<=1.51)).all(),(dur.min(),dur.max())
off=np.log(dur)
s=(d.MYCA+d.MYYU).to_numpy(float);c=(d.PAHE+d.LABL).to_numpy(float)
totals={"focal":s+c,"broad":s+c+d[["EPFU","EUPE","LACI","LANO","MYCI","TABR"]].sum(axis=1).to_numpy(float),"all":d.TotalCalls.to_numpy(float)}
for n in totals.values():assert (n>=0).all() and np.equal(n,np.floor(n)).all()
assert (totals["focal"]<=totals["broad"]).all() and (totals["broad"]<=totals["all"]).all()
prey=["AquaDipCR","AquaTriCR","AquaOtherCR","TerrMothCR","TerrOtherCR"]
P=d[prey].to_numpy(float);reported=d.TotalPreyRate.to_numpy(float)
assert np.isfinite(P).all() and (P>=0).all() and (reported>=0).all()
assert np.max(abs(P.sum(1)-reported))<.0300001
shares=np.divide(P,P.sum(1)[:,None],out=np.zeros_like(P),where=P.sum(1)[:,None]>0)
assert np.allclose(shares.sum(1),(P.sum(1)>0).astype(float))
env=np.column_stack([d.Jul,d.Jul**2,d.MinStartPostSunset,d.DailyTemp,d.MonthlyTemp,np.log1p(d.TribDist),np.log1p(d.RapidDist),np.log1p(d.RivWidth),d.TallVegByMSU])
assert np.isfinite(env).all()
cat=d[["LunarPhase","BatCollector"]].astype(str).to_numpy()
q=np.column_stack([np.log1p(reported),(reported==0).astype(float)])
R=np.column_stack([q,shares])
D=np.log1p(P[:,0,None])
# Scenarios preserve source reported totals vs component shares convention.
Rdouble=R.copy();Rdouble[:,0]=np.log1p(2*reported)
shift=P.copy();delta=.2*shift[:,1:].sum(1);shift[:,0]+=delta;shift[:,1:]*=.8
assert np.allclose(shift.sum(1),P.sum(1))
Rshift=R.copy();Rshift[:,2:]=np.divide(shift,shift.sum(1)[:,None],out=np.zeros_like(shift),where=shift.sum(1)[:,None]>0)
audit={"fits":0,"checks":0,"max_projected_gradient":0.,"max_identity_error":0.}
def eq(a,b,tol=1e-8):
    a=np.asarray(a);b=np.asarray(b)
    assert a.shape==b.shape
    e=float(np.max(abs(a-b))) if a.size else 0.
    audit["checks"]+=a.size;audit["max_identity_error"]=max(e,audit["max_identity_error"])
    assert e<tol,e
def scaled(a,tr):
    m=a[tr].mean(0);sd=a[tr].std(0);keep=sd>1e-10
    return (a[:,keep]-m[keep])/sd[keep],m,sd,keep
def design(tr,comp):
    a=np.column_stack([env,dur]) if comp else env
    arr=[a]
    for j in range(cat.shape[1]):
        arr.append(np.column_stack([(cat[:,j]==v).astype(float) for v in np.unique(cat[tr,j])]))
    e=np.column_stack([np.ones(len(d)),scaled(np.column_stack(arr),tr)[0]])
    out={"P0":np.ones((len(d),1)),"E":e}
    for name,x in [("Q",q),("R",R),("D",D)]:
        z,m,sd,k=scaled(x,tr)
        out[name]=np.column_stack([e,z])
        if name=="R":
            out["double"]=np.column_stack([e,(Rdouble[:,k]-m[k])/sd[k]])
            out["shift"]=np.column_stack([e,(Rshift[:,k]-m[k])/sd[k]])
    return out
def loglik_eta(kind,eta,y,n,k):
    if kind=="NB":
        mu=np.exp(np.clip(eta,-50,50))
        ll=gammaln(y+k)-gammaln(k)-gammaln(y+1)+k*(np.log(k)-np.log(k+mu))+y*(np.log(mu)-np.log(k+mu))
        de=y-(k+y)*mu/(k+mu)
        dk=digamma(y+k)-digamma(k)+np.log(k)+1-np.log(k+mu)-(k+y)/(k+mu)
        return ll,de,dk*k,mu
    p=np.clip(expit(eta),1e-10,1-1e-10);a=k*p;b=k*(1-p)
    ll=gammaln(n+1)-gammaln(y+1)-gammaln(n-y+1)+betaln(y+a,n-y+b)-betaln(a,b)
    da=digamma(y+a)-digamma(a);db=digamma(n-y+b)-digamma(b)
    de=k*(da-db)*p*(1-p)
    dk=k*(p*da+(1-p)*db-digamma(n+k)+digamma(k))
    return ll,de,dk,p
def fit(kind,A,tr,y,n,lam,fixed=None):
    X=A[tr];Y=y[tr];N=n[tr];o=off[tr] if kind=="NB" else np.zeros(len(tr))
    if kind=="BB":
        kpos=N>0;X,Y,N,o=X[kpos],Y[kpos],N[kpos],o[kpos]
    m=len(Y);p=X.shape[1]
    assert m>0
    init=np.zeros(p+(fixed is None))
    if kind=="NB":init[0]=np.log((Y.sum()+.5)/np.exp(o).sum())
    else:
        a=(Y.sum()+.5)/(N.sum()+1);init[0]=np.log(a/(1-a))
    if fixed is None:init[-1]=np.log(2 if kind=="NB" else 10)
    def obj(v):
        b=v[:p];k=np.exp(v[-1]) if fixed is None else fixed
        ll,g,h,_=loglik_eta(kind,o+X@b,Y,N,k)
        val=(-ll.sum()+lam/2*np.sum(b[1:]**2))/m
        grad=-(X.T@g);grad[1:]+=lam*b[1:]
        if fixed is None:grad=np.r_[grad,-h.sum()]
        return float(val),grad/m
    # Check analytic gradients once per kind, before optimizer sees result.
    if audit["fits"]<2:
        v=init.copy();g=obj(v)[1];fd=[]
        for j in range(len(v)):
            e=np.zeros_like(v);e[j]=1e-5;fd.append((obj(v+e)[0]-obj(v-e)[0])/2e-5)
        eq(g,np.array(fd),tol=1e-5)
    bounds=[(None,None)]*p+([(np.log(.05),np.log(1e5))] if fixed is None else [])
    opt=minimize(obj,init,jac=True,method="L-BFGS-B",bounds=bounds,options={"maxiter":1200,"ftol":1e-12,"gtol":1e-8,"maxls":50})
    g=obj(opt.x)[1].copy()
    if fixed is None:
        if opt.x[-1]<=bounds[-1][0]+1e-7 and g[-1]>0:g[-1]=0
        if opt.x[-1]>=bounds[-1][1]-1e-7 and g[-1]<0:g[-1]=0
    grad=float(np.max(abs(g)));audit["fits"]+=1;audit["max_projected_gradient"]=max(audit["max_projected_gradient"],grad)
    assert grad<2e-4,(kind,grad,opt.message)
    return opt.x[:p],float(np.exp(opt.x[-1]) if fixed is None else fixed)
def evaluate(kind,y,n,tr,te,lam):
    A=design(tr,kind=="BB")
    _,k=fit(kind,A["E"],tr,y,n,lam)
    results={};rates={};bs={}
    for m in ["P0","E","Q","R","D"]:
        b,_=fit(kind,A[m],tr,y,n,lam,k);bs[m]=b
        eta=A[m][te]@b+(off[te] if kind=="NB" else 0)
        ll,_,_,pr=loglik_eta(kind,eta,y[te],n[te],k)
        assert np.isfinite(ll).all()
        rates[m]=pr
        if kind=="BB":eq(ll[n[te]==0],np.zeros(np.sum(n[te]==0)))
        results[m]={"nll":float(-ll.mean()),"mae":float(np.mean(abs(y[te]-pr))) if kind=="NB" else float(np.mean(abs(y[te][n[te]>0]/n[te][n[te]>0]-pr[n[te]>0]))),
            "positive_nll":float(-ll[n[te]>0].mean()) if kind=="BB" else None}
    for m in ["double","shift"]:
        eta=A[m][te]@bs["R"]+(off[te] if kind=="NB" else 0)
        rates[m]=np.exp(eta) if kind=="NB" else expit(eta)
    return results,rates,k
def mean(x):return float(np.mean(x))
def compare(rows,part,b,m):
    g=np.array([r[part][b]["nll"]-r[part][m]["nll"] for r in rows])
    base=mean([r[part][b]["nll"] for r in rows])
    return {"gain":mean(g),"relative":mean(g)/base,"wins":int((g>1e-12).sum()),"delete_min":float(min(np.delete(g,i).mean() for i in range(len(g))))}
def scenarios(te,nb,bb):
    use=reported[te]>0
    if not use.any():return {}
    t=nb["R"][use];p=bb["R"][use];res={}
    for m in ["double","shift"]:
        a=nb[m][use];q=bb[m][use];lr=np.log(a/t);pp=100*(q-p)
        ls=np.log(q/p);lc=np.log((1-q)/(1-p))
        eq((a*q)/(t*p),np.exp(lr+ls))
        eq((a*(1-q))/(t*(1-p)),np.exp(lr+lc))
        res[m]={"n":int(use.sum()),"mean_log_total_ratio":mean(lr),"mean_pp":mean(pp),"mean_abs_pp":mean(abs(pp)),
           "mean_log_small_ratio":mean(lr+ls),"mean_log_canyon_ratio":mean(lr+lc),
           "total_positive_fraction":mean(lr>0),"share_positive_fraction":mean(pp>0)}
    return res
def run(split,lam):
    labels=d[split].astype(str).to_numpy();rows=[]
    for g in sorted(set(labels)):
        tr=np.flatnonzero(labels!=g);te=np.flatnonzero(labels==g)
        row={"group":str(g),"n":len(te),"ntrain":len(tr),"positive_focal":int((totals["focal"][te]>0).sum())}
        for cohort,n in totals.items():
            x,pr,k=evaluate("NB",n,n,tr,te,lam);row[cohort]=x;row[cohort+"_size"]=k
            if cohort=="focal":nb=pr
        b,bb,k=evaluate("BB",s,totals["focal"],tr,te,lam);row["comp"]=b;row["comp_size"]=k
        row["joint"]={}
        for m in ["P0","E","Q","R","D"]:
            row["joint"][m+"_common"]={"nll":row["focal"][m]["nll"]+b["E"]["nll"]}
            row["joint"][m+"_both"]={"nll":row["focal"][m]["nll"]+b[m]["nll"]}
        row["scenarios"]=scenarios(te,nb,bb)
        rows.append(row)
    assert sum(r["n"] for r in rows)==len(d)
    out={"groups":len(rows),"rows":rows,"loss":{},"comparisons":{},"scenarios":{}}
    for part in ["focal","broad","all","comp","joint"]:
        out["loss"][part]={m:mean([r[part][m]["nll"] for r in rows]) for m in rows[0][part]}
        pairs=[("P0","E"),("E","Q"),("Q","R"),("E","D"),("E","R")] if part!="joint" else [("E_both","Q_common"),("Q_common","Q_both"),("Q_both","R_both"),("R_common","R_both"),("E_both","R_common"),("E_both","R_both")]
        out["comparisons"][part]={a+"__"+b:compare(rows,part,a,b) for a,b in pairs}
    for m in ["double","shift"]:
        a=[r["scenarios"][m] for r in rows if m in r["scenarios"]]
        out["scenarios"][m]={k:mean([v[k] for v in a]) for k in a[0] if k!="n"}
        out["scenarios"][m]["n"]=sum(v["n"] for v in a)
        out["scenarios"][m]["group_pp_range"]=[min(v["mean_pp"] for v in a),max(v["mean_pp"] for v in a)]
        out["scenarios"][m]["group_log_total_range"]=[min(v["mean_log_total_ratio"] for v in a),max(v["mean_log_total_ratio"] for v in a)]
    return out
result={"source":{"rows":len(d),"duration_range":[float(dur.min()),float(dur.max())],"zero_focal":int((totals["focal"]==0).sum()),"zero_broad":int((totals["broad"]==0).sum()),"zero_all":int((totals["all"]==0).sum()),"totals":{k:int(v.sum()) for k,v in totals.items()},"zero_prey":int((reported==0).sum())},"arms":{}}
for split in ["GeoReach","year"]:
    for lam in [5,1,20]:
        key=split+"_"+str(lam)
        result["arms"][key]=run(split,lam)
result["audit"]=audit
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("G22_SOURCE="+json.dumps({"source":result["source"],"audit":audit,"result_sha256":hashlib.sha256((OUT/"result.json").read_bytes()).hexdigest()},separators=(",",":")))
for k,v in result["arms"].items():
    summary={x:v[x] for x in ["groups","loss","comparisons","scenarios"]}
    if k.endswith("_5"):summary["rows"]=v["rows"]
    print("G22_ARM="+json.dumps({"id":k,**summary},separators=(",",":"),allow_nan=False))
