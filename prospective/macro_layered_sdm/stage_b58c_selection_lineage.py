"""B58C: exploratory diagnostic of selection and additive richness components.
No primary claim replacement; exact source artifacts; no new environmental fit.
"""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import stage_b58b_score as b

ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def recover(p,pin,files):
    raw=p.read_bytes();require(sha(raw)==pin,p.name+" archive hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,p.name+" CRC")
        out={}
        for n in files:
            hits=[x for x in z.namelist() if x.endswith(n)]
            require(len(hits)==1,"unique member "+n);out[n]=z.read(hits[0])
        return out
def percentile(v):
    v=np.asarray(v);ok=np.isfinite(v)
    if ok.sum()<.95*len(v):return {"valid":int(ok.sum()),"ci95":None}
    return {"valid":int(ok.sum()),"ci95":np.quantile(v[ok],[.025,.975]).tolist()}
def same(a,c,msg,atol=1e-8):
    require(np.allclose(a,c,rtol=1e-7,atol=atol,equal_nan=True),msg)
z=recover(ROOT/"scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65",
          ["result.json","h1_parent_results.csv","primary_h1_bootstrap.csv"])
s=recover(ROOT/"support.zip","6981b04e908f48593262c2e379a01ba07afde86df25c3368a9a523ee04b708ea",["support_plan.json"])
p=json.loads(s["support_plan.json"]);old=json.loads(z["result.json"])
require(sha(s["support_plan.json"])==old["support_plan_sha256"],"frozen plan pin")
plan=p["arms"]["primary"];oldp=old["arms"]["primary"]
d=pd.read_csv(io.BytesIO(z["h1_parent_results.csv"]));d=d.sort_values("parent_id").reset_index(drop=True)
require(len(d)==3774 and d.parent_id.is_unique,"primary roster")
R=recover(ROOT/"b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])["all_bat_range_cache.npz"]
require(sha(R)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range cache hash")
with np.load(io.BytesIO(R),allow_pickle=False) as ar:
    names=ar["names"];fam=ar["family"];gen=ar["genus"];M=np.unpackbits(ar["packed"],axis=1,count=51120)
require(len(names)==1141 and len(set(names))==1141 and M.shape==(1141,51120),"range roster")
cnt=M[:,d.parent_id.to_numpy(int)].T.astype(np.float64)
total=d.richness.to_numpy(int)
require(np.array_equal(cnt.sum(1),total),"primary richness replay")
strata=["A","Ar","G","S","unknown"]
strategy=d[["count_"+k for k in strata[:-1]]+["unknown_richness"]].to_numpy(float)
families=sorted(set(fam));fc=np.column_stack([cnt[:,fam==f].sum(1) for f in families])
for c in (strategy,fc):require(np.array_equal(c.sum(1),total),"partition count closure")
require(np.array_equal(strategy[:,:4].sum(1),d.known_richness),"known roster")
same(np.log1p(total),d.log_all_richness,"original outcome replay")
# All five regions admitted by original H2, not chosen by sign.
regs=b.support_regions(plan["h2"])
require(len(regs)==5,"original H2 support")
def selection():
    rows={}
    for arm,mask in [("all_five_regions",np.ones(len(d),bool)),("all_richness_ge5",total>=5),
       ("known_ge5",d.known_richness.to_numpy()>=5),
       ("known_ge5_coverage80",(d.known_richness.to_numpy()>=5)&(d.known_coverage.to_numpy()>=.8))]:
        a=d[mask&d.region.isin(regs).to_numpy()].copy()
        info=b.regime(a,b.DES,5)
        fit,q=b.combine_effect(a,info,"log_all_richness",5,False)
        rows[arm]={"mean_F":fit.get("mean_F"),"positive_regions":fit.get("positive_regions"),
                   "regions":{g:{"F":v.get("F"),"parents":v.get("n"),"status":v.get("status")} for g,v in fit["regions"].items()},
                   "support":{g:{k:v.get(k) for k in ["parents","status","reason","rank","design_columns","condition_number"]} for g,v in info.items() if g in regs}}
        if arm=="known_ge5_coverage80":
            same(fit["mean_F"],oldp["h1_matched_h2"]["mean_F"],"matched H2 coefficient replay")
            for r in regs:same(fit["regions"][r]["F"],oldp["h1_matched_h2"]["regions"][r]["F"],"matched regional replay")
    return rows
# One common total response SD; every component retained including zero abundance.
def allocate(count):
    q=np.divide(count,total[:,None],out=np.zeros_like(count,dtype=float),where=total[:,None]>0)
    return q*d.log_all_richness.to_numpy()[:,None]
Y=np.column_stack([d.log_all_richness.to_numpy(),allocate(strategy),allocate(fc)])
labels=["total"]+["strategy:"+x for x in strata]+["family:"+x for x in families]
a1=slice(1,6);a2=slice(6,len(labels))
def closure(y,msg):
    same(y[...,a1].sum(-1),y[...,0],msg+" strategy")
    same(y[...,a2].sum(-1),y[...,0],msg+" family")
closure(Y,"outcome")
def slope_and_boot(a,rows,cols):
    x=a[cols].to_numpy(float);y=Y[rows];w=b.weight(a,5);xm,xs=b.moments(x,w);ym,ys=b.moments(y[:,0],w)
    require(ys>1e-12 and (xs>1e-12).all(),"full design scales")
    X=(x-xm)/xs;YY=(y-w@y)/ys;A=np.c_[np.ones(len(a)),X];Aw=A*np.sqrt(w)[:,None]
    require(np.linalg.matrix_rank(Aw)==A.shape[1],"primary full rank")
    j=cols.index(b.F);co=np.linalg.lstsq(Aw,YY*np.sqrt(w)[:,None],rcond=None)[0][j+1];closure(co,"observed slope")
    bid,inv=np.unique(b.blocks(a,10),return_inverse=True)
    rng=np.random.default_rng(np.random.SeedSequence([b.SEED,b.REGIONS.index(a.region.iloc[0])]))
    counts=rng.multinomial(len(bid),np.full(len(bid),1/len(bid)),size=b.NBOOT)
    V=np.c_[np.ones(len(a)),X,YY]
    mats=np.stack([V[inv==k].T@(w[inv==k,None]*V[inv==k]) for k in range(len(bid))])
    zz=np.einsum("bi,ijk->bjk",counts,mats);zz=zz/zz[:,0,0,None,None]
    mu=zz[:,0,1:];cov=zz[:,1:,1:]-mu[:,:,None]*mu[:,None,:]
    nx=len(cols);xx=cov[:,:nx,:nx];xy=cov[:,:nx,nx:];sd=np.sqrt(np.maximum(np.diagonal(cov,axis1=1,axis2=2),0))
    boot=np.full((b.NBOOT,len(labels)),np.nan)
    for k in range(b.NBOOT):
        if np.any(sd[k,:nx+1]<=1e-12):continue
        eig=np.linalg.eigvalsh(xx[k]);tol=(max(len(a),nx+1)*np.finfo(float).eps)**2*max(1.,eig[-1])
        if eig[0]<=max(tol,eig[-1]*1e-13):
            wb=w*counts[k,inv];keep=wb>0;wb=wb[keep]/wb[keep].sum()
            xb=x[keep];yb=y[keep];bm,bs=b.moments(xb,wb);by,sy=b.moments(yb[:,0],wb)
            if sy<=1e-12 or np.any(bs<=1e-12):continue
            Ab=np.c_[np.ones(len(xb)),(xb-bm)/bs]*np.sqrt(wb)[:,None]
            if np.linalg.matrix_rank(Ab)!=Ab.shape[1]:continue
            boot[k]=np.linalg.lstsq(Ab,(yb-wb@yb)/sy*np.sqrt(wb)[:,None],rcond=None)[0][j+1]
            continue
        try:boot[k]=np.linalg.solve(xx[k],xy[k])[j]*sd[k,j]/sd[k,nx]
        except np.linalg.LinAlgError:continue
    valid=np.isfinite(boot[:,0]);closure(boot[valid],"bootstrap slope")
    return co,boot
def compositional(a,rows,cols):
    mask=total[rows]>0;aa=a[mask].copy();rr=rows[mask];w=b.weight(aa,5)
    cols=list(cols)+["log_all_richness"]
    info=b.clean(aa,cols,w,required=(b.F,))
    if info["status"]!="PASS":return {"status":"STOP","design":info}
    cols=info["columns"];x=aa[cols].to_numpy(float);mu,sd=b.moments(x,w)
    A=np.c_[np.ones(len(aa)),(x-mu)/sd]*np.sqrt(w)[:,None]
    V=np.column_stack([strategy[rr]/total[rr,None],fc[rr]/total[rr,None]])
    coef=np.linalg.lstsq(A,V*np.sqrt(w)[:,None],rcond=None)[0][cols.index(b.F)+1]
    same(coef[:5].sum(),0,"strategy share closure");same(coef[5:].sum(),0,"family share closure")
    return {"status":"PASS","parents":len(aa),"raw_share_change_per_F_sd":dict(zip(labels[1:],coef.tolist()))}
regional={};boot=[];coefs=[];shares={}
for r in b.support_regions(plan["h1"]):
    rows=np.flatnonzero(d.region.to_numpy()==r);a=d.iloc[rows].copy()
    info=plan["h1"][r]
    require(sorted(a.parent_id.to_list())==sorted(info["parent_ids"]),"regional frozen support")
    co,q=slope_and_boot(a,rows,info["columns"]);same(co[0],oldp["h1"]["regions"][r]["F"],"original regional effect")
    boot.append(q);coefs.append(co)
    regional[r]={k:{"F":float(v),**percentile(q[:,j])} for j,(k,v) in enumerate(zip(labels,co))}
    shares[r]=compositional(a,rows,info["columns"])
q=np.mean(np.stack(boot),axis=0);mean=np.mean(coefs,axis=0)
closure(mean,"mean slope");same(mean[0],oldp["h1"]["mean_F"],"original mean effect")
saved=pd.read_csv(io.BytesIO(z["primary_h1_bootstrap.csv"])).slope.to_numpy()
same(q[:,0],saved,"original primary bootstrap replay",1e-7)
summary={k:{"F":float(v),**percentile(q[:,j]),"positive_regions":int(sum(a[j]>0 for a in coefs))} for j,(k,v) in enumerate(zip(labels,mean))}
report={"stage":"B58C exploratory, same data, post-outcome","original_primary_supported":False,
        "selection":selection(),"additive":summary,"regional":regional,"conditional_shares":shares,
        "closure_max_abs":float(max(abs(mean[a1].sum()-mean[0]),abs(mean[a2].sum()-mean[0]))),
        "original_bootstrap_replayed":True,"notes":"Allocated log-richness contributions use common total response SD; not separately standardized family effects or causal mediation. All original families and unknown included."}
(OUT/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
pd.DataFrame(q,columns=labels).to_csv(OUT/"bootstrap_draws.csv",index=False)
print("B58C_SELECTION",json.dumps(report["selection"],separators=(",",":")),flush=True)
print("B58C_ADDITIVE",json.dumps(summary,separators=(",",":")),flush=True)
print("B58C_REGION_STRATEGY",json.dumps({r:{k:v for k,v in x.items() if k=="total" or k.startswith("strategy:")} for r,x in regional.items()},separators=(",",":")),flush=True)
print("B58C_SHARE",json.dumps({r:{k:v for k,v in x.get("raw_share_change_per_F_sd",{}).items() if k.startswith("strategy:")} for r,x in shares.items()},separators=(",",":")),flush=True)
print("B58C_AUDIT",json.dumps({"closure":report["closure_max_abs"],"original_bootstrap_replayed":True,"families":len(families)}),flush=True)
