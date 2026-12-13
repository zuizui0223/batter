"""G23 fixed layered count and allocation decomposition."""
import sys,json,hashlib,itertools
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import gammaln,betaln,digamma,expit
from scipy.optimize import minimize
env,bat,traits=[pd.read_csv(x) for x in sys.argv[1:4]]
out=Path(sys.argv[4]);out.mkdir(exist_ok=True)
assert len(env)==40 and len(bat)==680 and env.n_traps.eq(1).all()
assert not env.duplicated(["plot","layer"]).any()
assert not bat.duplicated(["plot","layer","taxon"]).any()
assert bat.passes.sum()==1301 and env.Total_individuals.sum()==1123
assert (bat.passes>=0).all() and (bat.passes%1==0).all()
assert (env[["moths","flies","Total_individuals"]]>=0).all().all()
assert (env.moths+env.flies<=env.Total_individuals).all()
plots=sorted(env["plot"].unique())
assert len(plots)==20 and set(env.layer)=={"ground","canopy"}
ec=["Mean_tree_height_m","Mean_basal_area_m2_ha","Mean_DBH_cm"]
assert env.groupby("plot")[ec].nunique().eq(1).all().all()
L=env[env.layer=="ground"].set_index("plot").loc[plots];U=env[env.layer=="canopy"].set_index("plot").loc[plots]
names=sorted(bat.taxon.unique());assert len(names)==17
exact=sorted(bat.loc[bat.exact_species.astype(str).str.lower()=="true","taxon"].unique());assert len(exact)==10
B=bat.pivot(index="plot",columns=["layer","taxon"],values="passes").loc[plots]
low=B["ground"][names].to_numpy(float);high=B["canopy"][names].to_numpy(float);assert np.isfinite(low+high).all()
focal=["Barbastella barbastellus","Pipistrellus pipistrellus"];fi=[names.index(x) for x in focal]
assert (low[:,fi]+high[:,fi]).sum(axis=0).tolist()==[266,385]
group=np.array(["|".join(map(str,x)) for x in L[ec].to_numpy()]);assert len(set(group))==11
E=np.column_stack([L[ec],(L.open_sky_pct+U.open_sky_pct)/2,U.open_sky_pct-L.open_sky_pct])
Q=np.log1p(L.Total_individuals.to_numpy()+U.Total_individuals.to_numpy())[:,None]
P=np.log((U.Total_individuals.to_numpy()+.5)/(L.Total_individuals.to_numpy()+.5))[:,None]
al=np.log((L.moths+.5)/(L.flies+.5));au=np.log((U.moths+.5)/(U.flies+.5))
R=np.column_stack([(al+au)/2,au-al])
design={"P0":np.empty((20,0)),"E":E,"Q":np.column_stack([E,Q]),"L":np.column_stack([E,Q,P]),"R":np.column_stack([E,Q,P,R])}
models=list(design);audit={"checks":0,"max_error":0.,"fits":0,"max_gradient":0.}
def eq(a,b,tol=1e-8):
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape
    e=float(np.max(abs(a-b))) if a.size else 0.
    audit["checks"]+=a.size;audit["max_error"]=max(e,audit["max_error"])
    assert e<tol,e
def llg(kind,eta,y,n,k):
    if kind=="NB":
        mu=np.exp(eta)
        return gammaln(y+k)-gammaln(k)-gammaln(y+1)+k*(np.log(k)-np.log(k+mu))+y*(eta-np.log(k+mu)),y-(k+y)*mu/(k+mu)
    p=np.clip(expit(eta),1e-12,1-1e-12);a=k*p;b=k*(1-p)
    ll=gammaln(n+1)-gammaln(y+1)-gammaln(n-y+1)+betaln(y+a,n-y+b)-betaln(a,b)
    g=k*p*(1-p)*(digamma(y+a)-digamma(a)-digamma(n-y+b)+digamma(b))
    return ll,g
def fit(kind,X,tr,te,y,n,k):
    keep=tr if kind=="NB" else tr[n[tr]>0]
    assert len(keep)>0
    A=X[tr];m=A.mean(0);sd=A.std(0);use=sd>1e-10
    X=np.column_stack([np.ones(len(X)),(X[:,use]-m[use])/sd[use]])
    x=X[keep];Y=y[keep];N=n[keep];b=np.zeros(x.shape[1])
    b[0]=np.log((Y.sum()+.5)/len(Y)) if kind=="NB" else np.log((Y.sum()+.5)/(N.sum()-Y.sum()+.5))
    def obj(v):
        ll,g=llg(kind,x@v,Y,N,k);gr=-(x.T@g);gr[1:]+=5*v[1:]
        return float((-ll.sum()+2.5*np.sum(v[1:]**2))/len(Y)),gr/len(Y)
    if audit["fits"]<12:
        g=obj(b)[1];fd=np.array([(obj(b+np.eye(len(b))[i]*1e-5)[0]-obj(b-np.eye(len(b))[i]*1e-5)[0])/2e-5 for i in range(len(b))]);eq(g,fd,tol=1e-5)
    z=minimize(obj,b,jac=True,method="L-BFGS-B",options={"maxiter":1000,"ftol":1e-13,"gtol":1e-9})
    g=float(np.max(abs(obj(z.x)[1])));audit["fits"]+=1;audit["max_gradient"]=max(audit["max_gradient"],g);assert g<1e-5,(g,z.message)
    pred=X[te]@z.x;ll,_=llg(kind,pred,y[te],n[te],k)
    if kind=="BB":eq(ll[n[te]==0],np.zeros(sum(n[te]==0)))
    return -ll
def compare(a,b):
    g=np.array(a)-np.array(b)
    return {"gain":float(g.mean()),"wins":int((g>1e-10).sum()),"delete_min":float(min(np.delete(g,i).mean() for i in range(len(g))))}
def run(labels,k1,k2):
    spec={}
    for name,ix in [("all",list(range(len(names)))),("exact",[names.index(t) for t in exact]),("focal",fi)]:
        n=(low[:,ix]+high[:,ix]).sum(1);u=high[:,ix].sum(1)
        spec[name+"_N"]=("NB",n,n,k1);spec[name+"_U"]=("BB",u,n,k2)
    n=(low[:,fi]+high[:,fi]).sum(1);a=low[:,fi[0]]+high[:,fi[0]];b=n-a
    spec["mix"]=("BB",a,n,k2);spec["barb_U"]=("BB",high[:,fi[0]],a,k2);spec["pip_U"]=("BB",high[:,fi[1]],b,k2)
    rows=[]
    for g in sorted(set(labels)):
        tr=np.flatnonzero(labels!=g);te=np.flatnonzero(labels==g)
        r={"group":str(g),"plots":[plots[i] for i in te],"loss":{}}
        for part,(kind,y,n,k) in spec.items():
            r["loss"][part]={m:float(fit(kind,X,tr,te,y,n,k).mean()) for m,X in design.items()}
        for part,parts in [("within",["barb_U","pip_U"]),("joint",["focal_N","mix","barb_U","pip_U"]),("all_joint",["all_N","all_U"]),("exact_joint",["exact_N","exact_U"])]:
            r["loss"][part]={m:sum(r["loss"][p][m] for p in parts) for m in models}
        rows.append(r)
    res={"groups":len(rows),"folds":rows,"loss":{},"comparison":{}}
    for part in rows[0]["loss"]:
        res["loss"][part]={m:float(np.mean([r["loss"][part][m] for r in rows])) for m in models}
        res["comparison"][part]={b+"_"+m:compare([r["loss"][part][b] for r in rows],[r["loss"][part][m] for r in rows]) for b,m in [("P0","E"),("E","Q"),("Q","L"),("L","R"),("E","R"),("P0","R")]}
    return res
T=traits.set_index("species")
traitnames=[];traitvals=[]
for t in exact:
    key=t.lower().replace(" ","_")
    if key not in T.index:continue
    v=T.loc[key];assert not isinstance(v,pd.DataFrame)
    if str(v.flag).lower()=="false" and pd.notna(v.AR) and pd.notna(v.PF) and v.AR>0 and v.PF>0:
        traitnames.append(t);traitvals.append([v.AR,v.PF])
assert len(traitnames)==6
x=np.log(np.array(traitvals));x=(x-x.mean(0))/x.std(0);ti=[names.index(t) for t in traitnames]
N=low[:,ti]+high[:,ti];H=high[:,ti]
def F(p,q,x):
    m=p@q;xc=x-p@x;v=p@(xc*xc);cov=p@((q-m)*xc)
    if m<=1e-14 or m>=1-1e-14 or v<1e-14:return 0.
    val=float(cov*cov/(m*(1-m)*v));assert -1e-9<=val<=1+1e-9,val
    return val
def geometry(cut,omitplot=None,omittaxon=None):
    rows=[]
    for a,b in itertools.combinations(range(len(plots)),2):
        if omitplot in (plots[a],plots[b]):continue
        k=np.flatnonzero((N[a]>=cut)&(N[b]>=cut)&np.array([t!=omittaxon for t in traitnames]))
        if len(k)<3:continue
        pa=N[a,k]/N[a,k].sum();pb=N[b,k]/N[b,k].sum();qa=H[a,k]/N[a,k];qb=H[b,k]/N[b,k];w=np.ones(len(k))/len(k)
        row={"a":plots[a],"b":plots[b],"taxa":[traitnames[i] for i in k],"axis":{}}
        for j,axis in enumerate(["AR","PF"]):
            v=x[k,j];aa=F(pa,qa,v);bb=F(pb,qb,v);ab=F(pa,qb,v);ba=F(pb,qa,v)
            p=.5*((ba-aa)+(bb-ab));q=.5*((ab-aa)+(bb-ba));eq(bb-aa,p+q)
            row["axis"][axis]={"Fa":aa,"Fb":bb,"delta":bb-aa,"p_term":p,"q_term":q,"equal_p_delta":F(w,qb,v)-F(w,qa,v)}
        rows.append(row)
    if not rows:return {"pairs":0}
    a={}
    for axis in ["AR","PF"]:
        z=[r["axis"][axis] for r in rows];p=sum(abs(v["p_term"]) for v in z);q=sum(abs(v["q_term"]) for v in z)
        a[axis]={"mean_abs_delta":float(np.mean([abs(v["delta"]) for v in z])),"mean_abs_p":p/len(z),"mean_abs_q":q/len(z),"q_abs_share":q/(p+q) if p+q>0 else None,"mean_abs_equal_p_delta":float(np.mean([abs(v["equal_p_delta"]) for v in z]))}
    return {"pairs":len(rows),"plots":len(set(t for r in rows for t in [r["a"],r["b"]])),"taxa":len(set(t for r in rows for t in r["taxa"])),"summary":a,"rows":rows}
g=geometry(1);strict=geometry(5);assert g["pairs"]==13 and strict["pairs"]==0
g["omitplot"]={p:{k:v for k,v in geometry(1,omitplot=p).items() if k!="rows"} for p in plots}
g["omittaxon"]={t:{k:v for k,v in geometry(1,omittaxon=t).items() if k!="rows"} for t in traitnames}
result={"source":{"plots":20,"descriptor_groups":11,"all_passes":1301,"exact_passes":int((low[:,[names.index(t) for t in exact]]+high[:,[names.index(t) for t in exact]]).sum()),"focal_passes":651,"insects":1123,"trait_names":traitnames,"nominal_effort_only":True},"arms":{},"geometry":{"primary":g,"strict":strict}}
for label,labels in [("descriptor",group),("plot",np.array(plots))]:
    for k1,k2 in [(2,4),(1,2),(4,8)]:result["arms"][label+"_"+str(k1)]=run(labels,k1,k2)
result["audit"]=audit
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("G23_SOURCE="+json.dumps({"source":result["source"],"audit":audit,"result_sha256":hashlib.sha256((out/"result.json").read_bytes()).hexdigest(),"geometry":result["geometry"]},separators=(",",":"),allow_nan=False))
for k,v in result["arms"].items():
    slim={**v} if k in ["descriptor_2","plot_2"] else {j:v[j] for j in ["groups","loss","comparison"]}
    print("G23_ARM="+json.dumps({"id":k,**slim},separators=(",",":"),allow_nan=False))
