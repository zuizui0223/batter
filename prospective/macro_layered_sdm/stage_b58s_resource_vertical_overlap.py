"""B58S conditional resource × two-band overlap envelopes; no fitted heights."""
import hashlib,io,json,sys,zipfile,itertools,functools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import linprog
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def recover(f,pin,ns):
    raw=(ROOT/f).read_bytes();req(sha(raw)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,f+" CRC");out={}
        for n in ns:
            h=[x for x in z.namelist() if x.endswith(n)];req(len(h)==1,n+" unique");out[n]=z.read(h[0])
        return out
def csv(x,**kw):return pd.read_csv(io.BytesIO(x),**kw)
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def close(a,b,m,tol=1e-9):req(np.allclose(a,b,rtol=tol,atol=tol),m)
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
arms=["primary","min3","min10","equal_pair","current","fixed14","nectar_secondary"]
R=recover("b58r.zip","e1bfbf37db508e7db1f975a7d28bd8bcea2ccea36373674edc6818487ff887b7",["result.json"]+[a+s for a in arms for s in ["_pair_area_resources.csv","_external_list_support.csv"]])
D=recover("b58r_readout.zip","e2b3228e852d8b2221fd48f902e75ba247ed32108c1424a32c6400dd7461ff1e",["result.json"])
F=recover("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["plant_native_areas.csv","plant_current_areas.csv"])
V=recover("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
old=json.loads(R["result.json"]);readout=json.loads(D["result.json"])
req(all(old["arms"][a]["status"]=="SUPPORT_STOP" for a in arms),"original support stop preserved")
presence={}
for k in ["native","current"]:
    d=csv(F["plant_"+k+"_areas.csv"],dtype=str,keep_default_na=False)
    req(not d.duplicated(["accepted_id","area"]).any(),"unique plant-area")
    presence[k]={p:set(q.area) for p,q in d.groupby("accepted_id")}
req(all(v<=presence["current"].get(k,set()) for k,v in presence["native"].items()),"native subset")
v=csv(V["fine_trait_mapping.csv"]);v["name"]=v.species.map(norm)
req(v.name.is_unique and len(v)==1141,"wing source roster")
ok=np.isfinite(v[["AR","WL_N_m2"]]).all(1)&(v[["AR","WL_N_m2"]]>0).all(1)
v=v[ok].copy().sort_values("name")
req(len(v)==264,"complete wing roster")
z=np.log(v[["AR","WL_N_m2"]].to_numpy(float));mu=z.mean(0);sd=z.std(0)
sc=json.loads(V["result.json"])["source"]["scales"]["physical"];close(mu,sc["mean_log"],"source scale mean");close(sd,sc["sd_log"],"source scale SD")
z=(z-mu)/sd;wing=dict(zip(v.name,z))
def weights(d,eq=False):
    d=d.reset_index(drop=True);w=np.zeros(len(d))
    for g,q in d.groupby("group"):
        for a,r in q.groupby("area"):
            u=np.ones(len(r)) if eq else r.co_parent_count.to_numpy(float)
            w[r.index]=u/u.sum()/q.area.nunique()/d.group.nunique()
    req(abs(w.sum()-1)<1e-12,"weights");return w
def dist_interval(lo,hi,a,b):return max(0.,a-hi,lo-b)
def overlap(x,y,a,b):return float(np.sum(np.minimum(x,y)+np.minimum(a-x,b-y)))
def vertices(c,a,l,h):
    # Sorted extreme configurations of bounded equal-capacity cube.
    tol=1e-11;out=[]
    for k in range(c+1):
        if l-tol<=k*a<=h+tol:out.append(np.r_[np.zeros(c-k),np.full(k,a)])
    for t in [l,h]:
        k=int(np.floor(t/a+tol));frac=t-k*a
        if tol<frac<a-tol and 0<=k<c:
            out.append(np.r_[np.zeros(c-k-1),frac,np.full(k,a)])
    req(len(out)>0,"vertex configurations");return out
@functools.lru_cache(maxsize=None)
def bounds(n,m,c,la,ha,lb,hb):
    req(n>0 and m>0 and 0<=c<=min(n,m) and 0<=la<=ha<=1 and 0<=lb<=hb<=1,"valid overlap parameters")
    if c==0:return (0.,0.,0.,0.)
    if n<m:n,m,la,ha,lb,hb=m,n,lb,hb,la,ha
    a=1/n;b=1/m;H=c*a
    lx=max(0.,la-(n-c)*a);hx=min(c*a,ha)
    ly=max(0.,lb-(m-c)*b);hy=min(c*b,hb)
    req(lx<=hx+1e-12 and ly<=hy+1e-12,"feasible shared margins")
    fx=vertices(c,a,lx,hx);fy=vertices(c,b,ly,hy)
    low=min(overlap(x,y[::-1],a,b) for x in fx for y in fy)
    high=H-dist_interval(lx-hy,hx-ly,-c*(b-a),0.)
    d0=a*la-b*hb;d1=a*ha-b*lb
    seph=H-c*dist_interval(d0,d1,-(b-a),0.)
    sepl=H-c*max(dist_interval(d0,d0,-(b-a),0.),dist_interval(d1,d1,-(b-a),0.))
    ans=np.array([low,high,sepl,seph]);req(np.isfinite(ans).all() and ans.min()>=-1e-10 and ans.max()<=H+1e-10,"bounds in support")
    req(low<=sepl+1e-10 and high>=seph-1e-10 and sepl<=seph+1e-10 and low<=high+1e-10,"nested flexible/separable")
    return tuple(np.clip(ans,0,H))
def independent_max(n,m,c,la,ha,lb,hb):
    # LP with explicit two mass allocations and upper/lower common overlap slack.
    if not c:return 0.
    a=1/n;b=1/m
    l=max(0.,la-(n-c)*a);h=min(c*a,ha);ll=max(0.,lb-(m-c)*b);hh=min(c*b,hb)
    A=[];B=[]
    for start,lo,hi in [(0,l,h),(c,ll,hh)]:
        r=np.zeros(4*c);r[start:start+c]=1.;A.extend([r,-r]);B.extend([hi,-lo])
    for j in range(c):
        for k,w in [(j,a),(c+j,b)]:
            r=np.zeros(4*c);r[2*c+j]=1;r[k]=-1;A.append(r);B.append(0.)
            r=np.zeros(4*c);r[3*c+j]=1;r[k]=1;A.append(r);B.append(w)
    q=linprog(np.r_[np.zeros(2*c),-np.ones(2*c)],A_ub=A,b_ub=B,bounds=[(0,a)]*c+[(0,b)]*c+[(0,None)]*(2*c),method="highs")
    req(q.success,"independent LP")
    return -q.fun
def brute_min(n,m,c,la,ha,lb,hb):
    # Independent enumerate ALL box vertices including coordinate-specific partials.
    a=1/n;b=1/m
    def vv(k,cap,l,h):
        ans=[]
        for s in itertools.product([0.,cap],repeat=k):
            if l-1e-10<=sum(s)<=h+1e-10:ans.append(np.array(s))
        for j in range(k):
            for s in itertools.product([0.,cap],repeat=k-1):
                for t in [l,h]:
                    v=t-sum(s)
                    if -1e-10<=v<=cap+1e-10:ans.append(np.insert(np.array(s),j,np.clip(v,0,cap)))
        return ans
    if not c:return 0.
    xx=vv(c,a,max(0,la-(n-c)*a),min(c*a,ha));yy=vv(c,b,max(0,lb-(m-c)*b),min(c*b,hb))
    req(len(xx)>0 and len(yy)>0,"enumeration feasible")
    return min(overlap(x,y,a,b) for x in xx for y in yy)
rng=np.random.default_rng(20261206);err={"LP_max":0.,"vertex_min":0.,"unrestricted":0.,"K1":0.};checks=0
for i in range(180):
    n,m=map(int,rng.integers(1,8,2));c=int(rng.integers(0,min(n,m)+1));la,ha=sorted(rng.random(2));lb,hb=sorted(rng.random(2))
    if i%5==0:ha=la;hb=lb
    l,h,sl,sh=bounds(n,m,c,la,ha,lb,hb)
    err["LP_max"]=max(err["LP_max"],abs(h-independent_max(n,m,c,la,ha,lb,hb)));checks+=1
    if c<=4:err["vertex_min"]=max(err["vertex_min"],abs(l-brute_min(n,m,c,la,ha,lb,hb)));checks+=1
    x=bounds(n,m,c,0.,1.,0.,1.);err["unrestricted"]=max(err["unrestricted"],abs(x[0]),abs(x[1]-c/max(n,m)));checks+=1
    q=bounds(n,m,c,la,la,lb,lb)
    exact=c*(min(la/n,lb/m)+min((1-la)/n,(1-lb)/m))
    err["K1"]=max(err["K1"],abs(q[2]-exact),abs(q[3]-exact));checks+=1
req(max(err.values())<1e-9,"independent numerical checks")
print("B58S_AUDIT",dump({"checks":checks,"max_error":err}),flush=True)
def support(d):
    return {"rows":len(d),"bats":len(set(d.a)|set(d.b)),"pairs":d[["a","b"]].drop_duplicates().shape[0],"areas":d.area.nunique(),"groups":d.group.nunique()}
def summarize(d,vals,w):
    v=np.asarray(vals,float);h=d.horizontal_overlap.to_numpy(float)
    r={"mean_flexible_lower":float(w@v[:,0]),"mean_flexible_upper":float(w@v[:,1]),
       "mean_separable_lower":float(w@v[:,2]),"mean_separable_upper":float(w@v[:,3]),
       "horizontal_overlap":float(w@h),"zero_feasible":float(w@(v[:,0]<1e-12)),
       "flexible_width":float(w@(v[:,1]-v[:,0])),"separable_width":float(w@(v[:,3]-v[:,2])),
       "zero_upper":float(w@(v[:,1]<1e-12))}
    if w@h>0:r["upper_fraction_of_horizontal"]=r["mean_flexible_upper"]/r["horizontal_overlap"]
    return r
out={"stage":"B58S conditional overlap envelopes","calibrated":False,"B58R_primary_support_stop":True,
     "audit":{"checks":checks,"max_error":err},"arms":{}}
for arm in arms:
    d=csv(R[arm+"_pair_area_resources.csv"],dtype={"area":str,"group":str},keep_default_na=False)
    a=csv(R[arm+"_external_list_support.csv"],dtype={"group":str},keep_default_na=False)
    ids={(r.group,r.bat):set(r.ids.split("|")) for r in a.itertuples() if r.admitted}
    req(len(d)==old["arms"][arm]["support"]["pair_area_rows"],"original row count")
    pr=presence["current" if arm=="current" else "native"]
    for r in d.itertuples():
        s,t=ids[r.group,r.a],ids[r.group,r.b]
        aa={p for p in s if r.area in pr[p]};bb={p for p in t if r.area in pr[p]}
        req((len(s),len(t),len(aa),len(bb),len(aa&bb),len(aa|bb))==(r.a_list,r.b_list,r.a_native_present,r.b_native_present,r.shared_present,r.union_present),"exact resource identities")
    w0=weights(d,arm=="equal_pair")
    both=d.both_nonempty.to_numpy(bool);cov=float(w0@both)
    dd=d[both].reset_index(drop=True).copy();w=w0[both]/cov
    req(len(dd)==readout["arms"][arm]["both_rows"],"both denominator")
    close(w@(dd.shared_present==0),readout["arms"][arm]["regional_zero_weight"],"original zero")
    n=dd.a_native_present.to_numpy(int);m=dd.b_native_present.to_numpy(int);c=dd.shared_present.to_numpy(int)
    hh=c/np.maximum(n,m);dd["horizontal_overlap"]=hh;dd["original_conditional_weight"]=w
    dd["unconstrained_lower"]=0.;dd["unconstrained_upper"]=hh
    ans={"support":support(dd),"excluded_not_both":len(d)-len(dd),"original_mass_both":cov,
         "horizontal_reference_overlap":float(w@hh),"arbitrary_weight_upper":float(w@(c>0)),
         "unconstrained_equal_partner_interval":[0.,float(w@hh)],"conditional_zero_shared":float(w@(c==0)),
         "unconstrained_groups":{},"balanced_scenarios":{}}
    for g,q in dd.groupby("group"):
        ww=w[q.index]/w[q.index].sum();ans["unconstrained_groups"][g]={**support(q),"horizontal_overlap":float(ww@q.horizontal_overlap),"zero_shared":float(ww@(q.shared_present==0))}
    for name,qa,qb in [("balanced",.5,.5),("both_low",.25,.25),("both_high",.75,.75),("opposite_a_low",.25,.75),("opposite_b_low",.75,.25)]:
        vals=np.array([bounds(int(x),int(y),int(k),qa,qa,qb,qb) for x,y,k in zip(n,m,c)])
        ans["balanced_scenarios"][name]=summarize(dd,vals,w)
        for j,k in enumerate(["flexible_lower","flexible_upper","separable_lower","separable_upper"]):dd[name+"_"+k]=vals[:,j]
    close(dd.balanced_flexible_upper,hh,"balanced maximum reaches horizontal")
    dd.to_csv(OUT/(arm+"_pair_bounds.csv"),index=False)
    # Exact common wing support for every hypothetical tilt and K.
    wmask=dd.a.isin(wing)&dd.b.isin(wing);t=dd[wmask].reset_index(drop=True).copy()
    ans["wing_support"]={**support(t),"original_weight_mass":float(w@wmask),
        "horizontal_overlap_mass_covered":float(w[wmask]@hh[wmask]/(w@hh)) if w@hh>0 else None}
    if len(t):
        ww=w[wmask]/w[wmask].sum();t["conditional_wing_weight"]=ww
        a=np.stack([wing[x] for x in t.a]);b=np.stack([wing[x] for x in t.b])
        n0=t.a_native_present.to_numpy(int);m0=t.b_native_present.to_numpy(int);c0=t.shared_present.to_numpy(int)
        ans["wing_scope"]="LIMITED_DESCRIPTIVE" if ans["wing_support"]["bats"]<10 or ans["wing_support"]["groups"]<4 else "SCENARIO_ONLY"
        ans["wing_scenarios"]={};rows=[]
        for nm,axis,beta in [("WL",1,1.),("weak_WL",1,.5),("reverse_WL",1,-1.),("AR",0,1.),("null",1,0.)]:
            z1=a[:,axis]*beta;z2=b[:,axis]*beta;prior=None;ans["wing_scenarios"][nm]={}
            for K in [1.,1.25,1.5,2.,3.,4.]:
                qlo1=expit(z1-np.log(K));qhi1=expit(z1+np.log(K));qlo2=expit(z2-np.log(K));qhi2=expit(z2+np.log(K))
                vv=np.array([bounds(int(x),int(y),int(k),float(l),float(h),float(ll),float(hh)) for x,y,k,l,h,ll,hh in zip(n0,m0,c0,qlo1,qhi1,qlo2,qhi2)])
                if prior is not None:req(np.all(vv[:,[0,2]]<=prior[:,[0,2]]+1e-10) and np.all(vv[:,[1,3]]>=prior[:,[1,3]]-1e-10),"K nesting")
                prior=vv
                if K==1:close(vv[:,2],vv[:,3],"separable K1 collapse")
                ans["wing_scenarios"][nm][str(K)]=summarize(t,vv,ww)
                rows.append(pd.DataFrame({"area":t.area,"group":t.group,"a":t.a,"b":t.b,"scenario":nm,"K":K,"q_a_lower":qlo1,"q_a_upper":qhi1,"q_b_lower":qlo2,"q_b_upper":qhi2,
                    "flexible_lower":vv[:,0],"flexible_upper":vv[:,1],"separable_lower":vv[:,2],"separable_upper":vv[:,3],"weight":ww}))
        pd.concat(rows,ignore_index=True).to_csv(OUT/(arm+"_wing_scenarios.csv.gz"),index=False,compression={"method":"gzip","mtime":0})
    out["arms"][arm]=ans
    print("B58S_ARM",arm,dump({k:v for k,v in ans.items() if k!="wing_scenarios"}),flush=True)
    if "wing_scenarios" in ans:
        print("B58S_WING",arm,dump({k:{kk:q for kk,q in v.items() if kk in ["1.0","2.0","4.0"]} for k,v in ans["wing_scenarios"].items()}),flush=True)
    (OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
print("B58S_DONE",flush=True)
