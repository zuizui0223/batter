"""Conditional-margin cycle heat-bath diagnostic; not a fitted SDM."""
from pathlib import Path
import argparse,hashlib,importlib.util,json
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import gammaln,betaln,expit
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("pool",HERE.parent/"vertical_fd_pool_decomposition/analysis.py")
pool=importlib.util.module_from_spec(spec);spec.loader.exec_module(pool)
BURN=10000;THIN=25;DRAWS=1200;CHAINS=4
KEY=["scope","step","weight","model","metric","a","b"]
NUM=["f_a","f_b","delta","M","W","V","shared_fraction"]
STATS=["cancel","delta_abs","M_abs","V_abs","opposition"]
def require(ok,msg):
    if not ok:raise RuntimeError(msg)
def seed(*x):
    return int.from_bytes(hashlib.sha256("|".join(map(str,(20261207,)+x)).encode()).digest()[:8],"little")
def inputs(method,minimum):
    names,D,plant,_=pool.load_traits();lookup={s:i for i,s in enumerate(names)}
    old=pd.read_csv("prior-pool/observed_pairs.csv",keep_default_na=False)
    replay,_,_=pool.observed(D,plant,lookup)
    check=old.merge(replay,on=KEY,suffixes=("_old","_new"),validate="one_to_one")
    require(len(check)==len(old)==len(replay)==323,"prior row coverage")
    error=max(float(np.max(np.abs(check[k+"_old"]-check[k+"_new"]))) for k in NUM)
    require(error<1e-10,"prior observed decomposition replay")
    a=pd.read_csv(pool.SRC/"field_inventory.csv")
    for c in ["records","low","high","effort_ratio"]:a[c]=pd.to_numeric(a[c],errors="raise")
    a=a[(a.method==method)&(~a.forest.str.lower().str.contains("pedras"))&a.tree_match.astype(str).str.lower().eq("true")&(a.effort_ratio>0)&(a.records>=minimum)].dropna(subset=["records","low","high","effort_ratio"]).copy()
    a=a[a.species.isin(lookup)]
    a=a[a.groupby(["forest","condition"]).species.transform("nunique")>=2].sort_values(["forest","condition","species"]).reset_index(drop=True)
    require(not a.duplicated(["forest","condition","species"]).any(),"duplicate observation")
    for c in ["records","low","high"]:require(np.all(a[c]>=0) and np.all(a[c]==np.floor(a[c])),"integer counts")
    require(np.array_equal(a.low+a.high,a.records),"count sum")
    require(a.groupby(["forest","condition"]).effort_ratio.nunique().eq(1).all(),"panel effort not constant")
    a["panel"]=a.forest+"|"+a.condition
    a["sid"]=pd.factorize(a.species,sort=True)[0]
    a["pid"]=pd.factorize(a.panel,sort=True)[0]
    return a,old[(old.model==method)&(old.step==minimum)].copy(),lookup,D,plant,error
def logweights(n,k,s,p,e,rho):
    out=[];fitinfo={}
    if rho>0:
        ns=int(s.max())+1;npan=int(p.max())+1
        X=np.column_stack([np.ones(len(n)),np.eye(ns)[s],np.eye(npan)[p]])
        w=np.minimum(n,30).astype(float);w/=w.sum();y=k/n
        off=np.log(e);pen=np.r_[0.,np.full(X.shape[1]-1,.01)]
        def fun(b):
            eta=X@b+off
            return float(w@(np.logaddexp(0,eta)-y*eta)+.5*np.sum(pen*b*b)),X.T@(w*(expit(eta)-y))+pen*b
        sol=minimize(fun,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-9,"maxiter":2000})
        grad=float(np.max(abs(fun(sol.x)[1])))
        require(grad<1e-6,"working additive model did not converge")
        pp=np.clip(expit(X@sol.x+off),1e-9,1-1e-9)
        fitinfo={"gradient_max":grad,"optimizer_success":bool(sol.success),"p_min":float(pp.min()),"p_max":float(pp.max()),"ridge":.01}
    for i,nn in enumerate(n):
        v=np.arange(nn+1,dtype=float)
        z=gammaln(nn+1)-gammaln(v+1)-gammaln(nn-v+1)
        if rho>0:
            t=1/rho-1;aa=pp[i]*t;bb=(1-pp[i])*t
            z+=betaln(v+aa,nn-v+bb)-betaln(aa,bb)
        require(np.isfinite(z).all(),"nonfinite conditional weights")
        out.append(z)
    return out,fitinfo
def graph(s,p):
    ns=int(s.max())+1;nv=ns+int(p.max())+1
    edges={(int(i),int(j)+ns):k for k,(i,j) in enumerate(zip(s,p))}
    require(len(edges)==len(s),"nonunique mask")
    adj=[{} for _ in range(nv)]
    for (i,j),k in edges.items():adj[i][j]=k;adj[j][i]=k
    core=set(range(nv))
    queue=[i for i in core if len(adj[i])<2]
    while queue:
        i=queue.pop()
        if i not in core:continue
        core.remove(i)
        for j in list(adj[i]):
            adj[j].pop(i)
            if len(adj[j])<2:queue.append(j)
        adj[i].clear()
    four=[]
    for i,j in combinations(sorted(v for v in core if v<ns),2):
        shared=sorted(set(adj[i])&set(adj[j]))
        for u,v in combinations(shared,2):
            four.append(np.array([adj[i][u],adj[u][j],adj[j][v],adj[v][i]],int))
    links={i:tuple(sorted(adj[i].items())) for i in sorted(core)}
    core_edges=set(k for z in links.values() for _,k in z)
    require(bool(links) and bool(four),"no cycle support")
    return links,four,core_edges
def random_cycle(links,rng,vertices):
    v=int(vertices[rng.integers(len(vertices))]);path=[v];edge=[];seen={v:0};prev=-1
    while True:
        opts=links[v]
        if prev!=-1:
            opts=[q for q in opts if q[0]!=prev]
        nxt,ix=opts[rng.integers(len(opts))]
        edge.append(ix)
        if nxt in seen:
            z=np.array(edge[seen[nxt]:],int);require(len(z)>=4 and len(z)%2==0 and len(set(z))==len(z),"bad simple cycle")
            return z
        seen[nxt]=len(path);path.append(nxt);prev,v=v,nxt
def conditional_values(state,n,cyc,weights):
    x=state[cyc];nn=n[cyc];sgn=np.ones(len(cyc),int);sgn[1::2]=-1
    low=max(int(np.max(-x[::2])),int(np.max(x[1::2]-nn[1::2])))
    high=min(int(np.min(nn[::2]-x[::2])),int(np.min(x[1::2])))
    require(low<=0<=high,"current state infeasible")
    if low==high:return np.array([0]),np.array([1.]),sgn
    t=np.arange(low,high+1);z=np.zeros(len(t))
    for j,k in enumerate(cyc):z+=weights[k][x[j]+sgn[j]*t]
    v=np.exp(z-z.max());v/=v.sum()
    return t,v,sgn
def selftest():
    s=np.array([0,0,1,1]);p=np.array([0,1,0,1]);n=np.full(4,2);x=np.ones(4,int);e=np.ones(4)
    w,_=logweights(n,x,s,p,e,0.)
    cyc=np.array([0,2,3,1]);t,prob,sign=conditional_values(x,n,cyc,w)
    require(np.array_equal(t,[-1,0,1]) and np.allclose(prob,np.array([1,16,1])/18),"exact 2x2 null test")
    for a in t:
        z=x.copy();z[cyc]+=a*sign
        require(np.array_equal(np.bincount(s,weights=z),[2,2]) and np.array_equal(np.bincount(p,weights=z),[2,2]),"synthetic margins")
    links,four,_=graph(s,p);rng=np.random.default_rng(31)
    require(len(random_cycle(links,rng,np.array(sorted(links))))==4,"random cycle test")
def sample(n,k,s,p,weights,method,minimum,rho):
    links,four,core=graph(s,p);vertices=np.array(sorted(links))
    st=np.bincount(s,weights=k).astype(int);pt=np.bincount(p,weights=k).astype(int)
    out=[];audits=[]
    total=BURN+THIN*DRAWS
    for chain in range(CHAINS):
        rng=np.random.default_rng(seed(method,minimum,rho,chain))
        x=k.copy();states=[];change=np.zeros(len(k),int);moves=0;n4=0;nlong=0;blocked=0
        for i in range(total):
            if rng.random()<.7:cyc=four[rng.integers(len(four))]
            else:cyc=random_cycle(links,rng,vertices)
            if len(cyc)==4:n4+=1
            else:nlong+=1
            t,pr,sgn=conditional_values(x,n,cyc,weights)
            if len(t)==1:blocked+=1
            else:
                q=int(t[min(len(t)-1,np.searchsorted(np.cumsum(pr),rng.random(),side="right"))])
                if q:
                    x[cyc]+=q*sgn;moves+=1;change[cyc]+=1
            if i>=BURN and (i-BURN+1)%THIN==0:
                require((x>=0).all() and (x<=n).all(),"bounds")
                require(np.array_equal(np.bincount(s,weights=x),st) and np.array_equal(np.bincount(p,weights=x),pt),"margin conservation")
                states.append(x.copy())
        a=np.stack(states);require(a.shape==(DRAWS,len(k)),"draw count")
        out.append(a)
        audits.append({"chain":chain,"moves":moves,"proposals":total,"four_proposals":n4,"long_proposals":nlong,"blocked_proposals":blocked,"changed_rows":int((change>0).sum()),"varying_retained_rows":int((np.ptp(a,axis=0)>0).sum()),"different_retained_tables":int(len(np.unique(a,axis=0)))})
    return np.stack(out),{"mask_rows":len(k),"cycle_core_rows":len(core),"four_cycles":len(four),"chain_audits":audits}
def aggregation(a,lookup):
    fs=a[["forest","species"]].drop_duplicates().sort_values(["forest","species"]).reset_index(drop=True)
    fs["ix"]=np.arange(len(fs))
    z=a[["forest","species"]].merge(fs,on=["forest","species"],how="left",validate="many_to_one").ix.to_numpy()
    count=np.bincount(z,minlength=len(fs))
    A=np.zeros((len(a),len(fs)));A[np.arange(len(a)),z]=1/count[z]
    require(np.allclose(A.sum(0),1),"condition averaging")
    groups={}
    for f,g in fs.groupby("forest"):
        groups[f]=(np.array([lookup[s] for s in g.species]),g.ix.to_numpy())
    return A,groups
def q_from_counts(k,n,effort,A):
    cap=np.minimum(n,30)
    high=(cap*k/n+.5)/effort;low=cap*(n-k)/n+.5
    return (high/(high+low))@A
def batch_metric(q,ids,metric,D,plant):
    m=q.mean(1)
    require((m>1e-12).all() and (m<1-1e-12).all(),"pseudocount layer support")
    if metric=="upper_mass":return m
    v=(q-m[:,None])/q.shape[1];den=m*(1-m)
    if metric=="species_TV":return .5*abs(v).sum(1)/den
    if metric=="plant_diff":return (v@plant[ids])/den
    d=D[pool.kind(metric)][np.ix_(ids,ids)];Q=d.mean()
    require(Q>1e-12,"constant Rao on admitted roster")
    B=-np.einsum("bi,ij,bj->b",v,d,v,optimize=True)/den
    require(B.min()>=-1e-8,"negative between layer diversity")
    return np.maximum(B,0)/Q
def compute(q,reference,groups,D,plant):
    results={};replay_error=0
    for metric,rows in reference.groupby("metric"):
        M=[];V=[];Delta=[];expected=[]
        for row in rows.itertuples():
            ia,xa=groups[row.a];ib,xb=groups[row.b]
            ma=pool.eligible(ia,metric,D,plant);mb=pool.eligible(ib,metric,D,plant)
            ia,xa=ia[ma],xa[ma];ib,xb=ib[mb],xb[mb]
            ids,ai,bi=np.intersect1d(ia,ib,assume_unique=True,return_indices=True)
            require(len(ids)==row.n_common and len(ia)==row.n_a and len(ib)==row.n_b,"metric support differs")
            A=batch_metric(q[:,xa],ia,metric,D,plant);B=batch_metric(q[:,xb],ib,metric,D,plant)
            AA=batch_metric(q[:,xa[ai]],ids,metric,D,plant);BB=batch_metric(q[:,xb[bi]],ids,metric,D,plant)
            m=(B-BB)-(A-AA);v=BB-AA;d=B-A
            require(np.max(abs(d-m-v))<1e-9,"simulated decomposition closure")
            replay_error=max(replay_error,abs(m[0]-row.M),abs(v[0]-row.V),abs(d[0]-row.delta),abs(A[0]-row.f_a),abs(B[0]-row.f_b))
            M.append(m);V.append(v);Delta.append(d)
        M=np.stack(M,axis=1);V=np.stack(V,axis=1);Delta=np.stack(Delta,axis=1)
        deg=pd.concat([rows.a,rows.b]).value_counts();w=np.array([1/deg[a]+1/deg[b] for a,b in zip(rows.a,rows.b)]);w/=w.sum()
        am=abs(M)@w;av=abs(V)@w;ad=abs(Delta)@w;den=am+av
        cancel=np.divide(den-ad,den,out=np.full(len(den),np.nan),where=den>1e-12)
        active=(abs(M)+abs(V)>1e-12);opp=((M*V<0)&(abs(M)>1e-12)&(abs(V)>1e-12))
        op=np.divide(opp@w,active@w,out=np.full(len(den),np.nan),where=(active@w)>0)
        results[metric]={"pairs":len(rows),"forests":len(set(rows.a)|set(rows.b)),"values":np.column_stack([cancel,ad,am,av,op])}
    require(replay_error<1e-10,"batch observed replay")
    return results,replay_error
def diagnostics(x):
    if not np.isfinite(x).all() or np.ptp(x)<1e-12:return None,None
    # split Rhat and Geyer initial-positive, monotone-pair sequence estimate
    a=np.concatenate([x[:,:x.shape[1]//2],x[:,x.shape[1]//2:]],axis=0)
    m,n=a.shape
    W=a.var(1,ddof=1).mean();B=n*a.mean(1).var(ddof=1)
    if W<=1e-25:return None,None
    var=(n-1)/n*W+B/n
    rhat=float(np.sqrt(var/W))
    z=a-a.mean(1,keepdims=True)
    ac=np.fft.irfft(abs(np.fft.rfft(z,n=2*n,axis=1))**2,n=2*n,axis=1)[:,:n]/n
    r=1-(W-ac.mean(0))/var;r[0]=1
    pairs=[];last=np.inf
    for i in range(0,n-1,2):
        v=float(r[i]+r[i+1])
        if v<0:break
        v=min(last,v);pairs.append(v);last=v
    tau=max(1.,-1+2*sum(pairs));ess=float(min(m*n,m*n/tau))
    return rhat,ess
def main(method,minimum,rho):
    selftest()
    OUT=HERE/"results"/f"{method}_{minimum}_{rho}";OUT.mkdir(parents=True,exist_ok=True)
    a,ref,lookup,D,plant,replay=inputs(method,minimum)
    n=a.records.to_numpy(int);k=a.high.to_numpy(int);s=a.sid.to_numpy(int);p=a.pid.to_numpy(int);e=a.effort_ratio.to_numpy(float)
    weights,fit=logweights(n,k,s,p,e,rho)
    draws,audit=sample(n,k,s,p,weights,method,minimum,rho)
    A,groups=aggregation(a,lookup)
    allk=np.vstack([k,draws.reshape(-1,len(k))])
    q=q_from_counts(allk,n,e,A)
    result,error=compute(q,ref,groups,D,plant)
    rows=[];samples=[]
    for metric,obj in result.items():
        z=obj["values"];v=z[1:].reshape(CHAINS,DRAWS,len(STATS))
        for j,stat in enumerate(STATS):
            obs=float(z[0,j]);x=v[:,:,j];good=np.isfinite(x);xx=x[good]
            rh,ess=diagnostics(x)
            ok=rh is not None and rh<1.05 and ess>=200 and good.all() and np.isfinite(obs)
            enough=obj["pairs"]>=5 and obj["forests"]>=5
            rec=dict(method=method,minimum=minimum,rho=rho,metric=metric,stat=stat,pairs=obj["pairs"],forests=obj["forests"],observed=obs,
                     null_mean=float(xx.mean()) if len(xx) else np.nan,q025=float(np.quantile(xx,.025)) if len(xx) else np.nan,q975=float(np.quantile(xx,.975)) if len(xx) else np.nan,rhat=rh,ess=ess,diagnostic_pass=bool(ok),support_pass=bool(enough),
                     tail_high=float((1+np.sum(xx>=obs-1e-12))/(1+len(xx))) if ok and enough else np.nan,
                     tail_low=float((1+np.sum(xx<=obs+1e-12))/(1+len(xx))) if ok and enough else np.nan)
            rows.append(rec)
        for chain in range(CHAINS):
            ss=pd.DataFrame(v[chain],columns=STATS);ss["chain"]=chain;ss["draw"]=np.arange(DRAWS);ss["metric"]=metric;samples.append(ss)
    df=pd.DataFrame(rows)
    df.to_csv(OUT/"summary.csv",index=False);pd.concat(samples).to_csv(OUT/"samples.csv.gz",index=False,compression="gzip")
    report={"status":"COMPLETE_CONDITIONAL_DIAGNOSTIC","method":method,"minimum":minimum,"rho":rho,"rows":len(a),"species":a.species.nunique(),"forests":a.forest.nunique(),"panels":a.panel.nunique(),"records":int(n.sum()),"replay_error":replay,"batch_replay_error":error,"fit":fit,**audit}
    (OUT/"audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("COMPENSATION_AUDIT",json.dumps(report),flush=True)
    print("COMPENSATION_SUMMARY");print(df[df.stat.isin(["cancel","delta_abs"])].to_string(index=False),flush=True)
    print("COMPENSATION_COMPONENTS");print(df[df.stat.isin(["M_abs","V_abs","opposition"])][["metric","stat","observed","null_mean","q025","q975"]].to_string(index=False),flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("method");ap.add_argument("minimum",type=int);ap.add_argument("rho",type=float);x=ap.parse_args()
    with threadpool_limits(limits=1):main(x.method,x.minimum,x.rho)
