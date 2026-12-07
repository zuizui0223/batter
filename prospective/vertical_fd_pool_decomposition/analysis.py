"""Shared-species membership, weights and allocation decomposition.
No fits; fixed map and observation readout.
"""
from pathlib import Path
import sys,json,hashlib
from itertools import combinations
import numpy as np
import pandas as pd
from netCDF4 import Dataset
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"vertical_fd_synthesis"))
from analysis import load_traits,arr,SRC,blob
OUT=HERE/"results"
MODELS=["old_BM","old_canopy","reml_phylogeny","reml_canopy"]
METRICS=["species_TV","phy_f","wing_f","call_f","diet_f","fineARPF_f","plant_diff","upper_mass"]
def kind(k):
    return k.split("_")[0]
def eligible(ids,k,D,plant):
    if k=="plant_diff":return np.isfinite(plant[ids])
    if k=="upper_mass":return np.ones(len(ids),bool)
    return np.isfinite(np.diag(D[kind(k)])[ids])
def measure(ids,h,q,k,D,plant):
    if len(ids)<5:return None
    w=h/h.sum();m=float(w@q)
    if not 1e-12<m<1-1e-12:return None
    if k=="upper_mass":return m
    v=w*(q-m)
    if k=="species_TV":return float(.5*np.abs(v).sum()/(m*(1-m)))
    if k=="plant_diff":return float(v@plant[ids]/(m*(1-m)))
    d=D[kind(k)][np.ix_(ids,ids)];Q=float(w@d@w)
    if Q<=1e-12:return None
    B=float(-v@d@v/(m*(1-m)))
    assert B>=-1e-8
    return max(0.,B)/Q
def decompose(a,b,k,D,plant):
    # Unique sorted global species IDs, h>0, q finite.
    ia,ha,qa=a;ib,hb,qb=b
    ma=eligible(ia,k,D,plant);mb=eligible(ib,k,D,plant)
    ia,ha,qa=ia[ma],ha[ma],qa[ma];ib,hb,qb=ib[mb],hb[mb],qb[mb]
    ids,ai,bi=np.intersect1d(ia,ib,assume_unique=True,return_indices=True)
    if min(len(ia),len(ib),len(ids))<5:return None,"shared_support"
    A=measure(ia,ha,qa,k,D,plant);B=measure(ib,hb,qb,k,D,plant)
    h1,h2=ha[ai],hb[bi];q1,q2=qa[ai],qb[bi]
    aa=measure(ids,h1,q1,k,D,plant);bb=measure(ids,h2,q2,k,D,plant)
    ab=measure(ids,h1,q2,k,D,plant);ba=measure(ids,h2,q1,k,D,plant)
    if any(v is None for v in [A,B,aa,bb,ab,ba]):return None,"undefined_metric"
    M=(B-bb)-(A-aa)
    W=.5*((ba-aa)+(bb-ab))
    V=.5*((ab-aa)+(bb-ba))
    delta=B-A
    error=abs(delta-M-W-V);assert error<1e-9
    return dict(n_a=len(ia),n_b=len(ib),n_common=len(ids),shared_fraction=len(ids)/(len(ia)+len(ib)-len(ids)),f_a=A,f_b=B,delta=delta,M=M,W=W,V=V,closure=error),None
def mapped(D,plant,lookup):
    with Dataset(SRC/"bat_layer_sdm.nc") as a,Dataset("source-forecasts/updated_layer_sdm.nc") as b:
        labels=list(a["species"][:]);assert labels==list(b["species"][:])
        H=arr(a,"horizontal_suitability");assert np.array_equal(H,arr(b,"horizontal_suitability"),equal_nan=True)
        mask=np.isfinite(H);assert mask.sum()==28810 and mask.any((1,2)).sum()==71 and mask.any(0).sum()==619
        assert (H[mask]>0).all()
        assert list(a["model"][:])==["BM","canopy_BM","canopy_BM_trait_roster","canopy_traits"]
        assert list(b["model"][:])==["reml_phylogeny","reml_canopy_scenario"]
        Z=np.concatenate([arr(a,"relative_suitability")[:2],arr(b,"relative_suitability")],axis=0)
        assert np.array_equal(np.isfinite(Z).all(2),np.broadcast_to(mask,(4,)+mask.shape))
        err=float(np.nanmax(abs(Z.sum(2)-H[None])));assert err<2e-7
        total=Z.sum(2);q=np.divide(Z[:,:,1],total,out=np.full_like(Z[:,:,1],np.nan),where=total>0)
        ny,nx=H.shape[1:];ids=np.array([lookup[s] for s in labels])
        h=H.reshape(len(ids),-1);q=q.reshape(4,len(ids),-1);live=set(np.flatnonzero(np.isfinite(h).any(0)))
        rows=[];support=[]
        for step in (1,2):
            edges=[(i,j) for i in sorted(live) for j in [i+step if i%nx+step<nx else -1,i+step*nx if i//nx+step<ny else -1] if j in live]
            for i,j in edges:
                gi=np.isfinite(h[:,i]);gj=np.isfinite(h[:,j])
                for k in METRICS:
                    test=[]
                    for m,model in enumerate(MODELS):
                        for weight in ("H","equal"):
                            hi=h[gi,i] if weight=="H" else np.ones(gi.sum())
                            hj=h[gj,j] if weight=="H" else np.ones(gj.sum())
                            u,reason=decompose((ids[gi],hi,q[m,gi,i]),(ids[gj],hj,q[m,gj,j]),k,D,plant)
                            test.append((model,weight,u,reason))
                    ok=[u is not None for _,_,u,_ in test]
                    assert all(ok) or not any(ok),(i,j,k)
                    support.append(dict(step=step,metric=k,a=i,b=j,eligible=all(ok),reason="" if all(ok) else test[0][3]))
                    for model,weight,u,_ in test:
                        if u is None:continue
                        if weight=="equal":assert abs(u["W"])<1e-10
                        if model in ("old_BM","reml_phylogeny"):assert abs(u["V"])<1e-6,(model,k,u["V"])
                        rows.append(dict(scope="map",step=step,weight=weight,model=model,metric=k,a=i,b=j,**u))
    return pd.DataFrame(rows),pd.DataFrame(support),err
def observed(D,plant,lookup):
    path=SRC/"field_inventory.csv";assert blob(path)=="e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
    x=pd.read_csv(path)
    for col in ("records","low","high","effort_ratio"):
        x[col]=pd.to_numeric(x[col],errors="raise")
    x=x[(~x.forest.str.lower().str.contains("pedras"))&x.tree_match.astype(str).str.lower().eq("true")&(x.effort_ratio>0)].dropna(subset=["records","low","high","effort_ratio"]).copy()
    assert np.allclose(x.low+x.high,x.records)
    x=x[x.species.isin(lookup)]
    rows=[];support=[];rosters=[]
    for nmin in (5,10):
        p=x[x.records>=nmin].copy()
        p=p[p.groupby(["method","forest","condition"]).species.transform("nunique")>=2]
        n=np.minimum(p.records,30)
        h=(n*p.high/p.records+.5)/p.effort_ratio;l=n*p.low/p.records+.5
        p["q"]=h/(h+l)
        p=p.groupby(["method","forest","species"],as_index=False).q.mean()
        for method,g in p.groupby("method"):
            assert method in ("capture","acoustic")
            rosters.append(dict(method=method,nmin=nmin,forests=g.forest.nunique(),species=g.species.nunique(),rows=len(g)))
            forest={}
            for f,y in g.groupby("forest"):
                ids=np.array([lookup[s] for s in y.species]);assert len(set(ids))==len(ids)
                forest[f]=(ids,np.ones(len(ids)),y.q.to_numpy())
            for fa,fb in combinations(sorted(forest),2):
                for k in METRICS:
                    u,reason=decompose(forest[fa],forest[fb],k,D,plant)
                    support.append(dict(method=method,nmin=nmin,metric=k,a=fa,b=fb,eligible=u is not None,reason="" if u else reason))
                    if u is None:continue
                    assert abs(u["W"])<1e-10
                    rows.append(dict(scope="observed",step=nmin,weight="equal",model=method,metric=k,a=fa,b=fb,**u))
    return pd.DataFrame(rows),pd.DataFrame(support),rosters
def summarize(g,w):
    w=np.asarray(w,float);w/=w.sum()
    d=g.delta.to_numpy();X=g[["M","W","V"]].to_numpy();ab=w@abs(X);den=ab.sum()
    var=float(w@(d-w@d)**2)
    share=(w[:,None]*(X-w@X)*(d-w@d)[:,None]).sum(0)/var if var>1e-20 else np.full(3,np.nan)
    assert not np.isfinite(share).all() or abs(share.sum()-1)<1e-7
    cov=float(w@((d-w@d)*(X[:,0]-w@X[:,0])))
    varM=float(w@(X[:,0]-w@X[:,0])**2)
    return dict(edges=len(g),endpoints=len(set(g.a)|set(g.b)),mean_shared=float(w@g.shared_fraction),mean_abs_delta=float(w@abs(d)),M_abs=float(ab[0]),W_abs=float(ab[1]),V_abs=float(ab[2]),M_share=float(ab[0]/den) if den>1e-15 else np.nan,W_share=float(ab[1]/den) if den>1e-15 else np.nan,V_share=float(ab[2]/den) if den>1e-15 else np.nan,M_var_share=share[0],W_var_share=share[1],V_var_share=share[2],cancel=float(1-w@abs(d)/den) if den>1e-15 else np.nan,M_delta_r=cov/np.sqrt(var*varM) if min(var,varM)>1e-20 else np.nan,mean_a=float(w@g.f_a),mean_b=float(w@g.f_b))
def summary(x):
    rows=[]
    for keys,g in x.groupby(["scope","step","weight","model","metric"]):
        row=dict(zip(["scope","step","weight","model","metric"],keys))
        rows.append({**row,"aggregation":"edge_equal",**summarize(g,np.ones(len(g)))})
        if keys[0]=="observed":
            counts=pd.concat([g.a,g.b]).value_counts()
            w=np.array([1/counts[a]+1/counts[b] for a,b in zip(g.a,g.b)])
            rows.append({**row,"aggregation":"forest_equal_incidence",**summarize(g,w)})
    return pd.DataFrame(rows)
def main():
    OUT.mkdir(exist_ok=True)
    names,D,plant,_=load_traits();lookup={s:i for i,s in enumerate(names)}
    a,sa,mass=mapped(D,plant,lookup);b,sb,rosters=observed(D,plant,lookup)
    z=pd.concat([a,b],ignore_index=True);s=summary(z)
    assert z.closure.max()<1e-9
    a.to_csv(OUT/"map_edges.csv.gz",index=False,compression="gzip");b.to_csv(OUT/"observed_pairs.csv",index=False)
    sa.to_csv(OUT/"map_support.csv",index=False);sb.to_csv(OUT/"observed_support.csv",index=False);s.to_csv(OUT/"summary.csv",index=False)
    audit=dict(status="COMPLETE_DESCRIPTIVE",no_refit=True,mass_error=mass,max_closure=float(z.closure.max()),rosters=rosters,map_rows=len(a),observed_rows=len(b),source_artifact=16034299794)
    (OUT/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print("POOL_AUDIT",json.dumps(audit),flush=True)
    print("MAP SUPPORT");print(sa.groupby(["step","metric"]).eligible.agg(["size","sum"]).to_string())
    print("OBSERVED SUPPORT");print(sb.groupby(["method","nmin","metric"]).eligible.agg(["size","sum"]).to_string())
    cols=["step","weight","model","metric","edges","endpoints","mean_shared","mean_abs_delta","M_share","W_share","V_share","M_var_share","W_var_share","V_var_share","cancel","M_delta_r"]
    print("MAP PRIMARY");print(s.query("scope=='map' and step==1 and weight=='H'")[cols].to_string(index=False))
    print("MAP SENSITIVITY");print(s.query("scope=='map' and (step==2 or weight=='equal')")[cols].to_string(index=False))
    print("OBSERVED");print(s.query("scope=='observed' and aggregation=='forest_equal_incidence'")[cols].to_string(index=False))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
