#!/usr/bin/env python3
"""Matched-geometry spatial null for residual evolutionary turnover depth."""
import argparse,hashlib,io,json,math,zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd

BASE=["terrain","amount","local_climate","richness_ratio","log_richness","shot_diff","shot_mean","step","row_step","col_step","species_T"]
REGIONS=["Africa","East_Asia","North_America","South_America"]
ENDPOINTS=["specificity","vertical","climate"]
POOL_SHA="be470945a821953bf677c1f58feb0fc26299bab19d16a96bb80b17c11aad4e8f"
DATED_SHA="9d5c248a913c205118863bd2ca4fcf201a973fc965686a5df744124c44f44730"
def need(v,m):
    if not v:raise ValueError(m)
def archive(path,sha,member):
    raw=path.read_bytes();need(hashlib.sha256(raw).hexdigest()==sha,"archive SHA")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        need(z.testzip() is None,"ZIP CRC")
        b=z.read("edges.csv");need(hashlib.sha256(b).hexdigest()==member,"edge member SHA")
        return pd.read_csv(io.BytesIO(b))
def load(p,q):
    d=archive(p,POOL_SHA,"0701bc08ca907c27c84a0ff204c0e46a47efa5a460c0c0969b13010fdef4f254")
    o=archive(q,DATED_SHA,"55fdb3645c5c3d0696fc6874ed870b9785cb1713f3a9cb0d38c84ba68f638f08")
    need(len(d)==len(o)==3984 and not d.duplicated(["cell_a","cell_b"]).any(),"edge roster")
    err=0.
    for c in set(d)&set(o):
        if pd.api.types.is_numeric_dtype(d[c]):err=max(err,float(np.max(abs(d[c]-o[c]))))
        else:need(d[c].equals(o[c]),"category "+c)
    need(err<1e-10,"old edge values")
    dy=o.recent_0_10-o.deep_30_60
    yerr=float(np.max(abs(dy-d.Y_recent_minus_deep)));need(yerr<1e-8,"age depth replay")
    need(int((d.species_T<1e-12).sum())==454,"zero edge count")
    d["row_a"]=d.cell_a//360;d["col_a"]=d.cell_a%360;d["row_b"]=d.cell_b//360;d["col_b"]=d.cell_b%360
    d["midrow"]=(d.row_a+d.row_b)/2;d["midcol"]=(d.col_a+d.col_b)/2
    need(((d.row_b-d.row_a)==d.row_step).all() and ((d.col_b-d.col_a)==d.col_step).all(),"rook direction")
    d["R_B"]=d.Y_recent_minus_deep-d.pred_regional_pool
    d["R_C"]=d.Y_recent_minus_deep-d.pred_regional_occupancy
    return d,{"prior_shared_error":err,"prior_depth_error":yerr}
def weights(d,block):
    nb=d.groupby("region")[block].nunique();ne=d.groupby(["region",block]).size();nr=len(nb)
    w=np.array([1/(nr*nb[r]*ne[r,b]) for r,b in zip(d.region,d[block])])
    need(abs(w.sum()-1)<1e-12,"weight sum");return w
def zfit(x,w):
    w=w/w.sum();mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd=np.where(sd>1e-10,sd,1.)
    return mu,sd
def matrix(train,test,w,columns,trends=True):
    """Train-only regionwise transforms; region intercept and optional local linear trends."""
    regs=sorted(train.region.unique());n=len(columns)
    A=train[columns].to_numpy(float);B=test[columns].to_numpy(float)
    ra=train.region.to_numpy();rb=test.region.to_numpy()
    need(set(rb)<=set(ra),"unknown test region")
    za=np.zeros_like(A);zb=np.zeros_like(B);ta=[];tt=[]
    for r in regs:
        i=ra==r;j=rb==r
        mu,sd=zfit(A[i],w[i]);za[i]=(A[i]-mu)/sd;zb[j]=(B[j]-mu)/sd
        if trends:
            q=train[["midrow","midcol"]].to_numpy(float);v=test[["midrow","midcol"]].to_numpy(float)
            mu,sd=zfit(q[i],w[i]);u=np.zeros_like(q);h=np.zeros_like(v)
            u[i]=(q[i]-mu)/sd;h[j]=(v[j]-mu)/sd;ta.append(u);tt.append(h)
    I=np.column_stack([ra==r for r in regs]).astype(float);J=np.column_stack([rb==r for r in regs]).astype(float)
    return np.column_stack([I,*ta,za]),np.column_stack([J,*tt,zb]),len(regs)
def fit_full(d,y,block,trends=True):
    w=weights(d,block);sw=np.sqrt(w)
    X,_,_=matrix(d,d,w,BASE+["climate","vertical"],trends)
    WX=X*sw[:,None];b,_,rank,_=np.linalg.lstsq(WX,y*sw,rcond=1e-10)
    if rank>=d.groupby("region")[block].nunique().sum():
        return {"status":"SUPPORT_STOP","rank":int(rank)},None
    forms=[];res=[];fitted=[];sds=[]
    # Equal slopes null in standardized C,V coordinates. Other nulls remove one coefficient.
    for k in ENDPOINTS:
        if k=="specificity":
            U=np.column_stack([X[:,:-2],X[:,-2]+X[:,-1]])
            v=X[:,-1]-X[:,-2];scale=2.
        elif k=="vertical":U=X[:,:-1];v=X[:,-1];scale=1.
        else:U=np.column_stack([X[:,:-2],X[:,-1]]);v=X[:,-2];scale=1.
        UW=U*sw[:,None]
        vr=v-U@np.linalg.lstsq(UW,v*sw,rcond=1e-10)[0]
        den=float(w@(vr*vr));sds.append(float(np.sqrt(max(den,0))))
        if den<.01:return {"status":"SUPPORT_STOP","rank":int(rank),"residual_sd":sds},None
        f=U@np.linalg.lstsq(UW,y*sw,rcond=1e-10)[0]
        forms.append(scale*w*vr/den);fitted.append(f);res.append(y-f)
    F=np.stack(forms);res=np.stack(res,axis=1);fitted=np.stack(fitted,axis=1)
    obs=F@y;direct=np.array([b[-1]-b[-2],b[-1],b[-2]])
    err=float(np.max(abs(obs-direct)));need(err<1e-10,"WLS replay")
    need(np.max(abs(np.sum(F.T*fitted,axis=0)))<1e-10,"reduced-model null")
    return {"status":"EVALUATED","rank":int(rank),"coefficients":dict(zip(ENDPOINTS,obs.tolist())),
        "residual_sd":dict(zip(ENDPOINTS,sds)),"regression_replay_error":err},(X,w,F,res,fitted)
def geometry(d,B,offset):
    blocks=defaultdict(list)
    for i,r in d.iterrows():
        a,b=int(r.row_a)-offset,int(r.col_a)-offset
        c,e=int(r.row_b)-offset,int(r.col_b)-offset
        by,bx=a//B,b//B
        if c//B!=by or e//B!=bx:continue
        loc=(a%B,b%B,c-a,e-b)
        blocks[(r.region,by,bx)].append((loc,int(i)))
    groups=defaultdict(list)
    for key,items in blocks.items():
        items.sort()
        pattern=tuple(v[0] for v in items)
        need(len(pattern)==len(set(pattern)),"edge geometry duplicate")
        if len(pattern)>=4:groups[(key[0],pattern)].append((key,[v[1] for v in items]))
    kept=[(k,sorted(v)) for k,v in sorted(groups.items()) if len(v)>=3]
    ix=[];names=[];shapes=[];matrices=[]
    for (reg,pattern),v in kept:
        inds=[]
        for key,row in v:
            start=len(ix);ix.extend(row);inds.append(np.arange(start,start+len(row)))
            names.extend([":".join(map(str,key))]*len(row));shapes.extend([str(pattern)]*len(row))
        matrices.append((reg,pattern,np.stack(inds)))
    z=d.loc[ix].copy().reset_index(drop=True);z["swap_block"]=names;z["shape"]=shapes
    need(not z.duplicated(["cell_a","cell_b"]).any(),"disjoint internal edges")
    counts=[]
    for r in REGIONS:
        n=int((z.region==r).sum());b=z.loc[z.region==r,"swap_block"].nunique()
        frac=n/int((d.region==r).sum())
        counts.append({"region":r,"edges":n,"blocks":int(b),"fraction":frac,"admit":bool(n>=100 and b>=10 and frac>=.2)})
    return z,matrices,{"block_size":B,"offset":offset,"edges":len(z),"groups":len(matrices),"regional_support":counts,
        "supported":all(v["admit"] for v in counts)}
def permutations(groups,n,draws=4999):
    rng=np.random.default_rng(20261203);P=np.tile(np.arange(n,dtype=np.int32),(draws,1))
    for reg,pattern,mat in groups:
        perm=np.argsort(rng.random((draws,len(mat))),axis=1)
        P[:,mat.ravel()]=mat[perm].reshape(draws,-1)
    for j in [0,draws-1]:
        need(np.array_equal(np.sort(P[j]),np.arange(n)),"bijection")
        for reg,pattern,mat in groups:
            need(sorted(map(tuple,P[j,mat]))==sorted(map(tuple,mat)),"entire shape block permutation")
    return P
def within_check(res,groups,p):
    # Compare weighted-shape-group residual geometry: same orientations and all adjacent
    # parallel-edge midpoint pairs, plus exact residual multiset.
    error=0.
    for reg,pattern,mat in groups:
        a=res[mat];b=res[p[mat]]
        need(np.array_equal(np.sort(a.reshape(-1,res.shape[1]),axis=0),np.sort(b.reshape(-1,res.shape[1]),axis=0)),"residual multiset")
        for j,x in enumerate(pattern):
            for k,t in enumerate(pattern[:j]):
                if x[2:]==t[2:] and abs(x[0]-t[0])+abs(x[1]-t[1])==1:
                    u=((a[:,j]-a[:,k])**2).sum(0);v=((b[:,j]-b[:,k])**2).sum(0)
                    error=max(error,float(np.max(abs(u-v))))
    need(error<1e-10,"within-block geometry covariance replay")
    return error
def null_test(fit,parts,groups):
    X,w,F,res,fitted=parts;n=len(w)
    P=permutations(groups,n);draws=[]
    for k in range(0,len(P),128):
        pp=P[k:k+128];draws.append(np.einsum("ben,ne->bn",res[pp],F,optimize=True))
    draws=np.concatenate(draws)
    err=0.;geom=0.;mass=0.
    for j in (0,len(P)-1):
        geom=max(geom,within_check(res,groups,P[j]))
        mass=max(mass,float(np.max(abs(w@res[P[j]]-w@res))))
        yy=fitted+res[P[j]]
        beta=np.linalg.lstsq(X*np.sqrt(w[:,None]),yy*np.sqrt(w[:,None]),rcond=1e-10)[0]
        b=np.array([beta[-1,0]-beta[-2,0],beta[-1,1],beta[-2,2]])
        err=max(err,float(np.max(abs(b-draws[j]))))
    need(err<1e-10 and mass<1e-12,"permuted regression or weighted residual replay")
    stats=[]
    for j,k in enumerate(ENDPOINTS):
        a=draws[:,j];o=fit["coefficients"][k]
        lo=(1+int((a<=o).sum()))/5000;hi=(1+int((a>=o).sum()))/5000
        stats.append({"endpoint":k,"observed":o,"null_mean":float(a.mean()),"null_95":np.quantile(a,[.025,.975]).tolist(),"p":min(1.,2*min(lo,hi))})
    order=sorted([1,2],key=lambda i:stats[i]["p"]);prev=0.
    for j,i in enumerate(order):prev=max(prev,min(1.,(2-j)*stats[i]["p"]));stats[i]["p_holm_secondary"]=prev
    return stats,draws,{"direct_refit_error":err,"within_geometry_error":geom,"weighted_mass_error":mass}
def describe(d,y,block):
    main,_=fit_full(d,y,block);out={"pooled":main,"regions":{},"omissions":{}}
    for r in REGIONS:
        m=(d.region==r).to_numpy()
        out["regions"][r]=fit_full(d.loc[m].reset_index(drop=True),y[m],block)[0]
        out["omissions"][r]=fit_full(d.loc[~m].reset_index(drop=True),y[~m],block)[0]
    return out
def cv(d,y):
    n=len(d);p=np.full((n,4),np.nan)
    blocks=d.testblock.to_numpy();region=d.region.to_numpy()
    ends=d[["cell_a","cell_b"]].to_numpy(int);ba=d[["block_a","block_b"]].to_numpy()
    specs=[BASE,BASE+["climate"],BASE+["vertical"],BASE+["climate","vertical"]]
    stops=0
    for block in sorted(set(blocks)):
        te=blocks==block;held=set(ends[te].ravel());near=set()
        for u in held:
            r,c=divmod(int(u),360)
            for dr in (-1,0,1):
                for dc in (-1,0,1):
                    if 0<=r+dr<142 and 0<=c+dc<360:near.add((r+dr)*360+c+dc)
        tr=(~te)&(~(ba==block).any(1))&(~np.isin(ends,list(near)).any(1))
        if tr.sum()<100 or d.loc[tr,"blockpair"].nunique()<10 or not set(region[te])<=set(region[tr]):stops+=1;continue
        need(not (tr&te).any() and not np.isin(ends[tr],list(near)).any(),"buffer leakage")
        train=d.loc[tr];test=d.loc[te];w=weights(train,"blockpair")*tr.sum()
        for j,cols in enumerate(specs):
            A,B,k=matrix(train,test,w,cols,True)
            pen=np.diag([0]*k+[1]*(A.shape[1]-k))
            v=np.linalg.solve(A.T@(w[:,None]*A)+pen,A.T@(w*y[tr]))
            p[te,j]=B@v
    good=np.isfinite(p).all(1);need(good.any(),"CV support")
    z=d.loc[good,["region","testblock","cell_a","cell_b"]].copy();z["response"]=y[good]
    model=["B","BC","BV","BCV"]
    for j,k in enumerate(model):z["pred_"+k]=p[good,j];z["err_"+k]=(p[good,j]-y[good])**2
    g=z.groupby(["region","testblock"])[["err_"+k for k in model]].mean()
    rr=g.groupby(level=0).mean();bc=g.reset_index().groupby("region").testblock.nunique().to_dict()
    out={"coverage":float(good.mean()),"blocks":len(g),"blocks_by_region":bc,"stopped_blocks":stops,
         "MSE":{k:float(rr["err_"+k].mean()) for k in model},"increments":{}}
    support=good.mean()>=.8 and len(bc)==4 and min(bc.values())>=10
    for name,k in [("vertical_given_climate","BC"),("climate_given_vertical","BV")]:
        delta=g["err_"+k]-g.err_BCV;reg=delta.groupby(level=0).mean();gain=float(reg.mean())
        om=[float(reg.drop(index=r).mean()) for r in reg.index]
        pos=int((delta>0).sum())
        out["increments"][name]={"gain":gain,"relative_gain":gain/out["MSE"][k],"positive_blocks":pos,
            "region_gain":reg.to_dict(),"omission_range":[min(om),max(om)],
            "pass":bool(support and gain>0 and pos>=math.ceil(.8*len(g)) and (reg>0).all() and min(om)>0)}
    return out,z
def main():
    p=argparse.ArgumentParser();p.add_argument("--pool",type=Path,required=True);p.add_argument("--dated",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    d,audit=load(a.pool,a.dated)
    y=d.Y_recent_minus_deep.to_numpy();pred=d.pred_regional_pool.to_numpy()
    obs,_=fit_full(d,y,"blockpair",False);expect,_=fit_full(d,pred,"blockpair",False)
    err=max(abs(obs["coefficients"]["specificity"]-.004056705225556767),abs(expect["coefficients"]["specificity"]-.0013826962926589345))
    need(err<1e-8,"prior S replay");audit["prior_S_replay_error"]=float(err)
    out={"status":"COMPLETE","source_audit":audit,"full_edges":len(d),"full_frame":{
         "uncorrected":describe(d,y,"blockpair"),"residual_B":describe(d,d.R_B.to_numpy(),"blockpair"),
         "residual_C":describe(d,d.R_C.to_numpy(),"blockpair")},"geometry":[],"tests":[]}
    tables=[];masks=[]
    for B,off in [(3,0),(3,1),(3,2),(5,0),(10,0)]:
        sub,groups,meta=geometry(d,B,off);out["geometry"].append(meta)
        if not meta["supported"]:continue
        masks.append(sub[["region","cell_a","cell_b","swap_block","shape"]].assign(block_size=B,offset=off))
        for response in (["R_B","R_C"] if off==0 else ["R_B"]):
            yy=sub[response].to_numpy();desc=describe(sub,yy,"swap_block")
            fit,parts=fit_full(sub,yy,"swap_block")
            q={"block_size":B,"offset":off,"response":response,"edges":len(sub),"observed":desc,
               "uncorrected":describe(sub,sub.Y_recent_minus_deep.to_numpy(),"swap_block")["pooled"]}
            if parts is not None:
                stats,dr,check=null_test(fit,parts,groups)
                q["null"]=stats;q["audit"]=check
                z=pd.DataFrame(dr,columns=ENDPOINTS);z["draw"]=np.arange(len(z));z["offset"]=off;z["response"]=response;tables.append(z)
            out["tests"].append(q)
    primary=out["tests"][0]
    getS=lambda v:v.get("coefficients",{}).get("specificity",0.)
    sign=all(getS(q["observed"]["pooled"])>0 for q in out["tests"])
    reg=all(getS(v)>0 for v in primary["observed"]["regions"].values())
    omit=all(getS(v)>0 for v in primary["observed"]["omissions"].values())
    pval=primary.get("null",[{"p":1.}])[0]["p"]
    out["gate"]={"p":pval,"all_regions_positive":reg,"all_omissions_positive":omit,"all_sensitivity_positive":sign,
                 "pass":bool(pval<.05 and reg and omit and sign and len(out["tests"])==4)}
    out["CV"],cvrows=cv(d,d.R_B.to_numpy())
    cvrows.to_csv(a.out/"held_predictions.csv",index=False)
    pd.concat(tables,ignore_index=True).to_csv(a.out/"spatial_null_draws.csv",index=False)
    pd.concat(masks,ignore_index=True).to_csv(a.out/"support_masks.csv",index=False)
    (a.out/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("SPATIAL_RESIDUAL_RESULT "+json.dumps(out,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
