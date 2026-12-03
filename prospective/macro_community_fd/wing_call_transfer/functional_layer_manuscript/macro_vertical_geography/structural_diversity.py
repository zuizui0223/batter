#!/usr/bin/env python3
"""Geographic association and phylogeny/sampling-conditional null; public map cells only."""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.linalg import cholesky
HERE=Path(__file__).resolve().parent
PARENT=HERE.parent
N=142*360
METHODS=("acoustic","capture")
ENV_SHA={"full_cell_terrain.csv":"29c348caf09d6e92ca942cbcee39427685fc635435ae4a2713b331f1cac69a17","full_cell_climate.csv":"b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95"}
BLOBS={"field":"2dac5d8d083a439cba08b5c4493032068f87f328","italy":"b188ea3a83c2b7b1e31a81047e2db252c237176e","support":"59414bd3fd8470d4266ed9fa8f13e3d0d97b4f0c","tree":"da1ca7f64e0633a12265c6dfad69e2f06e15d932","prior_pairs":"478ab3b2438800642ffaaad45fd9313d31997774"}
def need(v,m):
    if not v:raise ValueError(m)
def blob(path,sha):
    b=path.read_bytes();need(hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==sha,"git blob "+path.name)
    return path
def env_load(a,b):
    for p in [a,b]:need(hashlib.sha256(p.read_bytes()).hexdigest()==ENV_SHA[p.name],"env SHA "+p.name)
    t=pd.read_csv(a);d=pd.read_csv(b)
    need(len(t)==len(d)==2487,"environment counts")
    need(not d.duplicated(["row","col"]).any() and d.block.nunique()==232,"environment grid")
    t=t.sort_values(["row","col"]).reset_index(drop=True);d=d.sort_values(["row","col"]).reset_index(drop=True)
    for c in t:
        if c in ("row","col"):need(np.array_equal(t[c].to_numpy(),d[c].to_numpy()),"shared key "+c)
        elif pd.api.types.is_numeric_dtype(t[c]):need(np.allclose(t[c].to_numpy(),d[c].to_numpy(),rtol=1e-12,atol=1e-12),"shared field "+c)
        else:need(t[c].equals(d[c]),"shared field "+c)
    d["cell"]=d.row*360+d.col
    return d
def inputs():
    q=json.loads((HERE/"result.json").read_text());need(q["source_blobs"]["chunks"] and q["audit"]["n_species"]==89,"old result")
    f=pd.read_csv(blob(PARENT/"field.csv",BLOBS["field"]))
    it=pd.read_csv(blob(PARENT/"acoustic_resource_validation/italy_passes.csv",BLOBS["italy"]))
    hs=pd.read_csv(blob(PARENT/"niche_complementarity/horizontal_support.csv",BLOBS["support"]))
    trees=np.load(blob(PARENT/"acoustic_resource_validation/expanded_node_ages.npz",BLOBS["tree"]),allow_pickle=False)
    names=trees["names"].astype(str).tolist();ages=trees["ages_ma"].astype(float)
    need(ages.shape==(20,len(names),len(names)),"tree shape")
    K=np.mean(1-ages/ages.max(axis=(1,2))[:,None,None],axis=0)
    need(np.max(abs(K-K.T))<1e-10 and np.max(abs(np.diag(K)-1))<1e-10,"BM matrix")
    it=it[it.exact_species.astype(str).str.lower().eq("true")].copy()
    it["species"]=it.taxon.str.lower().str.replace(" ","_",regex=False)
    it=it.pivot_table(index="species",columns="layer",values="passes",aggfunc="sum",fill_value=0).reset_index()
    it=it.rename(columns={"ground":"low","canopy":"high"});it["forest"]="Apennines";it["method"]="acoustic";it["effort_ratio"]=1.
    f=pd.concat([f,it],ignore_index=True)
    f=f[f.species.isin(hs.species)&((f.low+f.high)>=5)].copy()
    f.loc[f.forest=="Catuaba","effort_ratio"]=.25
    need(len(f)==159 and f.species.nunique()==89 and f.forest.nunique()==13,"panel roster")
    need(not f.duplicated(["method","forest","species"]).any(),"duplicate panels")
    n=f.low+f.high;cap=np.minimum(n,30);hi=cap*f.high/n+.5;lo=cap*f.low/n+.5
    f["eta"]=np.log(hi/lo)-np.log(f.effort_ratio);f["variance"]=1/hi+1/lo
    rows=[]
    for i,sha in enumerate(q["source_blobs"]["chunks"],1):
        p=blob(HERE/f"range_runs_{i:02d}.json",sha)
        rows.extend(json.loads(p.read_text())["rows"])
    need(len(rows)==89 and len({r["species"] for r in rows})==89,"range roster")
    masks={}
    for r in rows:
        m=np.zeros(N,bool)
        for i in range(0,len(r["runs"]),2):
            st,ln=r["runs"][i:i+2];need(0<=st<st+ln<=N,"range bounds");m[st:st+ln]=True
        need(m.sum()==r["cells"],"range count");masks[r["species"]]=m
    need(sum(v.sum() for v in masks.values())==92272,"range total")
    # verify the previous pair overlap audit again
    p=pd.read_csv(blob(PARENT/"niche_complementarity/horizontal_pairs.csv",BLOBS["prior_pairs"]))
    need(len(p)==821 and all((masks[r.a]&masks[r.b]).sum()==r.shared_cells for r in p.itertuples()),"prior overlap")
    zold=pd.read_csv(blob(HERE/"species_profiles.csv","088e906d4d98a40858cab2a852e40706e7e17bb5"))
    cellsold=pd.read_csv(blob(HERE/"cell_geography.csv","127c54eb88591dd04828b7d1c660227e3f3ccf97"))
    return f,names,K,masks,zold,cellsold
def make_panel(method,f,names,K,masks,zold,cellsold):
    p=f[f.method==method].sort_values(["forest","species"]).reset_index(drop=True)
    ro=sorted(p.species.unique());need((len(p),len(ro))==((76,44) if method=="acoustic" else (83,51)),"method counts")
    ix=[names.index(s) for s in ro];pi=[names.index(s) for s in p.species]
    C=K[np.ix_(ix,ix)];n=len(ro)
    # Explicit forest-centering and equal forest averaging linear operator.
    F=np.eye(len(p))
    for g in p.groupby("forest").indices.values():F[np.ix_(g,g)]-=1/len(g)
    A=np.zeros((n,len(p)))
    for i,s in enumerate(ro):
        j=np.flatnonzero(p.species.to_numpy()==s);A[i,j]=1/len(j)
    L=A@F;z=L@p.eta.to_numpy()
    old=zold[zold.method==method].set_index("species").loc[ro]
    err=float(np.max(abs(z-old.relative_upper_logodds.to_numpy())))
    need(err<1e-10,"profile replay")
    need(np.array_equal(np.stack([masks[s] for s in ro]).sum(1),old.range_cells.to_numpy()),"profile range counts")
    M=np.stack([masks[s] for s in ro],axis=1).astype(float);rich=M.sum(1)
    admitted=rich>=3;W=M[admitted]/rich[admitted,None];d=W@(z*z)-(W@z)**2
    prior=cellsold[cellsold.method==method].sort_values("cell")
    need(np.array_equal(np.flatnonzero(admitted),prior.cell.to_numpy()),"old cell keys")
    derr=float(np.max(abs(d-prior.within_variance.to_numpy())))
    need(derr<1e-10,"old variance replay")
    tau,frac=(2.117000017,.7) if method=="acoustic" else (3.080216849,.9)
    cov=tau*frac*K[np.ix_(pi,pi)]+np.diag(tau*(1-frac)+p.variance.to_numpy())
    chol=cholesky(cov,lower=True)
    rng=np.random.default_rng(20261203+(method=="capture"))
    Z=L@chol@rng.standard_normal((len(p),4999))
    return ro,C,M,rich,z,Z,{"profile_error":err,"cell_error":derr,"cholesky_error":float(np.max(abs(chol@chol.T-cov)))}
def weights(d):
    # equal region, then block, then cells
    nr=d.region.nunique();nb=d.groupby("region").block.nunique();nc=d.groupby("block").size()
    w=np.array([1/(nr*nb[r]*nc[b]) for r,b in zip(d.region,d.block)])
    need(abs(w.sum()-1)<1e-12,"weights");return w
def base(d):
    c=["log_richness","mpd","bio1","bio4","bio5","bio6","bio12","bio15"]+["log_local_"+s for s in ["bio1","bio4","bio5","bio6","bio12","bio15"]]+["mean10","log_sd10","log1p_RH98","cover","log1p_PAI","lower_PAVD_fraction","mean_log1p_RH98_count","mean_log1p_PAVD_count","climate_area","GEDI_area"]
    # Each region gets a separate intercept and within-region linear trend.
    X=d[c].to_numpy(float);labels=list(c)
    for r in sorted(d.region.unique()):
        m=(d.region==r).to_numpy(float)
        X=np.column_stack([X,m,m*d.row,m*d.col]);labels+=["region_"+r,"row_"+r,"col_"+r]
    return X,labels
def standardized(X,w):
    mu=w@X;sd=np.sqrt(w@((X-mu)**2));safe=np.where(sd>1e-12,sd,1)
    return (X-mu)/safe,mu,safe
def contrast(d,W,z,Z):
    w=weights(d);X,labels=base(d);X,_,_=standardized(X,w)
    eta=d.eta.to_numpy(float);e=(eta-w@eta)/np.sqrt(w@((eta-w@eta)**2))
    A=np.column_stack([np.ones(len(d)),X]);Aw=A*np.sqrt(w[:,None]);r=np.linalg.lstsq(Aw,e*np.sqrt(w),rcond=1e-10)
    v=e-A@r[0];rank=int(r[2]);den=float(w@(v*v));a=w*v/den if den>0 else w*0
    out={"cells":len(d),"blocks":d.block.nunique(),"regions":d.region.nunique(),"rank":rank,"eta_residual_sd":float(np.sqrt(den))}
    sv=r[3];out["condition_nonzero"]=float(sv[0]/sv[rank-1]) if rank else None
    if den<.01 or rank>=d.block.nunique():return {**out,"status":"MODEL_SUPPORT_STOP"}
    D=(W@(z*z)-(W@z)**2)/np.var(z);obs=float(a@D)
    B=np.diag(W.T@a)-W.T@(W*a[:,None]);sim=np.einsum("ij,ij->j",Z,B@Z)/np.var(Z,axis=0)
    direct=float(z@B@z/np.var(z))
    need(abs(obs-direct)<1e-10 and np.isfinite(sim).all(),"quadratic replay")
    return {**out,"status":"EVALUATED","beta":obs,"null_mean":float(sim.mean()),"null_interval":np.quantile(sim,[.025,.975]).tolist(),"p_upper":float((1+(sim>=obs).sum())/5000),"matrix_replay_error":abs(obs-direct),"null_draws":len(sim)}
def cv(d,D):
    X,labels=base(d);eta=d.eta.to_numpy(float);coords=d[["row","col"]].to_numpy(float)
    regions=d.region.to_numpy();blocks=d.block.to_numpy();pred=np.full((len(d),2),np.nan);stops=0
    for b in sorted(set(blocks)):
        te=blocks==b;near=cKDTree(coords[te]).query(coords,p=np.inf)[0]<=1
        tr=(~te)&(~near)
        if tr.sum()<100 or len(set(blocks[tr]))<10 or not set(regions[te]).issubset(set(regions[tr])):stops+=1;continue
        need(not np.any(tr&te) and not near[tr].any(),"spatial leakage")
        w=weights(d.loc[tr]);w=w*tr.sum();w0=w/w.sum()
        for j in (0,1):
            Q=X if j==0 else np.column_stack([X,eta]);Qt,mu,sd=standardized(Q[tr],w0)
            # region indicator columns are not scaled; center but preserve unit coding.
            for k,label in enumerate(labels):
                if label.startswith("region_"):sd[k]=1;Qt[:,k]=Q[tr,k]-mu[k]
            A=np.column_stack([np.ones(tr.sum()),Qt]);B=np.column_stack([np.ones(te.sum()),(Q[te]-mu)/sd])
            pen=np.diag([0]+[1]*(A.shape[1]-1))
            beta=np.linalg.solve(A.T@(w[:,None]*A)+pen,A.T@(w*D[tr]))
            pred[te,j]=B@beta
    held=np.isfinite(pred).all(1);res={"coverage":float(held.mean()),"held_cells":int(held.sum()),"stopped_blocks":stops}
    if not held.any():return {**res,"status":"SUPPORT_STOP"}
    o=d.loc[held,["region","block"]].copy();o["B"]=(D[held]-pred[held,0])**2;o["E"]=(D[held]-pred[held,1])**2
    g=o.groupby(["region","block"])[["B","E"]].mean().reset_index();g["gain"]=g.B-g.E
    rr=g.groupby("region")[["B","E","gain"]].mean()
    gain=float(rr.gain.mean());omit=[float(rr.drop(index=r).gain.mean()) for r in rr.index] if len(rr)>1 else []
    rbc=g.groupby("region").block.nunique()
    res.update(status="EVALUATED" if held.mean()>=.8 and len(rr)==d.region.nunique() and rbc.min()>=8 else "SUPPORT_LIMITED",mse_baseline=float(rr.B.mean()),mse_eta=float(rr.E.mean()),gain=gain,
        positive_blocks=int((g.gain>0).sum()),blocks=len(g),regional_gains=rr.gain.to_dict(),region_omission_range=[min(omit),max(omit)] if omit else None,
        held_blocks_by_region=rbc.to_dict())
    res["pass"]=bool(res["status"]=="EVALUATED" and gain>0 and res["positive_blocks"]>=math.ceil(.8*len(g)) and omit and min(omit)>0)
    return res
def method_analysis(method,env,f,names,K,masks,zold,cellsold):
    ro,C,M,rich,z,Z,audit=make_panel(method,f,names,K,masks,zold,cellsold)
    summaries=[];cells=[]
    for cut in (3,5):
        all_d=env[rich[env.cell.to_numpy()]>=cut].copy().reset_index(drop=True)
        all_m=M[all_d.cell.to_numpy()];all_r=all_m.sum(1);all_d["richness"]=all_r
        all_d["log_richness"]=np.log(all_r)
        all_d["mpd"]=np.einsum("ij,ij->i",all_m,all_m@(1-C))/(all_r*(all_r-1))
        for s in ("bio1","bio4","bio5","bio6","bio12","bio15"):all_d["log_local_"+s]=np.log1p(all_d["local_"+s])
        all_d["log_sd10"]=np.log1p(all_d.sd10)
        X,_=base(all_d);finite=np.isfinite(X).all(1)&np.isfinite(all_d.eta)
        all_d=all_d.loc[finite].reset_index(drop=True);all_m=all_m[finite]
        support=[]
        for r in sorted(env.region.unique()):
            ix=(all_d.region==r).to_numpy();n=int(ix.sum());nb=all_d.loc[ix,"block"].nunique();ns=int((all_m[ix].sum(0)>0).sum())
            support.append({"region":r,"cells":n,"blocks":nb,"species":ns,"admit":bool(n>=30 and nb>=8 and ns>=8)})
        regions=[r["region"] for r in support if r["admit"]]
        use=all_d.region.isin(regions).to_numpy()
        d=all_d.loc[use].reset_index(drop=True);m=all_m[use];w=m/m.sum(1)[:,None] if len(m) else m
        D=(w@(z*z)-(w@z)**2)/np.var(z) if len(m) else np.array([])
        r={"minimum_richness":cut,"support":support,"admitted_regions":regions,"admitted_cells":len(d),"admitted_species":int((m.sum(0)>0).sum()),"status":"SUPPORT_STOP"}
        if len(d):
            dd=d[["region","block","row","col","cell","richness","mpd","eta"]].copy();dd["method"]=method;dd["minimum_richness"]=cut;dd["relative_vertical_diversity"]=D;cells.append(dd)
        if len(regions)>=2:
            r["primary"]=contrast(d,w,z,Z);r["status"]=r["primary"]["status"]
            r["regional"]={}
            for region in regions:
                ix=(d.region==region).to_numpy();r["regional"][region]=contrast(d.loc[ix].reset_index(drop=True),w[ix],z,Z)
            r["omission"]={}
            for region in regions:
                ix=(d.region!=region).to_numpy();r["omission"][region]=contrast(d.loc[ix].reset_index(drop=True),w[ix],z,Z)
            if cut==3:r["spatial_prediction"]=cv(d,D)
        summaries.append(r)
    return {"method":method,"profile_species":len(ro),"audit":audit,"settings":summaries},cells
def main():
    p=argparse.ArgumentParser();p.add_argument("--terrain",type=Path,required=True);p.add_argument("--climate",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    env=env_load(a.terrain,a.climate);f,names,K,masks,zold,cellsold=inputs()
    results=[];maps=[]
    for method in METHODS:
        r,c=method_analysis(method,env,f,names,K,masks,zold,cellsold);results.append(r);maps+=c
    primary=[r["settings"][0] for r in results]
    pvals=[r.get("primary",{}).get("p_upper",1.) for r in primary]
    order=np.argsort(pvals);adj=np.zeros(2);adj[order[0]]=min(1,2*pvals[order[0]]);adj[order[1]]=max(adj[order[0]],pvals[order[1]])
    for i,r in enumerate(primary):
        r["p_holm"]=float(adj[i]) if r["status"]=="EVALUATED" else None
        r["association_pass"]=bool(r["status"]=="EVALUATED" and r["primary"]["beta"]>0 and adj[i]<.05 and all(s.get("status")=="EVALUATED" and s["beta"]>0 for s in r.get("regional",{}).values()))
    o={"status":"COMPLETE","environment_cells":len(env),"environment_regions":env.groupby("region").size().to_dict(),"environment_blocks":int(env.block.nunique()),"sources":ENV_SHA,"results":results}
    if maps:pd.concat(maps,ignore_index=True).to_csv(a.out/"matched_cells.csv",index=False)
    (a.out/"result.json").write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("STRUCTURE_DIVERSITY_RESULT "+json.dumps(o,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
