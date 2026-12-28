#!/usr/bin/env python3
"""Functional displacement among adjacent potential assemblages; fixed regional environmental frame."""
import argparse,hashlib,io,itertools,json,math,subprocess,zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import rasterio
from scipy.linalg import null_space, solve_triangular
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

PIN="db6f0a5584ef5b0d899770d231476c6589cb16b8"
ENVZIP="0ea10c6f995336a24b3235c633858fabd42dc2a7dac4a6305c299dbc4b5a1dcd"
WINGZIP="fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09"
JOINTZIP="f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b"
N=142*360
CLIM=["bio1","bio4","bio5","bio6","bio12","bio15"]
VERT=["log1p_RH98","lower_PAVD_fraction","eta"]
LOCAL=["local_"+x for x in CLIM]
AMOUNT=["cover","log1p_PAI"]
SHOT=["mean_log1p_RH98_count","mean_log1p_PAVD_count"]
def need(x,m):
    if not x:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def archived(path,h,members):
    b=path.read_bytes();need(sha(b)==h,"archive "+path.name)
    out=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        need(z.testzip() is None,"CRC "+path.name)
        for name,expected in members:
            files=[k for k in z.namelist() if Path(k).name==name]
            need(len(files)==1,"member "+name)
            v=z.read(files[0]);need(sha(v)==expected,"member SHA "+name);out.append(v)
    return out
def ranges(path):
    git=lambda *args:subprocess.check_output(["git","-C",str(path),*args],timeout=120).decode()
    need(git("rev-parse","HEAD").strip()==PIN,"PHYLACINE commit")
    tree={}
    for ln in git("ls-tree","-r","HEAD","Data/Ranges/Current","Data/Ranges/Spatial_metadata.csv").splitlines():
        h,k=ln.split("\t",1);tree[k]=h.split()[2]
    need(sum(k.startswith("Data/Ranges/Current/") for k in tree)==5831,"source map inventory")
    def read(k):
        b=(path/k).read_bytes();need(blob(b)==tree[k],"map blob "+k);return b
    m="Data/Ranges/Spatial_metadata.csv"
    raw=read(m);need(blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1","metadata blob")
    d=pd.read_csv(io.BytesIO(raw));d=d[d["Order.1.2"]=="Chiroptera"].copy()
    need(len(d)==1162,"bat maps")
    names=[];families=[];mat=[];counts=[];zero=0
    for row in d[["Binomial.1.2","Family.1.2","Number.Cells.Current.Range"]].itertuples(index=False,name=None):
        name,fam,count=row
        with rasterio.MemoryFile(read("Data/Ranges/Current/"+name+".tif")) as mf,mf.open() as ds:
            need(ds.shape==(142,360) and ds.crs.to_epsg()==6933,"map shape/CRS")
            need(np.max(abs(np.asarray(tuple(ds.transform)[:6])-np.array([96486.27222222222,0,-17367529,0,-96514.95774647887,7348382])))<1e-6,"map transform")
            a=ds.read(1,masked=True);v=a.compressed()
            need(np.isfinite(v).all() and np.isin(v,[0,1]).all(),"binary map")
            x=(a.filled(0)==1).ravel();n=int(x.sum())
            need(n==int(count),"map count "+name)
        if n==0:zero+=1;continue
        names.append(name.lower());families.append(str(fam).lower());mat.append(x);counts.append(n)
    M=np.stack(mat)
    need(len(names)==1141 and zero==21 and int((M.sum(0)>0).sum())==15206,"map count replay")
    return names,families,M,{"positive_maps":len(names),"zero_maps":zero,"occupied_cells":int((M.sum(0)>0).sum()),"range_count_sum":int(M.sum())}
def traits(wraw,jraw,kraw):
    w=pd.read_csv(io.BytesIO(wraw));w["species"]=w["scientificName.iucn"].str.strip().str.replace(r"\s+","_",regex=True).str.lower()
    need(len(w)==280 and w.species.is_unique,"wing roster")
    cols=["AR","WL_N_m2","mass_g_physical"];need((w[cols]>0).all().all() and np.isfinite(w[cols]).all().all(),"wing traits")
    wing=pd.DataFrame(np.log(w[cols].to_numpy()),columns=["AR","WL","mass"],index=w.species)
    j=pd.read_csv(io.BytesIO(jraw)).query("design=='primary24' and cohort=='full'")
    cols=["log_AR","log_WL","log_BM","log_PF","log_duration","log_band"]
    need(len(j)==145 and j.species.nunique()==122 and j.groupby("species")[cols].nunique().max().max()==1,"joint roster")
    joint=j.drop_duplicates("species").set_index("species")[cols].copy()
    joint.columns=["AR","WL","mass","PF","duration","band"]
    z=np.load(io.BytesIO(kraw),allow_pickle=False);tips=list(z["names"].astype(str));K=z["cov"]
    need(K.shape==(160,160) and np.max(abs(K-K.T))<1e-9,"joint BM covariance")
    return {"wing":wing,"joint":joint},(tips,K)
def wts(d):
    nr=d.region.nunique();nb=d.groupby("region").blockpair.nunique();ne=d.groupby(["region","blockpair"]).size()
    w=np.array([1/(nr*nb[r]*ne[r,b]) for r,b in zip(d.region,d.blockpair)])
    need(abs(w.sum()-1)<1e-10,"weight sum");return w
def zscore(x,w):
    mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd=np.where(sd>1e-10,sd,1)
    return (x-mu)/sd,mu,sd
def env_features(env):
    E=env.copy()
    E["log_sd10"]=np.log1p(E.sd10)
    for k in LOCAL:E["log_"+k]=np.log1p(E[k])
    cols=CLIM+VERT+["mean10","log_sd10"]+AMOUNT+["log_"+k for k in LOCAL]+SHOT
    need(np.isfinite(E[cols]).all().all(),"finite environment")
    scaled=E[cols].copy()
    for r,ix in E.groupby("region").groups.items():
        x=E.loc[ix,cols].to_numpy();sd=x.std(0);need((sd>1e-10).all(),"environment variance")
        scaled.loc[ix,cols]=(x-x.mean(0))/sd
    return E,scaled
def make_edges(env,scaled,names,families,M,allM,T,K,cohort,setting):
    nsp=len(names);cell=env.cell.to_numpy();cnt=M[:,cell].sum(0);allcnt=allM[:,cell].sum(0);cov=np.divide(cnt,allcnt,out=np.zeros(len(cnt)),where=allcnt>0)
    minimum,coverage=(5,.2) if cohort=="wing" or setting=="richer" else (3,.1)
    ok=(cnt>=minimum)&(cov>=coverage)
    P=M[:,cell].T.astype(float)/np.maximum(cnt,1)[:,None]
    lookup={(r,int(a),int(b)):i for i,(r,a,b) in enumerate(zip(env.region,env.row,env.col))}
    offs=[(0,1),(1,0)]+([(1,1),(1,-1)] if setting=="queen" else [])
    gen=[s.split("_")[0] for s in names]
    def incidence(labels):
        u=sorted(set(labels));a=np.zeros((len(labels),len(u)))
        a[np.arange(len(labels)),[u.index(x) for x in labels]]=1
        return a
    Pg=P@incidence(gen);Pf=P@incidence(families)
    rows=[];D=[];ends=[];zero=defaultdict(int);census=defaultdict(int)
    for i,r in env.iterrows():
        if not ok[i]:continue
        for dr,dc in offs:
            j=lookup.get((r.region,int(r.row)+dr,int(r.col)+dc))
            if j is None or not ok[j]:continue
            census[r.region]+=1
            d=P[i]-P[j];tv=.5*np.abs(d).sum()
            if tv<=1e-12:zero[r.region]+=1;continue
            dd=d/tv
            need(abs(dd.sum())<1e-10 and abs(dd[dd>0].sum()-1)<1e-10,"replacement identity")
            delta=scaled.iloc[i]-scaled.iloc[j]
            rms=lambda cols:float(np.sqrt(np.mean(delta[cols].to_numpy()**2)))
            bi,bj=sorted((r.block,env.iloc[j].block));row={
                "region":r.region,"blockpair":bi+"|"+bj,"testblock":bi,"cell_a":int(cell[i]),"cell_b":int(cell[j]),
                "block_a":r.block,"block_b":env.iloc[j].block,"taxon_T":tv,
                "climate":rms(CLIM),"vertical":rms(VERT),"terrain":rms(["mean10","log_sd10"]),
                "amount":rms(AMOUNT),"local_climate":rms(["log_"+x for x in LOCAL]),
                "richness_ratio":abs(np.log(cnt[i]/cnt[j])),"log_richness":.5*(np.log(cnt[i])+np.log(cnt[j])),
                "genus_T":.5*np.abs(Pg[i]-Pg[j]).sum(),"family_T":.5*np.abs(Pf[i]-Pf[j]).sum(),
                "coverage":.5*(cov[i]+cov[j]),"coverage_diff":abs(cov[i]-cov[j]),
                "shot_diff":rms(SHOT),"shot_mean":float(.5*(scaled.iloc[i][SHOT].mean()+scaled.iloc[j][SHOT].mean())),
                "step":math.hypot(dr,dc),"row_step":dr,"col_step":abs(dc)}
            if K is not None:row["phylo_T"]=math.sqrt(max(0,float(d@K@d)))
            rows.append(row);D.append(dd);ends.append((i,j))
    d=pd.DataFrame(rows)
    if not len(d):return d,np.empty((0,nsp)),np.empty((0,2),int),[],{}
    D=np.stack(D);ends=np.array(ends)
    support=[]
    for reg in sorted(env.region.unique()):
        ii=(d.region==reg).to_numpy();ee=np.unique(ends[ii]);ns=int((M[:,cell[ee]].sum(1)>0).sum())
        nb=d.loc[ii,"blockpair"].nunique();nn=int(ii.sum())
        support.append({"region":reg,"eligible_cells":int((ok&(env.region==reg)).sum()),"all_edges":census[reg],"zero_edges":zero[reg],"positive_edges":nn,"blockpairs":nb,"species":ns,"admit":bool(nn>=50 and nb>=10 and ns>=10)})
    admit=[s["region"] for s in support if s["admit"]];ii=d.region.isin(admit).to_numpy()
    return d.loc[ii].reset_index(drop=True),D[ii],ends[ii],support,{"minimum_richness":minimum,"minimum_coverage":coverage}
BASE=["terrain","amount","local_climate","richness_ratio","log_richness","taxon_T","genus_T","family_T","coverage","coverage_diff","shot_diff","shot_mean","step","row_step","col_step"]
def matrix(d,cols,w,within=True):
    X=d[cols].to_numpy(float)
    if within:
        X=X.copy()
        for reg in d.region.unique():
            ii=(d.region==reg).to_numpy();X[ii]=zscore(X[ii],w[ii]/w[ii].sum())[0]
    else:X=zscore(X,w)[0]
    I=pd.get_dummies(d.region,dtype=float).to_numpy()
    return np.column_stack([I,X])
def effect_forms(d,D,cols):
    w=wts(d);names=cols+["climate","vertical"];X=matrix(d,names,w)
    WX=X*np.sqrt(w[:,None]);rank=int(np.linalg.matrix_rank(WX,tol=1e-10))
    if rank>=d.blockpair.nunique():return None,{"rank":rank,"reason":"rank >= blockpairs"}
    forms={};meta={"rank":rank,"blockpairs":int(d.blockpair.nunique())}
    for key in ("climate","vertical"):
        k=X.shape[1]-2+(key=="vertical")
        a=np.delete(X,k,axis=1);v=X[:,k]-a@np.linalg.lstsq(a*np.sqrt(w[:,None]),X[:,k]*np.sqrt(w),rcond=1e-10)[0]
        den=float(w@(v*v));meta[key+"_residual_sd"]=math.sqrt(max(0,den))
        if den<.01:return None,{**meta,"reason":"environment residual SD <.1"}
        g=w*v/den
        Q=D.T@(g[:,None]*D)
        forms[key]=Q
    return forms,meta
def calc(Q,Z,domains):
    v=np.sum(Z*(Q@Z),axis=0)
    return {k:float(v[ii].mean()) for k,ii in domains.items()}
def obs_effects(forms,Z,domains):
    out={k:calc(v,Z,domains) for k,v in forms.items()}
    if "call" in domains:out["specificity"]=(out["vertical"]["call"]-out["climate"]["call"])-(out["vertical"]["wing"]-out["climate"]["wing"])
    return out
def null_genus(forms,Z,domains,genus):
    rng=np.random.default_rng(20261203);groups=[np.flatnonzero(np.array(genus)==g) for g in sorted(set(genus))]
    perm=np.tile(np.arange(len(Z)),(4999,1))
    for ids in groups:
        if len(ids)>1:
            perm[:,ids]=ids[np.argsort(rng.random((4999,len(ids))),axis=1)]
    sims={}
    for name,Q in forms.items():
        V=[]
        for a in range(0,len(perm),128):
            z=Z[perm[a:a+128]]
            V.append(np.einsum("bik,ij,bjk->bk",z,Q,z,optimize=True))
        v=np.concatenate(V)
        sims[name]={k:v[:,ii].mean(1) for k,ii in domains.items()}
    if "call" in domains:sims["specificity"]=(sims["vertical"]["call"]-sims["climate"]["call"])-(sims["vertical"]["wing"]-sims["climate"]["wing"])
    return sims,{"genus_groups":len(groups),"movable_species":sum(len(g) for g in groups if len(g)>1)}
def null_bm(forms,Z,domains,K):
    L=np.linalg.cholesky(.5*K+.5*np.eye(len(K)));X=np.column_stack([np.ones(len(K)),Z[:,2]])
    W=solve_triangular(L,X,lower=True);Y=solve_triangular(L,Z,lower=True)
    Q=null_space(W.T);res=Q.T@Y;fitted=X@np.linalg.lstsq(W,Y,rcond=None)[0];A=L@Q
    need(np.max(abs(fitted+A@res-Z))<1e-8,"BM residual replay")
    rng=np.random.default_rng(20261204);out=[]
    for _ in range(4999):
        z=fitted+A@(rng.choice([-1,1],size=(len(res),1))*res[rng.permutation(len(res))])
        z[:,2]=Z[:,2]
        b=obs_effects(forms,z,domains);out.append(b["specificity"])
    return np.asarray(out)
def stats(v,obs,two=False):
    lo=(1+int((v<=obs).sum()))/5000;hi=(1+int((v>=obs).sum()))/5000
    return {"observed":obs,"null_mean":float(v.mean()),"null_interval":np.quantile(v,[.025,.975]).tolist(),"p":min(1,2*min(lo,hi)) if two else hi}
def cv(d,Y,ends,env,base):
    # Pair-assigned test block; remove all other pairs touching held block or its 1-cell buffer.
    cols=base+["climate","vertical"];X=d[cols].to_numpy(float);coords=env[["row","col"]].to_numpy()
    blocks=d.testblock.to_numpy();regions=d.region.to_numpy();epblock=env.block.to_numpy()[ends]
    pred=np.full((len(d),4,Y.shape[1]),np.nan);stops=0
    specs=[list(range(len(base))),list(range(len(base)))+[len(base)],list(range(len(base)))+[len(base)+1],list(range(len(cols)))]
    for b in sorted(set(blocks)):
        te=blocks==b
        heldcells=np.unique(ends[te])
        near=cKDTree(coords[heldcells]).query(coords,p=np.inf)[0]<=1
        tr=(~te)&(~np.any(epblock==b,axis=1))&(~near[ends].any(1))
        if tr.sum()<100 or d.loc[tr,"blockpair"].nunique()<10 or not set(regions[te]).issubset(set(regions[tr])):stops+=1;continue
        need(not np.any(tr&te) and not near[ends[tr]].any(),"held endpoint leakage")
        w=wts(d.loc[tr]);W=w*tr.sum()
        region_cols=sorted(set(regions[tr]))
        Itr=np.column_stack([regions[tr]==r for r in region_cols]).astype(float)
        Ite=np.column_stack([regions[te]==r for r in region_cols]).astype(float)
        for j,ix in enumerate(specs):
            A=X[:,ix];z,mu,sd=zscore(A[tr],w)
            B=np.column_stack([Itr,z]);C=np.column_stack([Ite,(A[te]-mu)/sd])
            pen=np.diag([0]*len(region_cols)+[1]*len(ix))
            beta=np.linalg.solve(B.T@(W[:,None]*B)+pen,B.T@(W[:,None]*Y[tr]))
            pred[te,j]=C@beta
    good=np.isfinite(pred).all((1,2))
    if not good.any():return {"status":"SUPPORT_STOP","coverage":0,"stops":stops}
    score=(Y[good,None,:]-pred[good])**2
    g=d.loc[good,["region","testblock"]].copy()
    ms=[]
    for j in range(4):
        for k in range(Y.shape[1]):g[f"{j}_{k}"]=score[:,j,k]
    g=g.groupby(["region","testblock"]).mean()
    rr=g.groupby(level=0).mean();vals=rr.mean().to_numpy().reshape(4,-1)
    bc=g.reset_index().groupby("region").testblock.nunique().to_dict()
    supported=good.mean()>=.8 and len(rr)==len(set(regions)) and min(bc.values())>=10
    out={"status":"EVALUATED" if supported else "SUPPORT_LIMITED","coverage":float(good.mean()),"stops":stops,"held_blocks":len(g),"blocks_by_region":bc,"mse":vals.tolist(),"increments":{}}
    for label,a,b in [("climate_given_vertical",2,3),("vertical_given_climate",1,3)]:
        rows=[]
        for k in range(Y.shape[1]):
            delta=g[f"{a}_{k}"]-g[f"{b}_{k}"];rg=delta.groupby(level=0).mean();gain=float(rg.mean())
            omit=[float(rg.drop(index=r).mean()) for r in rg.index] if len(rg)>1 else []
            pos=int((delta>0).sum())
            rows.append({"gain":gain,"positive_blocks":pos,"regions":rg.to_dict(),"omission_range":[min(omit),max(omit)] if omit else None,"pass":bool(supported and gain>0 and pos>=math.ceil(.8*len(g)) and omit and min(omit)>0)})
        out["increments"][label]=rows
    return out
def analyze(cohort,trait,env,scaled,allnames,families,allM,phy):
    ix=[i for i,s in enumerate(allnames) if s in trait.index];names=[allnames[i] for i in ix];fam=[families[i] for i in ix];M=allM[ix]
    T=trait.loc[names].to_numpy(float);need(np.isfinite(T).all() and (T.std(0)>0).all(),"trait matrix")
    Z=(T-T.mean(0))/T.std(0)
    domains={"wing":[0,1],"mass":[2]}
    K=None
    if cohort=="joint":
        domains["call"]=[3,4,5];tips,cov=phy;ids=[tips.index(s) for s in names];K=cov[np.ix_(ids,ids)]
    base=BASE+(["phylo_T"] if K is not None else [])
    out={"cohort":cohort,"source_species":len(trait),"mapped_species":len(names),"missing_names":sorted(set(trait.index)-set(names)),"families":len(set(fam)),"genera":len({s.split("_")[0] for s in names}),"domains":list(domains),"settings":[]}
    rows=[]
    for setting in ["rook","queen"]+(["richer"] if cohort=="joint" else []):
        d,D,ends,support,gates=make_edges(env,scaled,names,fam,M,allM,T,K,cohort,setting)
        r={"setting":setting,"support":support,"gates":gates,"status":"SUPPORT_STOP","edges":len(d)}
        if len(d)==0 or d.region.nunique()<3:out["settings"].append(r);continue
        r["species_in_admitted_edges"]=int((M[:,env.cell.to_numpy()[np.unique(ends)]].sum(1)>0).sum())
        f,meta=effect_forms(d,D,base);r["support_diagnostics"]=meta
        if f is None:out["settings"].append(r);continue
        Y=np.column_stack([((D@Z[:,ii])**2).mean(1) for ii in domains.values()])
        obs=obs_effects(f,Z,domains)
        # Direct WLS score check against quadratic form.
        X=matrix(d,base+["climate","vertical"],wts(d));w=wts(d);beta=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y*np.sqrt(w[:,None]),rcond=1e-10)[0]
        err=max(abs(beta[-2+j,k]-obs[name][domain]) for j,name in enumerate(["climate","vertical"]) for k,domain in enumerate(domains))
        need(err<1e-8,"matrix WLS replay")
        r.update(status="EVALUATED",effects=obs,matrix_replay_error=float(err),regional={},omission={})
        for reg in sorted(d.region.unique()):
            for label,ii in [("regional",(d.region==reg).to_numpy()),("omission",(d.region!=reg).to_numpy())]:
                dd=d.loc[ii].reset_index(drop=True);ff,mm=effect_forms(dd,D[ii],base)
                r[label][reg]={"status":"SUPPORT_STOP","diagnostics":mm} if ff is None else {"status":"EVALUATED","effects":obs_effects(ff,Z,domains),"diagnostics":mm}
        if setting=="rook":
            sims,info=null_genus(f,Z,domains,[s.split("_")[0] for s in names]);r["null_support"]=info
            r["null"]={a:{k:stats(v,obs[a][k]) for k,v in sims[a].items()} for a in ("climate","vertical")}
            if K is not None:
                r["null"]["specificity"]=stats(sims["specificity"],obs["specificity"],True)
                r["BM_specificity_sensitivity"]=stats(null_bm(f,Z,domains,K),obs["specificity"],True)
            r["prediction"]=cv(d,Y,ends,env,base)
            dd=d.copy();dd["cohort"]=cohort
            for k,name in enumerate(domains):dd[name+"_displacement"]=Y[:,k]
            rows.append(dd)
        out["settings"].append(r)
    return out,rows,names
def main():
    p=argparse.ArgumentParser();p.add_argument("--phylacine",type=Path,required=True);p.add_argument("--v78",type=Path,required=True);p.add_argument("--wing",type=Path,required=True);p.add_argument("--joint",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    eraw,=archived(a.v78,ENVZIP,[("full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95")])
    wraw,=archived(a.wing,WINGZIP,[("primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b")])
    jraw,kraw=archived(a.joint,JOINTZIP,[("macro_fd_v55b_predictions.csv","f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf"),("macro_fd_v55b_phylo.npz","d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69")])
    e=pd.read_csv(io.BytesIO(eraw));need(len(e)==2487 and e.block.nunique()==232 and not e.duplicated(["row","col"]).any(),"environment roster")
    e["cell"]=e.row*360+e.col;e,sc=env_features(e)
    nm,fam,M,audit=ranges(a.phylacine)
    ts,K=traits(wraw,jraw,kraw);results=[];rows=[];roster={}
    for cohort,t in ts.items():
        r,dd,nn=analyze(cohort,t,e,sc,nm,fam,M,K);results.append(r);rows+=dd;roster[cohort]=nn
    # Three predeclared tests. Do not replace a failed cohort with a sensitivity.
    first={r["cohort"]:r["settings"][0] for r in results}
    tests=[("wing_climate",first["wing"],"climate","wing"),("wing_vertical",first["wing"],"vertical","wing"),("joint_specificity",first["joint"],"specificity",None)]
    ps=[];testrows=[]
    for label,r,k,m in tests:
        n=r.get("null",{}).get(k,{}) if m is None else r.get("null",{}).get(k,{}).get(m,{})
        ps.append(n.get("p",1.));testrows.append({"test":label,"status":r["status"],**n})
    order=np.argsort(ps);adjust=np.zeros(3);mx=0
    for rank,i in enumerate(order):mx=max(mx,min(1,(3-rank)*ps[i]));adjust[i]=mx
    for i,r in enumerate(testrows):r["p_holm"]=float(adjust[i]) if r["status"]=="EVALUATED" else None
    result={"status":"COMPLETE","range_audit":audit,"environment_cells":len(e),"environment_blocks":int(e.block.nunique()),"results":results,"primary_tests":testrows}
    (a.out/"rosters.json").write_text(json.dumps(roster,indent=2)+"\n")
    if rows:pd.concat(rows,ignore_index=True).to_csv(a.out/"edges.csv",index=False)
    (a.out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FUNCTIONAL_BETA_RESULT "+json.dumps(result,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
