"""V43 measured-scale conditional observed-label diagnostic; original SDM gate remains closed."""
import hashlib,itertools,json,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from scipy.optimize import minimize
from scipy.special import expit
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from macro_fd_v42_measured_record_support import observations,sensor_files,aggregate_cells,domain_ok,census,K,GRAINS
from macro_fd_v31_within_landscape_structure import coverage,keyhash,src_hash
OUT=Path("v43_measured_scale.json")
MOD=("N","B","F1","F6","F12","F6_scaled","F12_scaled")
BASE=["bio1","bio4","bio5","bio6","bio12","bio15",*[f"worldcover_class_{i}_fraction" for i in (10,20,30,40,50)]]
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V43_STAGE="+o["status"],flush=True)
def data(o):
    d=observations(o);ct=d[K].drop_duplicates().sort_values(K).reset_index(drop=True)
    d=d.merge(ct.assign(cell_index=np.arange(len(ct))),on=K,validate="many_to_one")
    xy=ct[K].to_numpy(int);idx=d.cell_index.to_numpy(int)
    o["sources"]={"gedi":{}};o["status"]="DOWNLOAD";save(o)
    paths=sensor_files(o,"gedi");ok=domain_ok(xy,1,"gedi");features=[]
    with rasterio.Env(GDAL_CACHEMAX=256*1024**2):
        with rasterio.open(paths[0]) as a,rasterio.open(paths[1]) as b:
            for g in GRAINS:
                o["status"]="AGGREGATE_"+str(g);save(o)
                keys,inv=np.unique(xy//g,axis=0,return_inverse=True)
                v,dom,contained,visits=aggregate_cells(a,b,keys,g,"gedi")
                h,m,f=v.T
                valid=(h>=5)&np.isfinite(m)&dom&contained&(f>=.5)
                ok&=valid[inv]
                r=np.divide(m,h,out=np.full(len(h),np.nan),where=valid)
                features.append(np.c_[h[inv],f[inv],r[inv]])
    for p in paths:p.unlink()
    d=d[ok[idx]].copy()
    q=census(d)
    ref=json.loads((ROOT/"V42_MEASURED_RECORD_SUPPORT_RESULT.json").read_text())["support"]["gedi"]["common_grain_endpoints"]["50"]["all"]
    for k,val in ref.items():assert q[k]==val,(k,q[k],val)
    o["support_replay"]={k:v for k,v in q.items() if k!="species_support"}
    o["legacy_forest_support"]={k:v for k,v in census(d[d.legacy_forest]).items() if k!="species_support"}
    roster,rec=coverage(d);roster=sorted(roster);assert len(roster)==16
    d=d[d.label.isin(roster)].copy()
    env=d[["cell_index",*BASE]].drop_duplicates().sort_values("cell_index")
    assert not env.duplicated("cell_index").any()
    env[BASE]=env[BASE].apply(pd.to_numeric,errors="raise")
    assert np.isfinite(env[BASE].to_numpy()).all(),"existing local baseline incomplete on frozen V42 support"
    ix=env.cell_index.to_numpy(int);loc=np.full(len(ct),-1,int);loc[ix]=np.arange(len(ix))
    hfs=np.concatenate([z[ix,:2] for z in features],axis=1)
    ratio=np.column_stack([z[ix,2] for z in features])
    X=np.c_[env[BASE].to_numpy(float),hfs]
    assert np.isfinite(X).all() and np.isfinite(ratio).all() and (ratio>=0).all() and (ratio<=1+1e-8).all()
    d["endpoint"]=loc[d.cell_index.to_numpy(int)];assert (d.endpoint>=0).all()
    o["species_coverage"]=rec
    return d,roster,X,ratio,xy[ix]
def pairs(d,roster,X,ratio,xy):
    ids={s:i for i,s in enumerate(roster)}
    k=["dataset_key","year","bx","by"]
    f=d.drop_duplicates(["label","endpoint",*k]).sort_values([*k,"label","endpoint"])
    rng=np.random.default_rng(20261125)
    z=[];gb=[];gs=[]
    for key,part in f.groupby(k,sort=True):
        by={s:np.sort(a.endpoint.unique()) for s,a in part.groupby("label",sort=True)}
        for s,t in itertools.combinations(sorted(by),2):
            a,b=by[s],by[t];ca=np.repeat(a,len(b));cb=np.tile(b,len(a))
            valid=ca!=cb;ca=ca[valid];cb=cb[valid]
            if not len(ca):continue
            if len(ca)>128:
                ix=np.sort(rng.choice(len(ca),128,replace=False));ca,cb=ca[ix],cb[ix]
            gi=len(gb);gb.append((int(key[2]),int(key[3])));gs.append(str(key[0]))
            z.extend((ids[s],ids[t],int(a),int(b),gi) for a,b in zip(ca,cb))
    z=np.asarray(z,int);assert len(z)==92669
    sa,sb,ca,cb,gi=z.T
    assert np.array_equal(xy[ca]//200,xy[cb]//200)
    bs=sorted(set(gb),key=keyhash);ss=sorted(set(gs),key=src_hash)
    bi={v:i for i,v in enumerate(bs)};si={v:i for i,v in enumerate(ss)}
    group_block=np.array([bi[x] for x in gb]);block=group_block[gi];src=np.array([si[x] for x in gs])[gi]
    A=np.eye(len(roster))[sa]-np.eye(len(roster))[sb]
    return dict(sa=sa,sb=sb,ca=ca,cb=cb,gi=gi,group_block=group_block,block=block,src=src,A=A,X=X,ratio=ratio,nb=len(bs),ns=len(ss),ng=len(gb),xy=xy)
def weights(q,mask):
    gi=q["gi"];b=q["block"]
    gn=np.bincount(gi[mask],minlength=q["ng"])
    ngrp=np.bincount(q["group_block"][gn>0],minlength=q["nb"])
    w=1/(gn[gi[mask]]*ngrp[b[mask]]*len(np.unique(b[mask])))
    assert np.isclose(w.sum(),1)
    return w
def objective(beta,X,w):
    h=X@beta
    return float(w@np.logaddexp(0,-h)+.1*(beta@beta)),X.T@(-w*expit(-h))+.2*beta
def fit(q,tr,te):
    ca,cb,A=q["ca"],q["cb"],q["A"]
    used=np.unique(np.r_[ca[tr],cb[tr]])
    x=q["X"];sd=x[used].std(0);zero=sd<1e-12;sd[zero]=1
    x=(x-x[used].mean(0))/sd;x[:,zero]=0
    r=q["ratio"];rs=r[used].std(0);assert np.all(rs>1e-12)
    def design(mask):
        return np.ascontiguousarray((A[mask,:,None]*(x[ca[mask]]-x[cb[mask]])[:,None,:]).reshape(mask.sum(),-1))
    B=design(tr);Bt=design(te);w=weights(q,tr)
    s=[np.full(te.sum(),-math.log(2))]
    for j,scale in [(None,None),(0,rs[0]),(1,rs[0]),(2,rs[0]),(1,rs[1]),(2,rs[2])]:
        if j is None:a,b=B,Bt
        else:
            dr=(r[ca,j]-r[cb,j])/scale
            a=np.column_stack([B,A[tr]*dr[tr,None]])
            b=np.column_stack([Bt,A[te]*dr[te,None]])
        sol=minimize(objective,np.zeros(a.shape[1]),args=(a,w),method="L-BFGS-B",jac=True,options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
        assert sol.success and np.isfinite(sol.x).all() and np.max(abs(sol.jac))<1e-5
        s.append(-np.logaddexp(0,-b@sol.x))
    return np.column_stack(s)
def evaluate(q,strict):
    b=q["block"];s=q["src"];sa=q["sa"];sb=q["sb"];n=len(b);out={"folds":[],"omitted":[]}
    err=np.full((n,len(MOD)),np.nan)
    for k in range(5):
        for j in (range(5) if strict else [None]):
            te=(b%5==k)&((s%5==j) if strict else True)
            tr=(b%5!=k)&((s%5!=j) if strict else True)
            train_tax=set(np.r_[sa[tr],sb[tr]]);test_tax=set(np.r_[sa[te],sb[te]])
            rec={"block_fold":k,"provider_fold":j,"train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"train_blocks":len(set(b[tr])),"test_blocks":len(set(b[te])),"test_species":len(test_tax)}
            if tr.sum()<300 or te.sum()<10 or rec["train_blocks"]<10 or rec["test_blocks"]<3 or not test_tax<=train_tax:
                out["omitted"].append(rec);continue
            assert not set(b[tr])&set(b[te])
            if strict:assert not set(s[tr])&set(s[te])
            assert np.isnan(err[te]).all()
            err[te]=fit(q,tr,te)
            rec["scores"]=dict(zip(MOD,(weights(q,te)@err[te]).tolist()))
            out["folds"].append(rec)
    valid=np.isfinite(err).all(1);nb=len(set(b[valid]));ns=len(set(s[valid]))
    out.update(scored_pairs=int(valid.sum()),coverage=float(valid.mean()),blocks=nb,providers=ns,species=len(set(np.r_[sa[valid],sb[valid]])))
    admitted=(len(out["folds"])>=(12 if strict else 5) and (valid.mean()>=.8 if strict else valid.all()) and nb>=30 and ns>=10)
    if not valid.any():out.update(status="SUPPORT_STOP",primary_pass=False);return out
    mean=weights(q,valid)@err[valid]
    bs=[]
    for k in sorted(set(b[valid])):
        take=valid&(b==k);bs.append(weights(q,take)@err[take])
    bs=np.asarray(bs);assert np.allclose(bs.mean(0),mean)
    out["scores"]=dict(zip(MOD,mean.tolist()));out["contrasts"]={}
    for a,c in (("F1","B"),("F1","N"),("F1","F12"),("F1","F12_scaled"),("F1","F6"),("F1","F6_scaled"),("F6","B"),("F12","B")):
        i,j=MOD.index(a),MOD.index(c);v=bs[:,i]-bs[:,j]
        loo=(v.sum()-v)/(len(v)-1) if len(v)>1 else np.array([np.nan])
        fs=[f["scores"][a]-f["scores"][c] for f in out["folds"]]
        out["contrasts"][a+"_minus_"+c]={"gain":float(mean[i]-mean[j]),"positive_blocks":int((v>0).sum()),"positive_folds":sum(x>0 for x in fs),"block_gains":v.tolist(),"fold_gains":fs,"delete_one_block_min":float(loo.min()) if np.isfinite(loo).all() else None}
    c=out["contrasts"];z=c["F1_minus_F12"]
    out["status"]="SCORED" if admitted else "SUPPORT_STOP_PARTIAL"
    out["primary_pass"]=bool(admitted and all(c[k]["gain"]>0 for k in ("F1_minus_B","F1_minus_N","F1_minus_F12","F1_minus_F12_scaled")) and z["positive_blocks"]/nb>=.6 and z["positive_folds"]>=math.ceil(.8*len(out["folds"])) and z["delete_one_block_min"] is not None and z["delete_one_block_min"]>0)
    return out
def main():
    o={"status":"START","scope":"exploratory conditional recorded-label sorting; not primary SDM","original_sdm_admitted":False}
    save(o)
    try:
        d,roster,X,ratio,xy=data(o)
        o["status"]="PAIR_CONSTRUCTION";save(o);q=pairs(d,roster,X,ratio,xy)
        n=len(q["ca"]);ns=len(set(np.r_[q["sa"],q["sb"]]))
        o["pair_support"]={"pairs":n,"species":ns,"blocks":q["nb"],"providers":q["ns"],"groups":q["ng"],"endpoint_cells":len(set(np.r_[q["ca"],q["cb"]])),"same_context_pairs":{str(g):int(np.all(xy[q["ca"]]//g==xy[q["cb"]]//g,axis=1).sum()) for g in GRAINS}}
        if ns<10 or n<5000 or q["nb"]<30 or q["ns"]<10:
            o["status"]="SUPPORT_STOP";save(o);print("V43_RESULT="+json.dumps(o,allow_nan=False));return
        o["tests"]={}
        for mode in ("spatial","strict"):
            o["status"]="FIT_"+mode;save(o);o["tests"][mode]=evaluate(q,mode=="strict");save(o)
        o["primary_pass"]=all(v["primary_pass"] for v in o["tests"].values());o["status"]="COMPLETE";save(o)
        slim={"status":o["status"],"original_sdm_admitted":False,"support_replay":o["support_replay"],"pair_support":o["pair_support"],"primary_pass":o["primary_pass"],"tests":{k:{**{x:y for x,y in v.items() if x!="contrasts"},"contrasts":{a:{x:y for x,y in c.items() if x!="block_gains"} for a,c in v.get("contrasts",{}).items()}} for k,v in o["tests"].items()}}
        print("V43_RESULT="+json.dumps(slim,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
