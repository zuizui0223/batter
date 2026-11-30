"""V50: fixed within-block mapped forest association; census before outcomes."""
import collections as C
import hashlib, io, json, os, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
from scipy.linalg import cho_factor, cho_solve
from macro_fd_v4_global_ranges import read_ranges, wing, REGIONS
from macro_fd_v5_structure import check_overlap, edges, climate, gedi, BIO
from macro_fd_v34_global_sensory_geography import source, cohort
from macro_fd_v16_batamp_structure import CLIM_HASH, ENV_HASH
from macro_fd_v10_phylo import tree_source, norm

ROOT = Path(__file__).resolve().parent
OUT = Path("macro_fd_v50_result.json")
MODELS = ["N", "B", "W", "A", "AW", "A2"]
RESP = ["log1p_RH98", "bottom_half_PAVD"]
BASE = ["log_BM", "log_global_range_cells"] + ["delta_bio"+str(i) for i in BIO] + ["delta_cover", "delta_log1p_PAI", "delta_abs_lat"]
WING = ["log_AR", "log_WL"]
ACOUSTIC = ["log_PF", "log_duration", "log_band"]
SEED = 20261130
RIDGE = .1

def save(o):
    OUT.write_text(json.dumps(o, indent=2, allow_nan=False, default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V50_STAGE", o["status"], flush=True)

def sha(b): return hashlib.sha256(b).hexdigest()

def prior_v34(o):
    url = "https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15311020232/zip"
    with requests.get(url, headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"}, stream=True, timeout=(20,60)) as r:
        r.raise_for_status()
        b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            assert len(b)<=2*1024**2, "V34 artifact cap"
    assert sha(b)=="94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        raw=z.read("macro_fd_v34_result.json")
    assert sha(raw)=="2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1"
    p=json.loads(raw)
    assert p["status"]=="COMPLETE" and not p["geometry_pass"] and not p["structure_pass"]
    o["v34_replay_artifact"]={"id":15311020232,"zip_sha256":sha(b),"result_sha256":sha(raw)}
    return p

def match_blocks(M, reg, rc, available, grain, nm):
    # Counts only; no environmental outcomes are constructed until all support gates pass.
    plan={}
    for region in REGIONS:
        ids=np.flatnonzero(available & (reg==region))
        groups=C.defaultdict(list)
        for i in ids: groups[tuple(rc[i]//grain)].append(i)
        for key, cells in sorted(groups.items()):
            ix=np.asarray(cells,int)
            if len(ix)<6: continue
            inside=M[:,ix].sum(1)
            for s in np.flatnonzero((inside>=3)&(len(ix)-inside>=3)):
                q=M[s,ix]
                plan.setdefault((nm[s],region),[]).append((ix[q],ix[~q]))
    counts={k:(len(v),sum(len(a) for a,b in v),sum(len(b) for a,b in v)) for k,v in plan.items()}
    keep={k:v for k,v in plan.items() if counts[k][0]>=3 and min(counts[k][1:])>=15}
    return keep, counts

def support(keys, fam):
    names={n for n,r in keys}
    genera={n.split("_")[0] for n in names}
    families={fam[n] for n in names}
    regions={}
    for r in REGIONS:
        a={n for n,k in keys if k==r}
        regions[r]={"species":len(a),"genera":len({n.split("_")[0] for n in a})}
    passed=len(names)>=40 and len(genera)>=20 and len(families)>=8 and all(x["species"]>=10 and x["genera"]>=5 for x in regions.values())
    return {"rows":len(keys),"species":len(names),"genera":len(genera),"families":len(families),"regions":regions,"pass":passed}

def phylo_cov(trees,names):
    ix={n:i for i,n in enumerate(names)}
    cov=[]
    for t in trees:
        tips={}
        def scan(c,depth):
            if not c.clades:
                n=norm(str(c.name).strip("'"+chr(34)))
                assert n not in tips
                tips[n]=depth
            for child in c.clades:
                z=child.branch_length
                assert z is not None and np.isfinite(z) and z>=0
                scan(child,depth+z)
        scan(t.root,0.)
        assert len(tips)==5831 and set(names)<=set(tips)
        d=np.array([tips[n] for n in names])
        assert d.min()>40 and np.ptp(d)<=.05
        K=np.zeros((len(names),len(names)))
        def descend(c,is_root=False):
            if not c.clades:
                n=norm(str(c.name).strip("'"+chr(34)))
                v=[ix[n]] if n in ix else []
            else:
                v=[i for child in c.clades for i in descend(child)]
            if v and not is_root: K[np.ix_(v,v)]+=c.branch_length
            return v
        assert sorted(descend(t.root,True))==list(range(len(names)))
        assert np.allclose(np.diag(K),d,atol=1e-8)
        K/=np.sqrt(np.outer(d,d))
        assert np.linalg.eigvalsh(K).min()>=-1e-8 and np.allclose(np.diag(K),1)
        cov.append(K)
    assert len(cov)==20
    return np.mean(cov,axis=0)

def make_rows(keys, plan, nm, fam, M, env, reg, available, traits, totals):
    ix={n:i for i,n in enumerate(nm)}
    out=[]
    for n,r in sorted(keys):
        pairs=plan[n,r]
        dif=np.array([env[i].mean(0)-env[j].mean(0) for i,j in pairs])
        # Equal mixed-block weights, same cells for all outcomes and controls.
        delta=dif.mean(0)
        raw=env[available & (reg==r) & M[ix[n]]].mean(0)
        tr=traits.loc[n]
        row={"species":n,"genus":n.split("_")[0],"family":fam[n],"region":r,
             "mixed_blocks":len(pairs),"inside_cells":sum(len(i) for i,j in pairs),"outside_cells":sum(len(j) for i,j in pairs),
             "raw_log1p_RH98":raw[0],"raw_bottom_half_PAVD":raw[1]}
        row.update(dict(zip(RESP,delta[:2])))
        row.update(dict(zip(BASE[2:],delta[2:])))
        row.update(dict(zip(["log_BM"]+WING+ACOUSTIC,np.log(tr.to_numpy(float)))))
        row["log_global_range_cells"]=np.log(totals[ix[n]])
        out.append(row)
    return pd.DataFrame(out)

def weights(df):
    # One row per species-region.
    assert not df.duplicated(["region","species"]).any()
    ng=df.groupby("region").genus.transform("nunique").to_numpy()
    ns=df.groupby(["region","genus"]).species.transform("size").to_numpy()
    w=1/(df.region.nunique()*ng*ns)
    assert abs(w.sum()-1)<1e-10
    return w

def linear_kernel(x,tr,te,w):
    mu=w@x[tr]
    sd=np.sqrt(w@((x[tr]-mu)**2))
    if not np.all(sd>1e-12): raise ValueError("frozen fold predictor variance")
    z=(x[tr]-mu)/sd;zt=(x[te]-mu)/sd
    return z@z.T/z.shape[1],zt@z.T/z.shape[1]

def krr(K,Kt,H,Ht,y,w,verify=False):
    Q=K+np.diag(RIDGE/w)
    c=cho_factor(Q, lower=True, check_finite=True)
    q=cho_solve(c,np.c_[H,y])
    h=q[:,:H.shape[1]];z=q[:,H.shape[1]:]
    b=np.linalg.solve(H.T@h,H.T@z)
    a=z-h@b
    assert np.max(np.abs(Q@a+H@b-y))<1e-8
    assert np.max(np.abs(H.T@a))<1e-8
    pred=Ht@b+Kt@a
    if verify:
        kkt=np.block([[Q,H],[H.T,np.zeros((H.shape[1],H.shape[1]))]])
        coef=np.linalg.solve(kkt,np.vstack([y,np.zeros((H.shape[1],y.shape[1]))]))
        assert np.allclose(pred,np.c_[Kt,Ht]@coef,atol=1e-9,rtol=1e-9)
    return pred

def selftest():
    # Explicit train/test kernel and direct KKT solver; weights checked.
    d=pd.DataFrame({"region":["a","a","a","b"],"genus":["g","g","h","g"],"species":["g_a","g_b","h_a","g_a"]})
    assert np.allclose(weights(d),[.125,.125,.25,.5])
    z=np.arange(6,dtype=float)[:,None]
    tr=np.array([0,1,2,3]);te=np.array([4,5])
    w=np.full(4,.25);K,Kt=linear_kernel(z,tr,te,w)
    H=np.ones((4,1));Ht=np.ones((2,1));y=np.c_[z[tr,0],2*z[tr,0]]
    p=krr(K,Kt,H,Ht,y,w,True)
    assert p.shape==(2,2) and np.allclose(p[:,1],2*p[:,0])
    M=np.zeros((1,50),bool);M[0,::2]=True
    rc=np.array([[i//10,i%10] for i in range(50)])
    rr=np.repeat("Europe",50)
    pl,ct=match_blocks(M,rr,rc,np.ones(50,bool),5,["g_a"])
    assert ct["g_a","Europe"][0]==2 and not pl
    print("V50_SELFTEST_PASS",flush=True)

def score(df, phy, names):
    d=df.reset_index(drop=True)
    n=len(d);rg=np.array(d.region);gen=np.array(d.genus)
    H=pd.get_dummies(d.region,dtype=float).reindex(columns=list(REGIONS),fill_value=0).to_numpy()
    idx={v:i for i,v in enumerate(names)}
    sp=np.array([idx[v] for v in d.species])
    P=phy[np.ix_(sp,sp)]
    Y=d[RESP].to_numpy(float)
    XX={k:d[v].to_numpy(float) for k,v in [("B",BASE),("W",WING),("A",ACOUSTIC),("A2",ACOUSTIC[:2])]}
    pred=np.full((n,len(MODELS),2),np.nan);scale=np.full((n,2),np.nan)
    audit=[]
    for j,g in enumerate(sorted(set(gen))):
        tr=np.flatnonzero(gen!=g);te=np.flatnonzero(gen==g)
        assert not set(gen[tr])&set(gen[te])
        if set(rg[tr])!=set(REGIONS): raise ValueError("frozen fold training region missing")
        w=weights(d.iloc[tr]);y=Y[tr]
        v=w@((y-w@y)**2)
        if not np.all(v>1e-12): raise ValueError("frozen fold response variance")
        scale[te]=v
        h=H[tr];ht=H[te]
        b0=np.linalg.solve(h.T@(w[:,None]*h),h.T@(w[:,None]*y))
        pred[te,0]=ht@b0
        ker={k:linear_kernel(x,tr,te,w) for k,x in XX.items()}
        kb=ker["B"][0]+P[np.ix_(tr,tr)];kt=ker["B"][1]+P[np.ix_(te,tr)]
        for i,m in enumerate(MODELS[1:],1):
            terms={"B":[],"W":["W"],"A":["A"],"AW":["W","A"],"A2":["A2"]}[m]
            K=kb.copy();Kt=kt.copy()
            for t in terms: K+=ker[t][0];Kt+=ker[t][1]
            pred[te,i]=krr(K,Kt,h,ht,y,w,verify=j==0)
        audit.append({"held_genus":g,"train_rows":len(tr),"test_rows":len(te),"response_variance":v.tolist()})
    assert np.isfinite(pred).all() and np.isfinite(scale).all()
    raw=(pred-Y[:,None,:])**2
    loss=raw/scale[:,None,:]
    return pred,raw,loss,scale,audit

def gain(a):
    # Output order: RH98, PAVD, equal-endpoint mean.
    a=np.concatenate([a,a.mean(-1,keepdims=True)],axis=-1)
    comps=[("A_W","A","W"),("A_B","A","B"),("AW_A","AW","A"),("A2_W","A2","W")]
    out={}
    for k,new,old in comps:
        den=a[...,MODELS.index(old),:]
        if np.any(den<=1e-15): raise ValueError("degenerate comparator loss")
        out[k]=1-a[...,MODELS.index(new),:]/den
    return out

def summarize(df,raw,loss,need_equivalence):
    # Regional genus means; global resamples preserve genus identity across all regions.
    genera=sorted(df.genus.unique());regions=list(REGIONS)
    by=np.zeros((len(regions),len(genera),len(MODELS),2))
    present=np.zeros(by.shape[:2],bool)
    for i,r in enumerate(regions):
        for j,g in enumerate(genera):
            ix=np.flatnonzero((df.region.to_numpy()==r)&(df.genus.to_numpy()==g))
            if len(ix): by[i,j]=loss[ix].mean(0);present[i,j]=True
    rmean=by.sum(1)/present.sum(1)[:,None,None]
    m=rmean.mean(0)
    w=weights(df)
    assert np.allclose(m,np.einsum("i,ijk->jk",w,loss))
    rr=gain(rmean);gg=gain(m)
    loo=gain((rmean.sum(0)-rmean)/(len(regions)-1))
    rng=np.random.default_rng(SEED)
    draws=rng.multinomial(len(genera),np.full(len(genera),1/len(genera)),size=9999)
    den=draws@present.T.astype(int)
    ok=(den>0).all(1)
    if ok.mean()<.95: return {"status":"BOOTSTRAP_SUPPORT_STOP","valid_draws":int(ok.sum())}
    means=np.zeros((int(ok.sum()),len(MODELS),2))
    for i in range(len(regions)):
        means+=(draws[ok]@by[i].reshape(len(genera),-1)).reshape(-1,len(MODELS),2)/den[ok,i,None,None]/len(regions)
    boot=gain(means)
    ci={k:np.quantile(v,[.025,.5,.95,.975],axis=0) for k,v in boot.items()}
    gates={
        "A_W_joint_ge5pct":gg["A_W"][2]>=.05 and ci["A_W"][0,2]>0,
        "A_B_joint_ge5pct":gg["A_B"][2]>=.05 and ci["A_B"][0,2]>0,
        "A2_W_joint_positive":gg["A2_W"][2]>0,
        "PAVD_A_W_positive":gg["A_W"][1]>0 and ci["A_W"][0,1]>0,
        "PAVD_A_B_positive":gg["A_B"][1]>0 and ci["A_B"][0,1]>0,
        "height_A_W_nonnegative":gg["A_W"][0]>=0,
        "four_regions_A_W":int((rr["A_W"][:,2]>0).sum())>=4,
        "all_omit_region_A_W":bool(np.all(loo["A_W"][:,2]>0)),
    }
    if need_equivalence:gates["AW_A_upper95_lt5pct"]=ci["AW_A"][2,2]<.05
    return {"status":"SCORED","loss_order":RESP+["joint"],"mse_standardized":dict(zip(MODELS,m.tolist())),
            "mse_raw":dict(zip(MODELS,np.einsum("i,ijk->jk",w,raw).tolist())),
            "gains":{k:v.tolist() for k,v in gg.items()},"gain_bootstrap_quantiles_order":[.025,.5,.95,.975],
            "gain_bootstrap_quantiles":{k:v.tolist() for k,v in ci.items()},
            "valid_draws":int(ok.sum()),"regional_gains":{r:{k:v[i].tolist() for k,v in rr.items()} for i,r in enumerate(regions)},
            "omit_region_gains":{r:{k:v[i].tolist() for k,v in loo.items()} for i,r in enumerate(regions)},
            "gates":{k:bool(v) for k,v in gates.items()},"pass":bool(all(gates.values()))}

def main():
    o={"stage":"V50 relative mapped forest association","status":"START","primary_pass":False,
       "contract":"5239d44a8b4cb6511826d4110e6e00e27f8f6b38","clarification":"0a10eef34b8523a6c552c48809f52fdc75dad937",
       "limits":["range membership not occupancy or flight height","native-cell mapped range edges, not observed absences","same V34 sources, not independent observations","conditional bootstrap of frozen predictions","sampled GEDI latitude domain"]}
    try:
        selftest();check_overlap()
        o["status"]="PINNED_SOURCE_ADMISSION";save(o)
        prior=prior_v34(o);a=source(o);names,R,shape,crs,T=read_ranges(o);w=wing(o)
        nm=sorted(set(names)&set(a.index)&set(w.index))
        assert len(names)==1141 and nm==prior["roster"]["joint_names"] and len(nm)==161
        fam=a.loc[nm,"Family"].astype(str).str.strip().str.casefold().to_dict()
        assert len(set(fam.values()))==17 and len({n.split("_")[0] for n in nm})==71
        tt=a.loc[nm,["BM","PF","Call  Dur","Band"]].apply(pd.to_numeric,errors="coerce")
        # log order explicitly matches make_rows.
        traits=pd.DataFrame({"BM":tt.BM,"AR":w.loc[nm,"AR"],"WL":w.loc[nm,"WL_N_m2"],
                             "PF":tt.PF,"duration":tt["Call  Dur"],"Band":tt.Band},index=nm)
        valid=np.isfinite(traits).all(1)&(traits>0).all(1)
        o["trait_admission"]={"exact_v34_species":len(nm),"genera":71,"families":17,"positive_all_traits":int(valid.sum()),"invalid_names":traits.index[~valid].tolist(),"body_mass_unit":"g"}
        if not valid.all():o["status"]="TRAIT_SUPPORT_STOP";save(o);return
        idx={n:i for i,n in enumerate(names)}
        M=R[[idx[n] for n in nm]]
        totals=M.sum(1)
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        pj=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        lat0=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lat1=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        reg=np.full(len(rc),"other",dtype="U24")
        for name,(lo,hi,bot,top) in REGIONS.items():
            q=(lon>=lo)&(lon<=hi)&(lat>=bot)&(lat<top)
            assert np.all(reg[q]=="other");reg[q]=name
        tx,ty=edges(T,shape)
        o["status"]="CLIMATE_ACQUISITION";save(o);clim,cc=climate(o,tx,ty)
        old=json.loads((ROOT/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
        assert o["climate"]["sha256"]==CLIM_HASH and o["climate"]["members"]==old["climate"]["members"]
        o["status"]="GEDI_ACQUISITION";save(o);veg,vc=gedi(o,tx,ty)
        assert {k:t["sha256"] for k,t in o["GEDI"]["metrics"].items()}==ENV_HASH
        domain=(np.maximum(lat0,lat1)<=51.6)&(np.minimum(lat0,lat1)>=-51.6)&(cc>=.5)&(vc>=.5)&np.isfinite(clim).all(1)&np.isfinite(veg).all(1)&(veg[:,2]>0)
        forest=(veg[:,0]>5)&(veg[:,1]>=.3)
        k,_,census=cohort(M,R.sum(0),reg,rc,.2,domain)
        assert int(k.sum())==5526 and int((k&forest).sum())==1600
        available=domain&forest&np.isin(reg,list(REGIONS))
        o["v34_census"]={"cells":int(k.sum()),"woody":int((k&forest).sum()),"replayed":True}
        o["availability"]={r:int((available&(reg==r)).sum()) for r in REGIONS}
        plans={};counts={};o["support"]={}
        for grain in (5,10):
            plans[grain],counts[grain]=match_blocks(M,reg,rc,available,grain,nm)
            o["support"][str(grain)]=support(set(plans[grain]),fam)
        common=set(plans[5])&set(plans[10])
        exclude={n for n in nm if fam[n] in {"rhinolophidae","hipposideridae"} or n.split("_")[0]=="plecotus"}
        reduced={k for k in common if k[0] not in exclude}
        o["support"]["common"]=support(common,fam);o["support"]["excluded"]=support(reduced,fam)
        o["excluded_names"]=sorted(exclude)
        rows=[{"grain":g,"species":n,"region":r,"mixed_blocks":v[0],"inside_cells":v[1],"outside_cells":v[2],"grain_pass":(n,r) in plans[g],"common_pass":(n,r) in common} for g in (5,10) for (n,r),v in sorted(counts[g].items())]
        pd.DataFrame(rows).to_csv("macro_fd_v50_support.csv",index=False)
        o["status"]="SUPPORT_CENSUS_COMPLETE";save(o)
        if not o["support"]["common"]["pass"] or not o["support"]["excluded"]["pass"]:
            o["status"]="FROZEN_SUPPORT_STOP";save(o);return
        o["status"]="PHYLOGENY_ACQUISITION";save(o)
        phy=phylo_cov(tree_source(o),nm)
        np.savez_compressed("macro_fd_v50_phylo.npz",names=np.asarray(nm),cov=phy)
        # Outcome construction starts only here, after both support gates pass.
        env=np.c_[np.log1p(veg[:,0]),veg[:,3],clim,veg[:,1],np.log1p(veg[:,2]),np.abs(lat)]
        o["tests"]={};preds=[]
        for grain in (5,10):
            for tag,keys in [("common",common),("excluded",reduced)]:
                key=f"{tag}_{grain}"
                o["status"]="SCORING_"+key;save(o)
                df=make_rows(keys,plans[grain],nm,fam,M,env,reg,available,traits,totals)
                try: pred,raw,loss,scale,audit=score(df,phy,nm)
                except ValueError as e:
                    if str(e).startswith("frozen fold"):
                        o["status"]="FOLD_SUPPORT_STOP";o["failed_design"]=key;o["reason"]=str(e);save(o);return
                    raise
                test=summarize(df,raw,loss,need_equivalence=tag=="common")
                test["fold_audit"]=audit;o["tests"][key]=test
                df["cohort"]=tag;df["grain"]=grain
                for j,y in enumerate(RESP):
                    df["scale_"+y]=scale[:,j]
                    for i,m in enumerate(MODELS):df[m+"_"+y]=pred[:,i,j]
                preds.append(df)
                pd.concat(preds,ignore_index=True).to_csv("macro_fd_v50_predictions.csv",index=False)
                save(o)
        o["primary_pass"]=all(v.get("pass",False) for v in o["tests"].values())
        o["status"]="COMPLETE" if all(v["status"]=="SCORED" for v in o["tests"].values()) else "BOOTSTRAP_SUPPORT_STOP"
        save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:200]
        save(o);raise

if __name__=="__main__":main()
