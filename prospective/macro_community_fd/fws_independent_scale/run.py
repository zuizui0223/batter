"""Independent FWS recorded-coordinate profile scale diagnostic; no altitude SDM."""
import hashlib,importlib.util,itertools,json,sys,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT.parent/"gedi_trait_macro_sdm"
sys.path.insert(0,str(PARENT))
# Reuse original audited public-source filters, and retain one existing metadata
# column for the predeclared <=1 second sensitivity. Do not publish raw positions.
orig=PARENT/"fws_coarse_profile_diagnostic_v1.py"
body=orig.read_bytes()
assert hashlib.sha1(b"blob "+str(len(body)).encode()+b"\0"+body).hexdigest()=="806797080964c1862f09c4566d462d86afef75a4"
s=body.decode()
old='d=d[block_ok&(hi<=51.6)][["species","Event_ID","Location_ID",*K,*B]].copy()'
new='d=d[block_ok&(hi<=51.6)][["species","Event_ID","Location_ID",*K,*B,"gps_seconds"]].copy()'
assert s.count(old)==1
legacy={"__name__":"fws_pinned","__file__":str(orig)}
exec(compile(s.replace(old,new),str(orig),"exec"),legacy)
legacy["GRAIN"]=1000
legacy["AREA"]=1e6
path=ROOT/"european_response_partition/scale_context/run.py"
spec=importlib.util.spec_from_file_location("fws_multiscale_context",path)
scale=importlib.util.module_from_spec(spec)
spec.loader.exec_module(scale)
GRAINS=(1,2,5,10);scale.GRAINS=GRAINS
OUT=Path("fws_independent_scale_result.json")
NAMES=["B","R1","R2","R5","R10"]
RIDGE=.1
SEED=20261202
K=["cell_x","cell_y"]

def save(out):
    OUT.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FWS_SCALE_STAGE="+out["status"],flush=True)

def make_pairs(d,coords,taxa):
    index=pd.DataFrame(coords,columns=K)
    index["ci"]=np.arange(len(index))
    assert not index.duplicated(K).any()
    df=d.merge(index,on=K,validate="many_to_one")
    df["close_gps"]=df.gps_seconds.abs()<=1
    # GPS sensitivity attaches to the actual species/event/site label, not an
    # arbitrary call representative or a new response-based pair selection.
    df=(df.groupby(["species","Event_ID","Location_ID","bx","by","ci"],sort=True,
                   as_index=False).close_gps.max())
    ix={s:i for i,s in enumerate(taxa)}
    rng=np.random.default_rng(20261126)
    rows=[];groups=[];groute=[];gblock=[];near=[]
    for key,v in df.groupby(["Event_ID","Location_ID","bx","by"],sort=True):
        by={n:w.set_index("ci").close_gps.sort_index() for n,w in v.groupby("species",sort=True)}
        for a,b in itertools.combinations(sorted(by),2):
            aa,bb=by[a],by[b]
            ca=np.repeat(aa.index.to_numpy(),len(bb));cb=np.tile(bb.index.to_numpy(),len(aa))
            good=ca!=cb;ca,cb=ca[good],cb[good]
            if not len(ca):continue
            if len(ca)>128:
                k=np.sort(rng.choice(len(ca),128,replace=False));ca,cb=ca[k],cb[k]
            g=len(gblock)
            gblock.append((int(key[2]),int(key[3])));groute.append(str(key[1]))
            groups.append(len(ca))
            rows.extend((ix[a],ix[b],int(x),int(y),g) for x,y in zip(ca,cb))
            near.extend((aa.loc[ca].to_numpy(bool)&bb.loc[cb].to_numpy(bool)).tolist())
    z=np.asarray(rows,dtype=int).reshape(-1,5)
    sa,sb,ca,cb,gi=z.T
    assert len(near)==len(z)
    assert np.array_equal(coords[ca]//200,coords[cb]//200)
    blocks=sorted(set(gblock),key=lambda k:hashlib.sha256(f"{k[0]},{k[1]}".encode()).hexdigest())
    lookup={k:i for i,k in enumerate(blocks)}
    gb=np.array([lookup[k] for k in gblock],dtype=int)
    block=gb[gi]
    route=np.array(groute)[gi]
    return dict(sa=sa,sb=sb,ca=ca,cb=cb,gi=gi,gb=gb,block=block,fold=block%5,
                route=route,near=np.asarray(near,bool),n=len(z),taxa=taxa)

def support(d,mask):
    return dict(comparisons=int(mask.sum()),taxa=int(len(np.unique(np.r_[d["sa"][mask],d["sb"][mask]]))),
                routes=int(len(set(d["route"][mask]))),blocks=int(len(set(d["block"][mask]))),
                endpoints=int(len(np.unique(np.r_[d["ca"][mask],d["cb"][mask]]))),
                folds=[int(np.count_nonzero(mask&(d["fold"]==k))) for k in range(5)])
def adequate(z):
    return z["comparisons"]>=300 and z["taxa"]>=6 and z["routes"]>=10 and z["blocks"]>=8 and z["endpoints"]>=30

def weight(d,mask):
    gn=np.bincount(d["gi"][mask],minlength=len(d["gb"]))
    bc=np.bincount(d["gb"][gn>0],minlength=int(d["block"].max())+1)
    w=1/(np.count_nonzero(bc)*bc[d["block"][mask]]*gn[d["gi"][mask]])
    assert abs(w.sum()-1)<1e-12
    return w

def fit(X,Y,w):
    def objective(beta):
        p=X@beta
        return float(w@np.logaddexp(0,-p)+RIDGE*(beta@beta)), X.T@(-w*expit(-p))+2*RIDGE*beta
    opt=minimize(objective,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",
                 options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
    assert opt.success or np.max(np.abs(opt.jac))<1e-6
    score=-np.logaddexp(0,-Y@opt.x)
    assert np.isfinite(score).all()
    return score

def evaluate(d,mask,baseline,profiles,tag):
    info={"tag":tag,"support":support(d,mask)}
    if not adequate(info["support"]):
        info["status"]="STOP_PRE_FIT_SUPPORT";return info
    n=len(d["taxa"]);A=np.eye(n)[d["sa"]]-np.eye(n)[d["sb"]]
    sc=np.full((d["n"],len(NAMES)),np.nan)
    folds=[];skips=[]
    for k in range(5):
        te=mask&(d["fold"]==k)
        tr=mask&(d["fold"]!=k)&~np.isin(d["route"],np.unique(d["route"][te]))
        train_labels=np.unique(np.r_[d["sa"][tr],d["sb"][tr]])
        te&=np.isin(d["sa"],train_labels)&np.isin(d["sb"],train_labels)
        st=support(d,tr);se=support(d,te)
        f={"fold":k+1,"train":st,"test":se}
        if not(st["comparisons"]>=300 and st["taxa"]>=6 and st["blocks"]>=6 and st["routes"]>=8 and se["comparisons"]>=10 and se["blocks"]>=1):
            skips.append(f);continue
        assert set(d["route"][tr]).isdisjoint(d["route"][te]) and set(d["block"][tr]).isdisjoint(d["block"][te])
        used=np.unique(np.r_[d["ca"][tr],d["cb"][tr]])
        def dif(raw):
            sd=raw[used].std(0);zero=sd<=1e-12;sd[zero]=1
            q=(raw[d["ca"]]-raw[d["cb"]])/sd;q[:,zero]=0
            assert np.isfinite(q[tr|te]).all()
            return q
        delta=dif(baseline)
        B=(A[:,:,None]*delta[:,None,:]).reshape(len(A),-1)
        w=weight(d,tr)
        x=np.ascontiguousarray(B[tr]);y=np.ascontiguousarray(B[te])
        sc[te,0]=fit(x,y,w)
        for j,g in enumerate(GRAINS,1):
            q=A*dif(profiles[g][:,None])
            sc[te,j]=fit(np.column_stack([x,q[tr]]),np.column_stack([y,q[te]]),w)
        f["scores"]=dict(zip(NAMES,map(float,weight(d,te)@sc[te])))
        folds.append(f)
        print("FWS_SCALE_FOLD",tag,k+1,se["comparisons"],flush=True)
    ok=np.isfinite(sc).all(1)
    info.update(folds=folds,skips=skips,scored_support=support(d,ok),
                scored_fraction=float(ok.sum()/mask.sum()))
    if len(folds)<3 or info["scored_support"]["blocks"]<8 or info["scored_fraction"]<.70:
        info["status"]="STOP_SCORED_SUPPORT";return info
    w=weight(d,ok);means=w@sc[ok]
    blocks=np.unique(d["block"][ok])
    blockmeans=[]
    for k in blocks:
        q=ok&(d["block"]==k)
        z=w[d["block"][ok]==k];blockmeans.append((z/z.sum())@sc[q])
    bm=np.array(blockmeans)
    assert np.allclose(bm.mean(0),means,atol=1e-12)
    boot=np.random.default_rng(SEED).integers(0,len(blocks),size=(9999,len(blocks)))
    contrasts={}
    for a,b in [(f"R{g}","B") for g in GRAINS]+[("R1",f"R{g}") for g in GRAINS[1:]]:
        i,j=NAMES.index(a),NAMES.index(b)
        z=bm[:,i]-bm[:,j];total=float(z.mean())
        om=(z.sum()-z)/(len(z)-1)
        contrasts[a+"-"+b]=dict(gain=total,positive_blocks=int((z>0).sum()),blocks=len(z),
            positive_folds=sum(f["scores"][a]>f["scores"][b] for f in folds),
            conditional_block95=np.quantile(z[boot].mean(1),[.025,.975]).tolist(),
            omit_one_min=float(om.min()),omit_one_max=float(om.max()))
    gates={key:bool(contrasts[key]["gain"]>0 and contrasts[key]["positive_folds"]>=4 and
                    contrasts[key]["omit_one_min"]>0 and contrasts[key]["conditional_block95"][0]>0)
           for key in ("R1-B","R1-R5","R1-R10")}
    info.update(status="COMPLETE",scores=dict(zip(NAMES,means.tolist())),neutral=-math.log(2),
                contrasts=contrasts,strong_gate=bool(len(folds)==5 and len(blocks)>=20 and
                  all(gates.values()) and means[1]>-math.log(2)),component_gates=gates)
    return info

def main():
    out=dict(status="START",scope="FWS road-receiver recorded-coordinate diagnostic, not validated 1km positional accuracy or habitat use",
             grains=list(GRAINS),fixed_ridge=RIDGE)
    save(out)
    try:
        out["status"]="SOURCE";save(out)
        d=legacy["source_rows"]()
        source=legacy["R"];out["source_attrition"]=source["source_attrition"]
        out["source_sha256"]=source["source_sha256"]
        out["relation_reconciliation"]=source["source_reconciliation"]
        assert source["source_attrition"][-1]["rows"]==9975
        prior=json.loads((PARENT/"FWS_COARSE_PROFILE_DIAGNOSTIC_RECEIPT_V1.json").read_text())
        taxa=sorted(v["species"] for v in prior["forest_comparison_support"]["taxon_support"] if v["eligible"])
        assert len(taxa)==9
        out["fixed_taxa"]=taxa
        d=d[d.species.isin(taxa)].copy()
        u=d[K].drop_duplicates().sort_values(K).reset_index(drop=True)
        coords=u.to_numpy(int)
        assert len(coords)>30
        out["original_support"]={"calls":len(d),"cells":len(u),"routes":int(d.Location_ID.nunique()),
          "event_count":int(d.Event_ID.nunique()),"gps_time_le1s_calls":int(d.gps_seconds.abs().le(1).sum())}
        out["status"]="NATIVE_GVSM";save(out)
        native=scale.fetch_gvsm(coords,out);arr=scale.integrate(coords,native,out)
        del native
        out["status"]="CLIMATE";save(out)
        clim=[(k,f"https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio/CHELSA_{k}_1981-2010_V.2.1.tif",.1,-273.15 if k in {"bio1","bio5","bio6"} else 0,None,True) for k in legacy["CLIM"]]
        c,cf=legacy["stack_to_cells"](u,clim,"climate")
        out["climate_source_windows"]=legacy["R"]["raster_source_windows"]
        out["status"]="LANDCOVER";save(out)
        lc,la=legacy["landcover"](u)
        out["landcover_source"]=legacy["R"]["LC100"]
        forest=(np.isfinite(c).all(1)&np.isfinite(lc).all(1)&(lc[:,:4].sum(1)>=.30)&
                np.isfinite(arr[1][0])&np.isfinite(arr[1][1])&(arr[1][1]>5))
        context=forest.copy()
        for g in GRAINS:context&=np.isfinite(arr[g][0])&np.isfinite(arr[g][1])
        out["environment_counts"]={"original_1km_cells":len(coords),"local_forest_cells":int(forest.sum()),
            "all_grain_supported_forest_cells":int(context.sum())}
        # Construct once on admitted *local* forest support, then restrict the
        # identical label pairs to common contexts, including same coarse cell.
        admitted=d.merge(u.loc[forest],on=K,validate="many_to_one")
        pair=make_pairs(admitted,coords,taxa)
        mask=context[pair["ca"]]&context[pair["cb"]]
        out["local_pair_support"]=support(pair,np.ones(pair["n"],bool))
        out["common_pair_support"]=support(pair,mask)
        if not adequate(out["common_pair_support"]):
            out["status"]="STOP_COMMON_CONTEXT_SUPPORT";save(out);return
        out["same_context_pair_fraction"]={str(g):float(np.mean(np.all(arr[g][2][pair["ca"][mask]]==arr[g][2][pair["cb"][mask]],axis=1))) for g in GRAINS}
        raw=np.column_stack([c,lc,*[arr[g][1] for g in GRAINS]])
        pp={g:arr[g][0] for g in GRAINS}
        out["status"]="FITTING_PRIMARY";save(out)
        out["primary"]=evaluate(pair,mask,raw,pp,"gps_time_le5s")
        out["status"]="FITTING_GPS_SENSITIVITY";save(out)
        out["gps_time_sensitivity"]=evaluate(pair,mask&pair["near"],raw,pp,"gps_time_le1s")
        out["status"]="COMPLETE";save(out)
        print("FWS_SCALE_FINAL="+json.dumps({k:out[k] for k in ("status","original_support","environment_counts","local_pair_support","common_pair_support","same_context_pair_fraction","primary","gps_time_sensitivity")},allow_nan=False),flush=True)
    except Exception as e:
        out["failed_at"]=out["status"];out["status"]="STOP";out["error_type"]=type(e).__name__
        out["error"]=str(e)[:220].replace("https://","[remote]/");save(out);raise
    finally:
        legacy["src"].P.unlink(missing_ok=True)

if __name__=="__main__":main()
