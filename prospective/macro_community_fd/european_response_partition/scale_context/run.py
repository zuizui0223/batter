"""Compare complete-native-raster context (1-50 km) on fixed European 1-km recorded-label pairs.

This predicts which recorded bat label belongs to which site, NOT occupancy or
flight height. It uses fixed 200 km source/year comparisons and block splits.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window, from_bounds, transform as window_transform
from pyproj import Transformer
from scipy.optimize import minimize
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from eu.bootstrap import EuropeanModel

GRAINS = (1, 2, 5, 10, 25, 50)
RH = (10, 25, 50, 75, 90, 98)
SEED = 20261202
RIDGE = .1
OUT = Path("scale_context_result.json")
SOURCE = "https://data.source.coop/geoai-ucph/gvsm/mosaics/2020/"
FOREST_BOUND_N = 51.6
MIN_NATIVE = .95


def save(result):
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("SCALE_STAGE=" + result["status"], flush=True)


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def fixed_cells(m):
    """Recreate the 1796 immutable cell keys and their original index order."""
    file = ROOT / "eu/data/pilot/species_cell_source_year_environment.csv.gz"
    assert hashlib.sha256(file.read_bytes()).hexdigest() == \
        "5bd65cd8c56bac84c033a4972064622c172554a676d198868ef0776c49a2786b"
    d = pd.read_csv(file, dtype={"species_key":str, "dataset_key":str,
                                 "year":str, "license":str}, keep_default_na=False,
                    low_memory=False)
    key = ["cell_x", "cell_y"]
    features = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15"] + \
        [f"worldcover_class_{z}_fraction" for z in (10,20,30,40,50)] + \
        ["GVSM_area_mean_RH98_m", "R50"]
    eligible = d.forest_profile_support.astype(str).str.lower().eq("true") & \
        d.species_key.isin(m.species) & d.dataset_key.ne("") & \
        d.year.str.fullmatch(r"20[0-9]{2}")
    ct = d.loc[eligible, key + features].drop_duplicates().sort_values(key).reset_index(drop=True)
    assert len(ct) == m.raw.shape[0] == 1796 and not ct.duplicated(key).any()
    assert np.allclose(pd.to_numeric(ct.R50, errors='raise').to_numpy(float), m.raw[:, -2], rtol=0, atol=1e-12)
    coords = ct[key].to_numpy(int)
    assert np.max(np.abs(coords)) < 40000
    return coords


def fetch_gvsm(coords, out):
    """Read one fixed enclosing window per native COG; integrate all pixels, never site averages."""
    g = max(GRAINS)
    lo = (coords // g).min(axis=0) * g * 1000
    hi = ((coords // g).max(axis=0) + 1) * g * 1000
    inv = Transformer.from_crs(6933, 4326, always_xy=True)
    west, south = inv.transform(float(lo[0]), float(lo[1]))
    east, north = inv.transform(float(hi[0]), float(hi[1]))
    assert -180 < west < east < 180 and -90 < south < north < 90
    windows = {}
    vals = []
    grid = None
    for quantile in RH:
        label = f"RH{quantile}"
        url = SOURCE + label + "_Q1.tif"
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                          GDAL_HTTP_TIMEOUT="75", GDAL_HTTP_MAX_RETRY="2",
                          GDAL_CACHEMAX="256", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            with rasterio.open(url) as src:
                assert src.crs.to_epsg() == 4326 and src.count == 1
                assert src.nodata == 32767 and abs(src.transform.a - .01) < 1e-7
                assert abs(src.transform.e + .01) < 1e-7
                request = from_bounds(west, south, east, north, src.transform)
                c0 = max(0, math.floor(request.col_off)-2)
                c1 = min(src.width, math.ceil(request.col_off+request.width)+2)
                r0 = max(0, math.floor(request.row_off)-2)
                r1 = min(src.height, math.ceil(request.row_off+request.height)+2)
                w = Window(c0,r0,c1-c0,r1-r0)
                gt = window_transform(w,src.transform)
                newgrid = (gt, int(w.height), int(w.width))
                if grid is None:grid = newgrid
                else:assert grid == newgrid
                a = src.read(1, window=w, masked=True)
                good = (~np.ma.getmaskarray(a)) & np.isfinite(a.data)
                converted = np.where(good,a.data.astype("float32") * .1, np.nan).astype("float32")
                windows[label] = {"url":url, "shape":[int(w.height),int(w.width)],
                    "window":[c0,r0,c1-c0,r1-r0],"native_valid":int(good.sum()),
                    "encoded_window_sha256":digest(a.data),
                    "valid_mask_sha256":digest(good),
                    "converted_window_sha256":digest(converted)}
                vals.append(converted)
                print("SCALE_RASTER_READY",label,int(w.height),int(w.width),flush=True)
    stack = np.stack(vals);del vals
    tr,nrows,ncols = grid
    transformer = Transformer.from_crs(4326,6933,always_xy=True)
    xg=tr.c + np.arange(ncols+1) * tr.a
    yg=tr.f + np.arange(nrows+1) * tr.e
    X,_=transformer.transform(xg,np.zeros_like(xg))
    _,Y=transformer.transform(np.zeros_like(yg),yg)
    assert np.all(np.diff(X)>0) and np.all(np.diff(Y)<0)
    native_valid = np.isfinite(stack).all(axis=0)
    nonmonotone = native_valid & np.any(np.diff(stack,axis=0)<0,axis=0)
    out["source_windows"] = windows
    out["native_joint_valid"] = int(native_valid.sum())
    out["native_unordered_pixels"] = int(nonmonotone.sum())
    out["full_native_profile_definition"] = "EPSG:6933 exact overlap of all joint-finite GVSM native 2020 pixels"
    return (stack, native_valid, X, Y)


def integrate(coords, native, out):
    stack,mask,X,Y = native
    yy = -Y
    geom = Transformer.from_crs(4326,6933,always_xy=True)
    max_y = geom.transform(0.,FOREST_BOUND_N)[1]
    scale_arrays = {}
    area_records = {}
    for g in GRAINS:
        keys = coords // g
        unique,inv=np.unique(keys,axis=0,return_inverse=True)
        profile=np.full((len(unique),6),np.nan)
        valid_area=np.zeros(len(unique))
        admissible=np.zeros(len(unique),bool)
        for i,(cx,cy) in enumerate(unique):
            x0,x1=cx*g*1000,(cx+1)*g*1000
            y0,y1=cy*g*1000,(cy+1)*g*1000
            # Entire coarse predictor within the trained GVSM latitude domain.
            if g > 1 and y1 > max_y + 1e-8:continue
            j0=max(0,int(np.searchsorted(X,x0,side="right")-1))
            j1=min(len(X)-1,int(np.searchsorted(X,x1,side="left")))
            i0=max(0,int(np.searchsorted(yy,-y1,side="right")-1))
            i1=min(len(Y)-1,int(np.searchsorted(yy,-y0,side="left")))
            if i0>=i1 or j0>=j1:continue
            wx=np.maximum(0,np.minimum(x1,X[j0+1:j1+1])-np.maximum(x0,X[j0:j1]))
            wy=np.maximum(0,np.minimum(y1,Y[i0:i1])-np.maximum(y0,Y[i0+1:i1+1]))
            weights=wy[:,None]*wx[None,:]
            good=mask[i0:i1,j0:j1]&(weights>0)
            W=weights[good];fraction=float(W.sum()/(g*g*1e6))
            valid_area[i]=fraction
            if fraction < MIN_NATIVE or fraction > 1+1e-5:continue
            avg=np.sum(stack[:,i0:i1,j0:j1][:,good].astype(float)*W[None,:],axis=1)/W.sum()
            if not np.isfinite(avg).all() or avg[-1] <=5 or np.any(np.diff(avg)<-1e-8):continue
            profile[i]=avg
            admissible[i]=True
        sampled=profile[inv]
        r50=np.divide(sampled[:,2],sampled[:,5],out=np.full(len(coords),np.nan),
                      where=np.isfinite(sampled[:,5])&(sampled[:,5]>5))
        if g==1:
            out["one_km_context_admitted"]=int(admissible[inv].sum())
        area_records[str(g)]=dict(unique_context_cells=len(unique),admitted_unique=int(admissible.sum()),
                   eligible_endpoint_cells=int(np.isfinite(r50).sum()),
                   eligible_endpoint_fraction=float(np.isfinite(r50).mean()),
                   valid_area_quantiles=np.quantile(valid_area,[0,.25,.5,.75,1]).tolist())
        scale_arrays[g]=(r50,sampled[:,5],unique[inv])
        print("SCALE_CONTEXT_DONE",g,len(unique),int(np.isfinite(r50).sum()),flush=True)
    out["environment_support"]=area_records
    return scale_arrays


def support(m, coords, levels, arrays):
    valid=np.ones(len(coords),bool)
    for g in levels:valid &= np.isfinite(arrays[g][0])&np.isfinite(arrays[g][1])
    pair=valid[m.ca]&valid[m.cb]
    live=np.unique(m.block[pair]);folds=np.unique(m.spacefold[pair])
    cats=set(np.r_[m.sa[pair],m.sb[pair]])
    fold_blocks={str(k):int(np.unique(m.block[pair&(m.spacefold==k)]).size) for k in range(5)}
    src=int(len(set(m.provider[pair])))
    train_taxa={str(k):len(set(np.r_[m.sa[pair&(m.spacefold!=k)],m.sb[pair&(m.spacefold!=k)]])) for k in range(5)}
    gate=bool(pair.sum()>=100 and len(live)>=20 and len(cats)>=10 and
              min(fold_blocks.values())>=4 and
              all(set(np.r_[m.sa[pair&(m.spacefold!=k)],m.sb[pair&(m.spacefold!=k)]]) == cats for k in range(5)))
    same={str(g):float(np.mean(np.all(arrays[g][2][m.ca[pair]]==arrays[g][2][m.cb[pair]],axis=1))) if pair.sum() else None for g in levels}
    return pair,dict(comparisons=int(pair.sum()),original_comparisons=len(m.ca),
        distinct_pair_endpoint_cells=int(np.unique(np.r_[m.ca[pair],m.cb[pair]]).size),
        regions=1,outer_blocks=int(len(live)),fold_blocks=fold_blocks,
        species=len(cats),train_species=train_taxa,providers=src,
        within_same_context_cell_pair_fraction=same, admitted=gate)


def design(m, raw, tr, te, profile=None):
    """Match the frozen European residual + AR baseline basis and species-specific profile."""
    used=np.unique(np.r_[m.ca[tr],m.cb[tr]])
    assert used.size>=10
    sd=raw[used].std(axis=0)
    zero=sd<=1e-12
    sd[zero]=1
    delta=(raw[m.ca]-raw[m.cb])/sd
    delta[:,zero]=0
    assert np.isfinite(delta[tr|te]).all()
    A=np.eye(m.n)[m.sa]-np.eye(m.n)[m.sb]
    D=A@m.P
    a=A@m.az
    base=np.concatenate([(D[:,:,None]*delta[:,None,:]).reshape(len(A),-1),
                         a[:,None]*delta],axis=1)
    if profile is None:return base
    p=profile[used];assert np.isfinite(p).all()
    s=p.std()
    if s<1e-12:s=1
    dp=np.nan_to_num((profile[m.ca]-profile[m.cb])/s,nan=0,posinf=0,neginf=0)
    d=A*dp[:,None]
    assert np.isfinite(d[tr|te]).all()
    return np.column_stack((base,d))


def fit_predict(X,tr,te,w):
    x=np.ascontiguousarray(X[tr],dtype=float)
    y=np.ascontiguousarray(X[te],dtype=float)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    wt=w[tr]
    assert abs(wt.sum()-1)<1e-10
    def func(q):
        z=x@q
        f=float(wt@np.logaddexp(0.,-z)+RIDGE*(q@q))
        grad=x.T@(-wt*expit(-z))+2*RIDGE*q
        return f,grad
    opt=minimize(func,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",
                 options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
    if not opt.success or not np.isfinite(opt.x).all():
        raise RuntimeError("optimizer did not converge")
    s=-np.logaddexp(0.,-y@opt.x)
    return s,dict(iterations=int(opt.nit),gradient_inf=float(abs(opt.jac).max()))


def replay(m,out):
    original=m.raw[:,:-2]
    sc=[]
    for k in range(5):
        tr=m.spacefold!=k;te=~tr
        w=m.weights(("mask",None,tr))
        X=design(m,original,tr,te,m.raw[:,-2])
        s,diag=fit_predict(X,tr,te,w)
        wt=m.weights(("mask",None,te))
        value=float(wt[te]@s)
        old=m.ref["spatial"]["splits"][k]["scores"]["TLG+R50"]
        sc.append(dict(fold=k+1,score=value,reference=old,error=abs(value-old),fit=diag))
    out["original_TLG_R50_replay"]=sc
    mx=max(x["error"] for x in sc)
    assert mx<1e-6,("frozen replay fail",mx)


def score(m, arrays, pair, levels, out):
    baseline=np.column_stack((m.raw[:,:-2],*[arrays[g][1] for g in levels if g>1]))
    names=["B"]+[f"R{g}" for g in levels]
    sc=np.full((len(m.ca),len(names)),np.nan)
    diag={}
    for k in range(5):
        tr=pair&(m.spacefold!=k);te=pair&(m.spacefold==k)
        w=m.weights(("mask",None,tr))
        B=design(m,baseline,tr,te)
        z,info=fit_predict(B,tr,te,w);sc[te,0]=z
        rows=[info]
        for i,g in enumerate(levels,1):
            X=design(m,baseline,tr,te,arrays[g][0])
            v,inf=fit_predict(X,tr,te,w)
            sc[te,i]=v;rows.append(inf)
        diag[str(k+1)]=rows
        print("SCALE_FOLD_DONE",k+1,"rows",int(te.sum()),flush=True)
    assert np.isfinite(sc[pair]).all() and np.isnan(sc[~pair]).all()
    full=m.weights(("mask",None,pair));ids=np.unique(m.block[pair]);w=np.bincount(m.block[pair],weights=full[pair])
    block_scores=[]
    for block in ids:
        q=pair&(m.block==block)
        weighted=full[q]/w[block]
        block_scores.append(weighted@sc[q])
    mat=np.array(block_scores)
    assert np.allclose(mat.mean(0),full[pair]@sc[pair],atol=1e-12)
    rng=np.random.default_rng(SEED)
    drawn=rng.integers(0,len(ids),size=(9999,len(ids)))
    def contrast(a,b):
        delta=mat[:,names.index(a)]-mat[:,names.index(b)]
        g=float(delta.mean())
        om=(delta.sum()-delta)/(len(delta)-1)
        q=np.quantile(delta[drawn].mean(1),[.025,.975])
        return {"gain_nats_per_pair":g,"positive_blocks":int((delta>0).sum()),
                "blocks":len(delta),"omit_one_min":float(om.min()),"omit_one_max":float(om.max()),
                "conditional_block_bootstrap95":q.tolist(),
                "positive_folds":sum(d["gain_nats_per_pair"]>0 for d in fold_contrast(a,b)),
                "folds":fold_contrast(a,b)}
    def fold_contrast(a,b):
        v=[]
        for k in range(5):
            q=pair&(m.spacefold==k);wt=m.weights(("mask",None,q))
            v.append(dict(fold=k+1,pairs=int(q.sum()),
                gain_nats_per_pair=float(wt[q]@(sc[q,names.index(a)]-sc[q,names.index(b)]))))
        return v
    gains={f"R{g}-B":contrast(f"R{g}","B") for g in levels}
    gains.update({f"R1-R{g}":contrast("R1",f"R{g}") for g in levels if g>1})
    out.update(status="COMPLETE",support_levels=list(levels),
        absolute_log_scores=dict(zip(names,mat.mean(0).tolist())),
        primary_comparisons=gains,fold_fit_diagnostics=diag,
        input_basis="14 species centered, AR-shared baseline, species-specific R50, 0.1 ridge",
        limits=["Predicted relative canopy return-height context, not PAVD or directly measured height use",
                "Response is fixed 1km species label orientation, not coarse distribution or occupancy",
                "Composite pair scores and block bootstrap are conditional on the archive",
                "Environmental profiles are complete-native-raster and not sampled-site averages"])
    return out


def main():
    out={"status":"START","source":"GVSM 2020 complete native mosaic, pinned historical European label archive",
         "requested_grains_km":list(GRAINS),"seed":SEED,"ridge":RIDGE}
    try:
        model=EuropeanModel()
        assert model.n==14 and len(model.ca)==28284 and len(model.live_blocks)==48 and len(model.live_providers)==36
        out["original_pairs"]=len(model.ca);out["original_blocks"]=48;out["original_species"]=14
        coords=fixed_cells(model)
        out["status"]="ORIGINAL_REPLAY";save(out)
        replay(model,out)
        out["status"]="RASTER_ACQUISITION";save(out)
        native=fetch_gvsm(coords,out)
        out["status"]="NATIVE_AGGREGATION";save(out)
        arrays=integrate(coords,native,out)
        assert np.isfinite(arrays[1][0]).all(), 'incomplete native 1km replay support'
        err=float(np.max(abs(arrays[1][0]-model.raw[:,-2])))
        out["one_km_r50_max_abs_replay_error"]=err
        assert err<1e-5,("native 1km replay",err)
        out["status"]="SUPPORT_GATES";save(out)
        ladders=[list(GRAINS),[1,2,5,10,25],[1,2,5,10]]
        out["support_gates"]={}
        chosen=None
        for levels in ladders:
            pair,report=support(model,coords,levels,arrays)
            name="_".join(map(str,levels))
            out["support_gates"][name]=report
            if report["admitted"] and chosen is None:chosen=(levels,pair,name)
        if chosen is None:
            out["status"]="STOP_SUPPORT_NO_FIT";save(out);return
        levels,pair,name=chosen
        out["selected_support_rung"]=name
        out["selected_support_class"]="primary_six_grain" if len(levels)==6 else "secondary_support_only"
        out["status"]="FITTING";save(out)
        result=score(model,arrays,pair,levels,{})
        out["result"]=result
        out["status"]="COMPLETE";save(out)
        print("SCALE_FINAL="+json.dumps({
            "status":out["status"],"class":out["selected_support_class"],
            "support":out["support_gates"],"replay":out["one_km_r50_max_abs_replay_error"],
            "absolute_scores":result["absolute_log_scores"],
            "gains":result["primary_comparisons"]},allow_nan=False),flush=True)
    except Exception as e:
        out["failed_at"]=out["status"]
        out["status"]="STOP"
        out["error_type"]=type(e).__name__
        out["error_message_sanitized"]=str(e)[:240].replace("https://","[remote]/")
        save(out)
        raise


if __name__=="__main__":
    main()
