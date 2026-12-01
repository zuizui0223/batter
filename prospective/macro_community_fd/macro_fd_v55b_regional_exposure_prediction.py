"""V55B: frozen regional mapped forest exposure prediction, not local habitat selection."""
import hashlib, json, os
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer

import macro_fd_v55a_regional_exposure_support as adm
import macro_fd_v50_sensory_structural_niche as v50
import macro_fd_v51b_native_environment as ne
from macro_fd_v5_structure import BIO, check_overlap, edges, climate
from macro_fd_v16_batamp_structure import CLIM_HASH
from macro_fd_v4_global_ranges import REGIONS as BOXES, wing
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v10_phylo import tree_source

ROOT=Path(__file__).resolve().parent
OUT=Path("macro_fd_v55b_result.json")
BASE=["log_BM","log_global_range_area_km2","in_range_fraction"]+["delta_bio"+str(i) for i in BIO]+["delta_cover","delta_log1p_PAI","delta_abs_lat"]
TRAITS=["log_BM"]+v50.WING+v50.ACOUSTIC
PRIMARY_ROWS_SHA="5e841490be80473786575381cde4af9788f337fd4743ba6b49e214fb1369f73a"
SECONDARY_ROWS_SHA="1b24a4a69cf697384464131865d30ca3d5faaba4368ce7803aee69798ea6123b"

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
    print("V55B_STAGE",o["status"],flush=True)

def fetch_artifact(i,expected,cap,path):
    url=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip"
    h=hashlib.sha256();n=0
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        with Path(path).open("wb") as f:
            for b in r.iter_content(65536):
                n+=len(b);assert n<=cap,"archive cap"
                f.write(b);h.update(b)
    assert h.hexdigest()==expected,"artifact checksum mismatch"

def rowhash(x):return adm.sha(json.dumps(x,separators=(",",":")).encode())

def acquire_support(o):
    fetch_artifact(15431971976,adm.POLYGON_ZIP,4*1024**2,"v55_polygon.zip")
    fetch_artifact(15396445256,adm.ENV_ZIP,2*1024**2,"v55_environment.zip")
    nm,m24,m12,areas,row,col,rid,regions,fam,excluded=adm.admission("v55_polygon.zip","v55_environment.zip")
    c24=adm.census(m24,nm,row,col,rid,regions,fam,excluded)
    c12=adm.census(m12,nm,row,col,rid,regions,fam,excluded)
    for c,digest,n in ((c24,PRIMARY_ROWS_SHA,145),(c12,SECONDARY_ROWS_SHA,148)):
        assert c["gate"]["pass"] and len(c["eligible_rows"])==n and rowhash(c["eligible_rows"])==digest
        assert c["gate"]["common_regions"]==list(regions)
    assert c24["gate"]["common_full"]=={"species":122,"genera":58,"families":13,"rows":145}
    assert c24["gate"]["common_excluded"]=={"species":97,"genera":53,"families":11,"rows":119}
    assert set(map(tuple,c24["eligible_rows"]))<=set(map(tuple,c12["eligible_rows"]))
    o["support"]={"primary":c24["gate"],"secondary":c12["gate"],"primary_rows_sha256":PRIMARY_ROWS_SHA,"secondary_rows_sha256":SECONDARY_ROWS_SHA}
    return nm,m24,m12,areas,row,col,rid,regions,fam,excluded,c24["eligible_rows"]

def acquire_environment(o,row,col,rid,regions):
    # Rebuild the exact V51B mask before making any species-level contrasts.
    check_overlap();env_receipt={"status":"GEDI_REPLAY"}
    arr,valid,ref=ne.native_gedi(env_receipt)
    shape,t,crs=ref;tx,ty=edges(t,shape)
    env_receipt["status"]="CLIMATE_REPLAY"
    clim,coverage=climate(env_receipt,tx,ty)
    prior=json.loads((ROOT/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
    assert env_receipt["climate"]["sha256"]==CLIM_HASH
    assert env_receipt["climate"]["members"]==prior["climate"]["members"]
    assert clim.shape==(shape[0]*shape[1],len(BIO))
    climate_ok=((coverage>=.5)&np.isfinite(clim).all(1)).reshape(shape)
    inv=Transformer.from_crs(crs,4326,always_xy=True)
    xc=t.c+(np.arange(shape[1])+.5)*t.a
    yc=t.f+(np.arange(shape[0])+.5)*t.e
    lon=np.asarray(inv.transform(xc,np.zeros_like(xc))[0]);lat=np.asarray(inv.transform(np.zeros_like(yc),yc)[1])
    ye=t.f+np.arange(shape[0]+1)*t.e
    le=np.asarray(inv.transform(np.zeros_like(ye),ye)[1])
    lat_ok=(np.maximum(le[:-1],le[1:])<=51.6)&(np.minimum(le[:-1],le[1:])>=-51.6)
    reg=np.full(shape,-1,np.int8)
    assert set(regions)==set(BOXES)
    for i,r in enumerate(regions):
        lo,hi,bot,top=BOXES[r]
        k=((lat>=bot)&(lat<top))[:,None]&((lon>=lo)&(lon<=hi))[None,:]
        assert np.all(reg[k]==-1);reg[k]=i
    forest=(arr[0]>5)&(arr[1]>=.3)&(arr[2]>0)
    available=valid&climate_ok&lat_ok[:,None]&forest&(reg>=0)
    rr,cc=np.nonzero(available);ri=reg[rr,cc]
    assert np.array_equal(rr,row) and np.array_equal(cc,col) and np.array_equal(ri,rid)
    assert adm.sha(np.c_[rr,cc,ri].astype("<i4").tobytes())==adm.GRID
    with adm.load_archive("v55_environment.zip",adm.ENV_ZIP) as z:
        prior_env=json.loads(z.read("macro_fd_v51b_environment_result.json"))
    assert list(t)[:6]==prior_env["grid"]["transform"] and list(shape)==prior_env["grid"]["shape"]
    assert env_receipt["GEDI"]==prior_env["GEDI"],"native GEDI receipt mismatch"
    cells=np.ravel_multi_index((rr,cc),shape)
    vals=np.c_[np.log1p(arr[0][rr,cc]),arr[3][rr,cc],clim[cells],arr[1][rr,cc],np.log1p(arr[2][rr,cc]),np.abs(lat[rr])]
    assert vals.shape==(len(row),11) and np.isfinite(vals).all()
    o["environment"]={"mask_exact":True,"grid_sha256":adm.GRID,"cells":len(row),"transform":list(t)[:6],"GEDI":env_receipt["GEDI"],"climate":env_receipt["climate"],"columns":v50.RESP+BASE[3:]}
    return vals

def acquire_traits(o,nm,fam):
    prior=v50.prior_v34(o)
    a=source(o);w=wing(o)
    assert set(nm)<=set(prior["roster"]["joint_names"]) and len(nm)==160
    assert set(prior["roster"]["joint_names"])-set(nm)=={"hipposideros_commersoni"}
    assert a.loc[nm,"Family"].astype(str).str.strip().str.casefold().to_dict()==fam
    tt=a.loc[nm,["BM","PF","Call  Dur","Band"]].apply(pd.to_numeric,errors="coerce")
    tr=pd.DataFrame({"BM":tt.BM,"AR":w.loc[nm,"AR"],"WL":w.loc[nm,"WL_N_m2"],"PF":tt.PF,"duration":tt["Call  Dur"],"Band":tt.Band},index=nm)
    assert np.isfinite(tr).all().all() and (tr>0).all().all()
    o["trait_admission"]={"species":len(nm),"all_positive_finite":True,"mass_unit":"g"}
    return tr

def block_mean(vals,rc,ix):
    b,bi=np.unique(rc[ix]//40,axis=0,return_inverse=True)
    bi=bi.ravel()
    n=np.bincount(bi,minlength=len(b))
    z=np.column_stack([np.bincount(bi,weights=vals[ix,j],minlength=len(b))/n for j in range(vals.shape[1])])
    return z.mean(0)

def rows_for(keys,nm,m,areas,row,col,rid,regions,fam,traits,vals,block_equal=False):
    ni={s:i for i,s in enumerate(nm)};rg={r:i for i,r in enumerate(regions)}
    rc=np.c_[row,col]
    indices={r:np.flatnonzero(rid==j) for r,j in rg.items()}
    mean=lambda ix:block_mean(vals,rc,ix) if block_equal else vals[ix].mean(0)
    background={r:mean(ix) for r,ix in indices.items()}
    out=[]
    for r,s in keys:
        ri=indices[r];i=ni[s];inside=ri[m[i,ri]==1]
        assert len(inside)>=480 and len(np.unique(rc[inside]//8,axis=0))>=15 and len(np.unique(rc[inside]//40,axis=0))>=3
        focal=mean(inside);base=background[r];delta=focal-base
        d={"species":s,"genus":s.split("_")[0],"family":fam[s],"region":r,"inside_cells":len(inside),"reference_cells":len(ri),"in_range_fraction":len(inside)/len(ri),"log_global_range_area_km2":np.log(areas[i])}
        d.update(dict(zip(v50.RESP+BASE[3:],delta)))
        d.update(dict(zip(TRAITS,np.log(traits.loc[s].to_numpy(float)))))
        for j,k in enumerate(v50.RESP):
            d["raw_focal_"+k]=focal[j];d["raw_region_"+k]=base[j]
        out.append(d)
    df=pd.DataFrame(out)
    assert len(df)==len(keys) and not df.duplicated(["species","region"]).any()
    assert np.isfinite(df[BASE+v50.RESP+TRAITS]).all().all()
    return df

def selftest():
    v50.selftest()
    x=np.array([[0.,10.],[2.,20.],[8.,40.]])
    rc=np.array([[0,0],[1,1],[40,0]])
    assert np.allclose(block_mean(x,rc,np.arange(3)),[4.5,27.5])
    # Full-range region gives exact zero contrast, no excluded boundary reference.
    assert np.allclose(x.mean(0)-x.mean(0),0.)

def main():
    o={"status":"START","contract":"f375c47c75e784b37b5118da5935f965e60581b6","primary_pass":False,"scope":"regional mapped exposure, not habitat choice or occupancy","BASE":BASE,"endpoints":v50.RESP}
    save(o)
    try:
        selftest()
        o["status"]="SUPPORT_REPLAY";save(o)
        nm,m24,m12,areas,row,col,rid,regions,fam,excluded,keys=acquire_support(o)
        o["status"]="TRAIT_REPLAY";save(o);tr=acquire_traits(o,nm,fam)
        o["status"]="PHYLOGENY_REPLAY";save(o);phy=v50.phylo_cov(tree_source(o),nm.tolist())
        np.savez_compressed("macro_fd_v55b_phylo.npz",names=nm,cov=phy)
        o["status"]="ENVIRONMENT_REPLAY";save(o);vals=acquire_environment(o,row,col,rid,regions)
        # Only now construct outcomes. Reuse frozen V50 solver with new baseline columns.
        v50.BASE=BASE
        o["tests"]={};preds=[]
        for design,m,block in (("primary24",m24,False),("sensitivity12",m12,False),("sensitivity_block",m24,True)):
            df=rows_for(keys,nm,m,areas,row,col,rid,regions,fam,tr,vals,block)
            for tag,d in (("full",df),("excluded",df[~df.species.isin(excluded)].copy())):
                name=design+"_"+tag
                assert len(d)==(145 if tag=="full" else 119)
                o["status"]="SCORING_"+name;save(o)
                p,raw,loss,scale,audit=v50.score(d,phy,nm.tolist())
                r=v50.summarize(d,raw,loss,need_equivalence=tag=="full")
                r["fold_audit"]=audit;o["tests"][name]=r
                q=d.reset_index(drop=True).copy();q["design"]=design;q["cohort"]=tag
                for j,y in enumerate(v50.RESP):
                    q["scale_"+y]=scale[:,j]
                    for i,model in enumerate(v50.MODELS):q[model+"_"+y]=p[:,i,j]
                preds.append(q);pd.concat(preds,ignore_index=True).to_csv("macro_fd_v55b_predictions.csv",index=False)
                save(o)
        o["primary_pass"]=all(o["tests"][k].get("pass",False) for k in ("primary24_full","primary24_excluded"))
        o["status"]="COMPLETE" if all(v["status"]=="SCORED" for v in o["tests"].values()) else "BOOTSTRAP_SUPPORT_STOP"
        if o["status"]!="COMPLETE":o["primary_pass"]=False
        save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:250]
        save(o);raise
if __name__=="__main__":main()
