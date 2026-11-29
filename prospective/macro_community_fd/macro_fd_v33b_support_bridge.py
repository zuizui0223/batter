"""V33b exact fixed-response support bridge; no new environmental model."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS
from macro_fd_v33a_cover import archive
from macro_fd_v33_environment_gradient import stats
OUT=Path("v33b_support_result.json")
CACHE=Path("v32_archive/prospective/macro_community_fd/v32_strategy_components")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33B_STAGE="+o["status"],flush=True)
def load(tag,h):
    p=CACHE/(tag+"_cells.npz");assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}
def main():
    o={"status":"START","scope":"fixed strict diet response; support diagnostic, not causation"};save(o)
    try:
        a=archive();h=json.loads((ROOT/"v32_latitude/latitude_results.json").read_text())["inputs_sha256"]
        old={k:load(k,h[k]) for k in ("primary","broad")}
        names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index()
        tabs={"broad":tab,"primary":tab.loc[tab.index.intersection(w.index)].sort_index()};assert len(tab)==1034 and len(tabs["primary"])==234
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        gedilat=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h0,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h0)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)
        full=R.sum(0);co={}
        for k,tt in tabs.items():
            rows=R[[names.index(n) for n in tt.index]]
            cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
            strict=tt["dphy_invertebrate"].to_numpy(float)>=1.
            cnt=rows[strict].sum(0);y=np.divide(rows[strict&(tt.stratum.to_numpy()=="A")].sum(0),cnt,out=np.zeros(len(cnt)),where=cnt>0)
            d=old[k];idx=np.ravel_multi_index(d["rc"].T,shape)
            assert np.array_equal(reg[idx],d["reg"]) and np.allclose(lat[idx],d["lat"])
            # Replay 12-category composition on the original archived cells.
            S=np.eye(4)[[v.STRATA.index(s) for s in tt.stratum]]
            J=(tt[v.COARSE].to_numpy(float)[:,:,None]*S[:,None,:]).reshape(len(tt),12)
            m=rows[:,idx].T.astype(float);p=m/m.sum(1)[:,None]
            err=float(np.max(np.abs(p@J-d["Y_raw"])));assert err<1e-12
            oldmask=np.zeros(len(rc),bool);oldmask[idx]=True;oldmask&=cnt>=5
            newmask=base&(cov>=(.8 if k=="broad" else .2))&(cnt>=5)
            co[k]={"y":y,"old":oldmask,"new":newmask,"replay":err,"roster":int(strict.sum())}
        oldcommon=co["broad"]["old"]&co["primary"]["old"]
        newcommon=co["broad"]["new"]&co["primary"]["new"]
        assert oldcommon.sum()==5860 and co["broad"]["new"].sum()==7464 and co["primary"]["new"].sum()==6573
        o["cohorts"]={}
        for k,c in co.items():
            new=c["new"];y=c["y"];shared=oldcommon&new
            high=new&~oldcommon&~gedilat;low=new&~oldcommon&gedilat
            masks={"old_common":oldcommon,"old_independent":c["old"],"shared":shared,"old_only":oldcommon&~new,"new_only_low":low,"new_only_high":high,"old_common_plus_new_high":oldcommon|high,"new_independent_low":new&gedilat,"new_full":new,"new_common":newcommon}
            rec={"roster":c["roster"],"old_composition_replay_error":c["replay"],"masks":{}}
            for label,mask in masks.items():
                out={}
                for r in REGIONS:
                    q=mask&(reg==r)
                    out[r]={str(g):stats(abs(lat[q])/10,100*y[q],rc[q],g,20261129+g) for g in (5,10)}
                    out[r]["lat_range"]=[float(np.min(abs(lat[q]))),float(np.max(abs(lat[q])))] if q.any() else None
                rec["masks"][label]={"cells":int(mask.sum()),"regions":out}
            old_expected=-3.186 if k=="broad" else -6.058
            new_expected=2.650985893753471 if k=="broad" else 2.401613643865247
            assert abs(rec["masks"]["old_common"]["regions"]["Europe"]["5"]["slope_per_10deg"]-old_expected)<.001
            assert abs(rec["masks"]["new_full"]["regions"]["Europe"]["5"]["slope_per_10deg"]-new_expected)<.001
            o["cohorts"][k]=rec;save(o)
        o["status"]="COMPLETE";save(o)
        print("V33B_RESULT="+json.dumps(o["cohorts"],allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
