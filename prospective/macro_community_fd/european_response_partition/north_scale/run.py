"""Independent-provider+block northern species-label profile-scale stress test.

The northern target is outside the GVSM model's trained latitudes. This run
does not establish true vertical niche, occupancy, detection, or profile accuracy.
"""
import hashlib,json,sys,math
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
import importlib.util
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
spec=importlib.util.spec_from_file_location("southern_scale_code", ROOT/"scale_context/run.py")
south=importlib.util.module_from_spec(spec);spec.loader.exec_module(south)
sys.path.insert(0,str(ROOT/"north/fit"))
from network import input_data
SEED=20261202
GRAINS=(1,2,5,10,25,50)
OUT=Path("north_scale_result.json")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("NORTH_SCALE_STAGE="+o["status"],flush=True)

class NModel:
    def __init__(self,namespace,traits):
        B=namespace["B"]
        original=set(namespace["ix"][name] for name in namespace["roster"])
        ix=np.isin(B["sa"],list(original))&np.isin(B["sb"],list(original))
        assert int(ix.sum())==47741
        ids=np.unique(np.r_[B["sa"][ix],B["sb"][ix]])
        assert len(ids)==10
        self.species=[namespace["taxa"][z] for z in ids]
        self.n=len(ids)
        self.sa=np.searchsorted(ids,B["sa"][ix])
        self.sb=np.searchsorted(ids,B["sb"][ix])
        self.ca,self.cb=B["ca"][ix],B["cb"][ix]
        original_groups,group=np.unique(B["gi"][ix],return_inverse=True)
        self.group=group
        self.provider=np.asarray(B["sources"])[B["gi"][ix]]
        self.raw=np.c_[B["raw"][:,:-1],B["raw"][:,-1],np.zeros(len(B["raw"]))]
        self.old_rh98=B["raw"][:,11]
        assert self.raw.shape[1]==14
        ar=traits.loc[self.species,"AR"].to_numpy(float)
        az=(ar-ar.mean())/ar.std()
        self.az=az
        self.P=np.eye(self.n)-np.ones((self.n,self.n))/self.n-np.outer(az,az)/self.n
        self.old_block=B["block"][ix]
        self.ng=len(original_groups)
        self.group_counts=np.bincount(group)
        # Coordinates are built after north/test source is reconstructed.
        self.B=B

    def attach_coords(self, coords, groups_phys):
        assert len(coords)==len(self.raw)
        self.coords=coords
        old=np.unique(self.old_block)
        assert set(groups_phys)==set(map(int,old))
        physical=[groups_phys[int(k)] for k in old]
        def order(k):return hashlib.sha256(repr(tuple(k)).encode()).hexdigest()
        keys=sorted(set(physical),key=order)
        identity={k:i for i,k in enumerate(keys)}
        old2new={int(k):identity[t] for k,t in zip(old,physical)}
        self.block=np.array([old2new[int(k)] for k in self.old_block])
        self.spacefold=self.block%5
        self.ngroups=len(self.group_counts)
        self.group_block=np.zeros(self.ngroups,dtype=int)
        for g in range(self.ngroups):
            j=np.flatnonzero(self.group==g)
            self.group_block[g]=self.block[j[0]]
            assert np.all(self.block[j]==self.group_block[g])
        self.live_blocks=np.unique(self.block)
        self.live_providers=np.unique(self.provider)
        assert len(self.live_blocks)==28 and len(self.live_providers)==15

    def weights(self,recipe):
        mode,unused,selection=recipe
        assert mode=="mask"
        n=np.bincount(self.group[selection],minlength=self.ngroups)
        counts=np.bincount(self.group_block[n>0],minlength=int(self.block.max())+1)
        nblocks=np.count_nonzero(counts)
        assert nblocks>0
        w=1/(nblocks*counts[self.block[selection]]*n[self.group[selection]])
        assert np.isclose(w.sum(),1)
        full=np.zeros(len(self.ca));full[selection]=w
        return full

def exact_coords(ns, model):
    test=ns["test"]; B=ns["B"]; keys=ns["K"]; features=ns["features"]
    df=test[keys+features].copy()
    df[features]=df[features].apply(pd.to_numeric,errors="raise")
    c=df.drop_duplicates().sort_values(keys).reset_index(drop=True)
    assert len(c)==B["cells"]==len(B["raw"])
    assert np.array_equal(c[features].to_numpy(float),B["raw"])
    coords=c[keys].to_numpy(np.int64)
    ca,cb=model.ca,model.cb
    assert np.array_equal(coords[ca]//200,coords[cb]//200)
    mp={}
    for original,c0 in zip(model.old_block,coords[ca]//200):
        k=int(original);v=tuple(map(int,c0))
        assert k not in mp or mp[k]==v
        mp[k]=v
    assert len(mp)==28
    model.attach_coords(coords,mp)
    return coords

def project_ycut():
    return Transformer.from_crs(4326,6933,always_xy=True).transform(0.,51.6)[1]

def integrate(coords,native,out):
    """Identical exact overlaps to southern script, but require full *northern* context."""
    stack,mask,X,Y=native
    yy=-Y;ycut=project_ycut();arrays={};records={}
    for g in GRAINS:
        keys=coords//g
        unique,inv=np.unique(keys,axis=0,return_inverse=True)
        profile=np.full((len(unique),6),np.nan);area=np.zeros(len(unique));qualified=np.zeros(len(unique),bool)
        for j,(cx,cy) in enumerate(unique):
            x0,x1=cx*g*1000,(cx+1)*g*1000
            y0,y1=cy*g*1000,(cy+1)*g*1000
            # No tile crossing the extrapolation/training boundary. All tiles north.
            if y0 < ycut-1e-8:continue
            j0=max(0,int(np.searchsorted(X,x0,side="right")-1))
            j1=min(len(X)-1,int(np.searchsorted(X,x1,side="left")))
            i0=max(0,int(np.searchsorted(yy,-y1,side="right")-1))
            i1=min(len(Y)-1,int(np.searchsorted(yy,-y0,side="left")))
            if i0>=i1 or j0>=j1:continue
            wx=np.maximum(0,np.minimum(x1,X[j0+1:j1+1])-np.maximum(x0,X[j0:j1]))
            wy=np.maximum(0,np.minimum(y1,Y[i0:i1])-np.maximum(y0,Y[i0+1:i1+1]))
            A=wy[:,None]*wx[None,:];ok=mask[i0:i1,j0:j1]&(A>0)
            vals=A[ok];area[j]=vals.sum()/(g*g*1e6)
            if area[j]<.95 or area[j]>1+1e-5:continue
            v=np.sum(stack[:,i0:i1,j0:j1][:,ok].astype(float)*vals[None,:],axis=1)/vals.sum()
            if not np.isfinite(v).all() or v[-1]<=5 or np.any(np.diff(v)<-1e-8):continue
            qualified[j]=True;profile[j]=v
        pp=profile[inv]
        rr=np.divide(pp[:,2],pp[:,-1],out=np.full(len(coords),np.nan),
                     where=np.isfinite(pp[:,-1])&(pp[:,-1]>5))
        records[str(g)]=dict(context_cells=len(unique),valid_contexts=int(qualified.sum()),
                             supported_endpoints=int(np.isfinite(rr).sum()),
                             supported_fraction=float(np.isfinite(rr).mean()),
                             coverage_quantiles=np.quantile(area,[0,.25,.5,.75,1]).tolist())
        arrays[g]=(rr,pp[:,-1],unique[inv])
        print("NORTH_CONTEXT_DONE",g,int(np.isfinite(rr).sum()),flush=True)
    out["environment_support"]=records
    return arrays

def check_replay(model,arrays,out):
    endpoints=np.unique(np.r_[model.ca,model.cb])
    observed=model.raw[endpoints,-2];new=arrays[1][0][endpoints]
    h=model.old_rh98[endpoints];newh=arrays[1][1][endpoints]
    assert np.isfinite(new).all() and np.isfinite(newh).all()
    error_r50=float(np.max(abs(observed-new)))
    error_rh98=float(np.max(abs(h-newh)))
    out["one_km_replay"]={"endpoints":len(endpoints),"r50_error":error_r50,
                          "rh98_error_m":error_rh98}
    if error_r50>=1e-5 or error_rh98>=1e-5:
        raise ValueError("original northern GVSM 1-km model and native context mismatch")

def main():
    out={"status":"START","study":"northern out-of-domain extrapolation stress test",
         "original_north_pairs":47741,"original_north_providers":15,"original_north_blocks":28,
         "grains_km":list(GRAINS),"source_training_boundary_latitude_N":51.6}
    save(out)
    try:
        ns,traits=input_data()
        model=NModel(ns,traits)
        coords=exact_coords(ns,model)
        out["observed_source_support"]={"original_pairs":len(model.ca),
            "physical_blocks":len(model.live_blocks),"providers":len(model.live_providers),
            "taxa":model.species,"full_cell_grid":len(coords)}
        save(out)
        out["status"]="GVSM_NATIVE_ACQUISITION";save(out)
        native=south.fetch_gvsm(coords,out)
        out["status"]="PROFILE_AGGREGATION";save(out)
        arr=integrate(coords,native,out)
        out["status"]="EXACT_ONE_KM_REPLAY";save(out)
        check_replay(model,arr,out)
        out["status"]="FROZEN_SUPPORT";save(out)
        support={}
        target=None
        for levels in [list(GRAINS),[1,2,5,10,25],[1,2,5,10]]:
            mask,receipt=south.support(model,coords,levels,arr)
            label="_".join(map(str,levels))
            receipt["providers"]=len(np.unique(model.provider[mask]))
            receipt["admitted"]=receipt["admitted"] and receipt["providers"]>=4 and receipt["species"]==10
            support[label]=receipt
            if receipt["admitted"] and target is None:target=(levels,mask,label)
        out["support"]=support
        if target is None:
            out["status"]="STOP_NO_SUPPORTED_ALL_TEN_ROSTER";save(out);return
        levels,mask,label=target
        out["selected_support_rung"]=label
        out["analysis_class"]="primary_six_grain" if len(levels)==6 else "secondary_support_only"
        out["status"]="FIT_SCORING";save(out)
        result=south.score(model,arr,mask,levels,{})
        out["result"]=result;out["status"]="COMPLETE";save(out)
        print("NORTH_SCALE_RESULT="+json.dumps({"analysis_class":out["analysis_class"],
           "support":support,"one_km_replay":out["one_km_replay"],
           "absolute_scores":result["absolute_log_scores"],
           "contrasts":{k:{"estimate":v["gain_nats_per_pair"],"positive_folds":v["positive_folds"],
             "positive_blocks":v["positive_blocks"],"conditional_ci":v["conditional_block_bootstrap95"],
             "omit_one_min":v["omit_one_min"]} for k,v in result["primary_comparisons"].items()}},allow_nan=False),flush=True)
    except Exception as e:
        out["failed_at"]=out["status"]
        out["status"]="STOP"
        out["error_type"]=type(e).__name__
        out["error_message_sanitized"]=str(e)[:260].replace("https://","[remote]/")
        save(out);raise

if __name__=="__main__":main()
