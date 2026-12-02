"""Ten shared bat taxa, same four profile scales, separate spatial CV by latitude region.
The northern GVSM predictor is an EXTRAPOLATION; no calibrated altitude SDM.
"""
import hashlib,importlib.util,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
def load_script(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m
scale=load_script("fixed_southern_scale",ROOT/"scale_context/run.py")
# The original southern grid and output code both select from this tuple.
GRAINS=(1,2,5,10)
scale.GRAINS=GRAINS
sys.path.insert(0,str(ROOT/"north/fit"))
from network import input_data
OUT=Path("matched10_scale_result.json")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("MATCHED10_STAGE="+o["status"],flush=True)

class Model:
    def __init__(self,ns,trait,region,shared):
        d=ns["A" if region=="south" else "B"]
        ids=sorted(ns["ix"][z] for z in shared)
        keep=np.isin(d["sa"],ids)&np.isin(d["sb"],ids)
        expected=25849 if region=="south" else 47741
        assert keep.sum()==expected,(region,int(keep.sum()),expected)
        self.region=region
        self.dataset=d
        self.sa=np.searchsorted(ids,d["sa"][keep]);self.sb=np.searchsorted(ids,d["sb"][keep])
        self.ca,self.cb=d["ca"][keep],d["cb"][keep]
        self.n=len(ids);assert self.n==10
        self.species=[ns["taxa"][i] for i in ids]
        self.raw=np.c_[d["raw"][:,:-1],d["raw"][:,-1],np.zeros(len(d["raw"]))]
        assert self.raw.shape[1]==14
        self.old_rh98=d["raw"][:,11]
        ar=trait.loc[self.species,"AR"].to_numpy(float)
        az=(ar-ar.mean())/ar.std()
        self.az=az;self.P=np.eye(self.n)-np.ones((self.n,self.n))/self.n-np.outer(az,az)/self.n
        _,self.group=np.unique(d["gi"][keep],return_inverse=True)
        self.group_count=np.bincount(self.group)
        self.original_blocks=d["block"][keep]
        self.provider=np.asarray(d["sources"])[d["gi"][keep]]
    def attach(self,coords):
        self.coords=coords
        assert np.array_equal(coords[self.ca]//200,coords[self.cb]//200)
        mapping={}
        for old,key in zip(self.original_blocks,coords[self.ca]//200):
            k=int(old);v=tuple(map(int,key))
            assert k not in mapping or mapping[k]==v
            mapping[k]=v
        def order(k):return hashlib.sha256(repr(tuple(k)).encode()).hexdigest()
        keys=sorted(set(mapping.values()),key=order)
        idx={k:i for i,k in enumerate(keys)}
        self.block=np.array([idx[mapping[int(k)]] for k in self.original_blocks])
        self.spacefold=self.block%5
        self.physical_block_keys=set(keys)
        self.n_groups=len(self.group_count)
        self.group_block=np.empty(self.n_groups,int)
        for g in range(self.n_groups):
            r=np.flatnonzero(self.group==g)
            self.group_block[g]=self.block[r[0]]
            assert np.all(self.block[r]==self.group_block[g])
        assert (len(np.unique(self.block)),len(set(self.provider)))==((39,36) if self.region=="south" else (28,15))
    def weights(self,recipe):
        typ,_,mask=recipe
        assert typ=="mask" and mask.dtype==bool and len(mask)==len(self.group)
        groups=np.bincount(self.group[mask],minlength=self.n_groups)
        blocks=np.bincount(self.group_block[groups>0],minlength=int(self.block.max())+1)
        live=np.count_nonzero(blocks)
        assert live>0
        ww=1/(live*blocks[self.block[mask]]*groups[self.group[mask]])
        assert np.isclose(ww.sum(),1)
        w=np.zeros(len(self.group));w[mask]=ww
        return w

def cell_coords(ns,model):
    frame=ns["train" if model.region=="south" else "test"]
    dims=ns["K"];features=ns["features"]
    ff=frame[dims+features].copy()
    ff[features]=ff[features].apply(pd.to_numeric,errors="raise")
    cells=ff.drop_duplicates().sort_values(dims).reset_index(drop=True)
    assert len(cells)==len(model.raw)
    assert np.array_equal(cells[features].to_numpy(float),model.dataset["raw"])
    c=cells[dims].to_numpy(np.int64)
    model.attach(c)
    return c

def aggregate_north(coords,native,out):
    stack,mask,X,Y=native
    ny=-Y
    ycut=Transformer.from_crs(4326,6933,always_xy=True).transform(0,51.6)[1]
    arrays={};record={}
    for g in GRAINS:
        keys=coords//g
        unique,inv=np.unique(keys,axis=0,return_inverse=True)
        means=np.full((len(unique),6),np.nan);area=np.zeros(len(unique));passed=np.zeros(len(unique),bool)
        for i,(cx,cy) in enumerate(unique):
            x0,x1=cx*g*1000,(cx+1)*g*1000
            y0,y1=cy*g*1000,(cy+1)*g*1000
            if y0<ycut-1e-8:continue
            j0=max(0,int(np.searchsorted(X,x0,side="right")-1))
            j1=min(len(X)-1,int(np.searchsorted(X,x1,side="left")))
            i0=max(0,int(np.searchsorted(ny,-y1,side="right")-1))
            i1=min(len(Y)-1,int(np.searchsorted(ny,-y0,side="left")))
            if i0>=i1 or j0>=j1:continue
            wx=np.maximum(0,np.minimum(x1,X[j0+1:j1+1])-np.maximum(x0,X[j0:j1]))
            wy=np.maximum(0,np.minimum(y1,Y[i0:i1])-np.maximum(y0,Y[i0+1:i1+1]))
            weights=wy[:,None]*wx[None,:]
            good=mask[i0:i1,j0:j1]&(weights>0)
            w=weights[good];area[i]=w.sum()/(g*g*1e6)
            if area[i]<.95 or area[i]>1+1e-5:continue
            v=np.sum(stack[:,i0:i1,j0:j1][:,good].astype(float)*w[None,:],axis=1)/w.sum()
            if not np.isfinite(v).all() or v[-1]<=5 or np.any(np.diff(v)<-1e-8):continue
            means[i]=v;passed[i]=True
        value=means[inv]
        r50=np.divide(value[:,2],value[:,5],out=np.full(len(value),np.nan),
                       where=np.isfinite(value[:,5])&(value[:,5]>5))
        arrays[g]=(r50,value[:,5],unique[inv])
        record[str(g)]={"native_context_cells":len(unique),"admitted_context_cells":int(passed.sum()),
                        "valid_endpoint_cells":int(np.isfinite(r50).sum()),"area_q":np.quantile(area,[0,.25,.5,.75,1]).tolist()}
        print("MATCHED10_NORTH_CONTEXT",g,int(np.isfinite(r50).sum()),flush=True)
    out["environment_support"]=record
    return arrays

def run_region(model,ns,out):
    coords=cell_coords(ns,model)
    out["original"]={"comparisons":len(model.ca),"species":model.species,
                     "blocks":len(model.physical_block_keys),"providers":len(set(model.provider)),
                     "native_cell_catalog":len(coords)}
    out["status"]="NATIVE_"+model.region.upper();save(out)
    raw=scale.fetch_gvsm(coords,out)
    out["status"]="AGGREGATION_"+model.region.upper();save(out)
    arrays=scale.integrate(coords,raw,out) if model.region=="south" else aggregate_north(coords,raw,out)
    ends=np.unique(np.r_[model.ca,model.cb])
    r=arrays[1][0][ends];height=arrays[1][1][ends]
    err=float(np.nanmax(abs(r-model.raw[ends,-2])))
    errheight=float(np.nanmax(abs(height-model.old_rh98[ends])))
    out["replay"]={"cells":len(ends),"R50_max_abs":err,"RH98_max_abs_m":errheight}
    assert np.isfinite(r).all() and np.isfinite(height).all() and err<1e-5 and errheight<1e-5
    pair,rec=scale.support(model,coords,list(GRAINS),arrays)
    rec["providers"]=int(len(set(model.provider[pair])))
    rec["admitted"]=bool(rec["admitted"] and rec["species"]==10 and rec["providers"]>=4)
    out["support"]=rec
    if not rec["admitted"]:
        out["status"]="STOP_"+model.region.upper()+"_SUPPORT";save(out);return False
    out["status"]="SCORE_"+model.region.upper();save(out)
    scores=scale.score(model,arrays,pair,list(GRAINS),{})
    out["result"]=scores
    out["status"]="COMPLETE_"+model.region.upper();save(out)
    return True

def main():
    report={"status":"START","study":"common 10 species, northern source/200km-block disjoint",
            "grains_km":list(GRAINS),"regions":{},"out_of_domain_warning":"Northern GVSM imagery outside originally learned latitude"}
    save(report)
    try:
        ns,trait=input_data()
        old=set(ns["ix"][s] for s in ns["roster"])
        data=ns["B"]
        mask=np.isin(data["sa"],list(old))&np.isin(data["sb"],list(old))
        shared=[ns["taxa"][i] for i in sorted(set(data["sa"][mask])|set(data["sb"][mask]))]
        assert len(shared)==10
        models={r:Model(ns,trait,r,shared) for r in ("south","north")}
        for r,model in models.items():
            region={"status":"START"}
            report["regions"][r]=region
            if not run_region(model,ns,region):
                report["status"]="SUPPORT_STOP";save(report);return
            report["status"]="DONE_"+r.upper();save(report)
        assert models["south"].physical_block_keys.isdisjoint(models["north"].physical_block_keys)
        assert set(models["south"].provider).isdisjoint(set(models["north"].provider))
        report["provenance_disjoint_check"]=True
        report["status"]="COMPLETE";save(report)
        summary={}
        for r,z in report["regions"].items():
            v=z["result"]
            summary[r]={"support":z["support"],"replay":z["replay"],
                "log_scores":v["absolute_log_scores"],
                "contrast":{k:{"gain":a["gain_nats_per_pair"],"positive_folds":a["positive_folds"],
                       "positive_blocks":a["positive_blocks"],"conditional_ci":a["conditional_block_bootstrap95"],
                       "omit_one_min":a["omit_one_min"]} for k,a in v["primary_comparisons"].items()}}
        print("MATCHED10_FINAL="+json.dumps(summary,allow_nan=False),flush=True)
    except Exception as e:
        report["failed_at"]=report["status"]
        report["status"]="STOP"
        report["error_type"]=type(e).__name__
        report["error_sanitized"]=str(e)[:200].replace("https://","[remote]/")
        save(report);raise

if __name__=="__main__":main()
