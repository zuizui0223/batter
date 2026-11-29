"""Free species slopes for coarse lower-half PAVD and matched monthly detection labels."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import requests
import urllib.request
import zipfile

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.optimize import minimize
from scipy.special import expit
from scipy.sparse.csgraph import connected_components

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE))
import macro_fd_v17_batamp_sorting as v17
import extract_europe14_phylacine as phylo
sys.path.insert(0, str(BASE / "european_response_partition" / "partition"))
from fit import fit as posterior
OUT = Path("batamp_partition_results")
OUT.mkdir(exist_ok=True)

def save(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")

def labels(values):
    d = {x:i for i,x in enumerate(sorted(set(values)))}
    return np.array([d[x] for x in values])

def graph_ok(a,b,n):
    graph = np.zeros((n,n), dtype=bool)
    graph[a,b] = True
    return connected_components(graph, directed=False)[0] == 1

def select_roster(a,b,y,u,pavd,blocks,components,active,names):
    keys = set(active)
    history = []
    while True:
        keep = np.isin(a,list(keys)) & np.isin(b,list(keys))
        rows = {}
        remove = set()
        for k in sorted(keys):
            mask = keep & ((a==k)|(b==k))
            label = np.where(a[mask]==k,y[mask],1-y[mask])
            counts = [int(mask.sum()), int(label.sum()), int((1-label).sum()), len(set(blocks[u[mask]])),len(set(components[u[mask]])),len(set(pavd[mask]))]
            rows[names[k]] = dict(zip(("pairs","positive","zero","blocks","components","pavd_values"),counts))
            if min(counts[1:3])<1 or min(counts[3:5])<3 or counts[5]<2:
                remove.add(k)
        history.append({"species":rows,"excluded":[names[k] for k in sorted(remove)]})
        if not remove:
            return sorted(keys),keep,history
        keys -= remove

def unit_weights(t,blocks,mult):
    # Replicate selected units via integer source multiplicity, then weight equally nested groups.
    f = pd.DataFrame(dict(block=blocks,cell=t.cell.to_numpy(),site=t.siteId.to_numpy(),m=mult))
    f = f.loc[f.m>0].copy()
    site = f.groupby(["block","cell","site"]).m.transform("sum")
    nsite = f.groupby(["block","cell"]).site.transform("nunique")
    ncell = f.groupby("block").cell.transform("nunique")
    w = np.zeros(len(t))
    w[f.index] = f.m/(site*nsite*ncell*f.block.nunique())
    return w

def estimate(B, Bsq, sp, pavd, y, w):
    # V17 intercepts and species slopes otherwise share a constant PAVD component under ridge.
    pivot = w @ pavd
    X = np.column_stack([B, (pavd-pivot)[:,None]*sp])
    scale=np.r_[np.sqrt(w@Bsq), np.sqrt(w@np.square(X[:,-sp.shape[1]:]))]
    scale[scale<1e-10]=1
    def fun(theta):
        z = X@(theta/scale)
        return (w@np.logaddexp(0,(1-2*y)*z) + .05*(theta@theta),
                (X.T@(w*(expit(z)-y)))/scale+.1*theta)
    f=minimize(fun,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",
               options={"maxiter":500,"ftol":1e-12,"gtol":1e-9})
    if not np.isfinite(f.x).all() or abs(fun(f.x)[1]).max()>=1e-5:
        raise ValueError("fit convergence")
    co = .1*(f.x[-sp.shape[1]:]/scale[-sp.shape[1]:])
    return co-co.mean()

def mirrored_climate(o, tx, ty):
    # Only the six TIFFs below are consumed by V5. Their original individual hashes
    # are stored in the V17 result independently of this distribution channel.
    from macro_fd_v5_structure import climate
    expected = json.loads((BASE/"MACRO_FD_V17_BATAMP_SORTING_RESULT.json").read_text())["climate"]
    prefix = "https://raw.githubusercontent.com/tanyalama/project_canada_lynx_wgs/53b2fbfbda6b886080a4518ee92186a069d91ed0/lfmm/current_wc2.1_10m_bio/"
    with tempfile.TemporaryDirectory() as tmp:
        archive=Path(tmp)/"verified_members.zip"
        with zipfile.ZipFile(archive,"w") as bundle:
            for name, sha in expected["members"].items():
                response=requests.get(prefix+name,timeout=(15,90))
                response.raise_for_status()
                if hashlib.sha256(response.content).hexdigest()!=sha:
                    raise ValueError("WorldClim native TIFF hash mismatch: "+name)
                bundle.writestr(name,response.content)
        values,cover=climate(o,tx,ty,archive=archive)
    for key in ["members","native_shape","common_valid_pixels","range_cells_ge50pct"]:
        assert o["climate"][key]==expected[key], key
    o["climate"]["original_distribution_zip_sha256"]=expected["sha256"]
    o["climate"]["mirror_source"]=prefix
    save("climate_receipt.json",o["climate"])
    return values,cover

def prepare(o,t,names,wing,active,a,b,y,ui,B,pavd):
    expected = dict(units=333,sites=217,native_cells=65,blocks2=46,source_components=30,pairs=7937,species=23)
    if expected != o["post_environment"]:
        raise ValueError("Mismatch in original V17 cohort")
    blocks = labels(v17.blockkeys(t,2))
    sources = labels(v17.components(t))
    roster,keep,history = select_roster(a,b,y,ui,pavd,blocks,sources,active,names)
    info = {"original_support":expected,"history":history,"original_baseline_columns":int(B.shape[1])}
    save("support.json",info)
    if len(roster)<8:
        return save("decision.json",{"status":"SPECIES_SUPPORT_STOP","retained":len(roster)})
    idx = {k:j for j,k in enumerate(roster)}
    a=np.array([idx[k] for k in a[keep]]); b=np.array([idx[k] for k in b[keep]])
    n=len(roster)
    if not graph_ok(a,b,n):
        return save("decision.json",{"status":"COMPARISON_GRAPH_STOP"})
    units,ui=np.unique(ui[keep], return_inverse=True)
    t=t.iloc[units].reset_index(drop=True)
    blk=labels(blocks[units]); src=labels(sources[units]); pc=np.bincount(ui)
    pavd=pavd[keep]; y=y[keep]
    sp=np.zeros((len(y),n))
    sp[np.arange(len(y)),a]=1; sp[np.arange(len(y)),b]=-1
    B=np.ascontiguousarray(B[keep])
    Bsq=np.square(B)
    observed=unit_weights(t,blk,np.ones(len(t)))
    point=estimate(B,Bsq,sp,pavd,y,observed[ui]/pc[ui])
    native=[names[k] for k in roster]; species=[s.replace("_"," ").capitalize() for s in native]
    AR=wing.loc[native,"AR"].to_numpy(float)
    pd.DataFrame(dict(species=species,AR=AR,slope=point)).to_csv(OUT/"point.csv", index=False)
    info.update(retained=dict(pairs=len(y),units=len(t),sites=int(t.siteId.nunique()),cells=int(t.cell.nunique()),blocks=int(blk.max()+1),components=int(src.max()+1),species=n),native_axis="relative lower-half PAVD fraction, raw change 0.1")
    save("support.json",info)
    covs={}
    for typ,g,seed in [("spatial",blk,2026112905),("source",src,2026112906)]:
        k=int(g.max()+1)
        rng=np.random.default_rng(seed)
        counts=rng.multinomial(k,np.ones(k)/k,size=999)
        ok=[]
        for cs in counts:
            select=cs[g[ui]]>0
            ok.append(graph_ok(a[select],b[select],n))
        result={"requested":len(counts),"connected_draws":int(sum(ok)),"clusters":k}
        info[typ]=result;save("support.json",info)
        print(typ, result, flush=True)
        if sum(ok)<.95*len(counts):
            result["stage"]="SUPPORT_STOP";continue
        vec=[]
        for cs,connected in zip(counts,ok):
            if not connected:continue
            uw = observed*cs[g] if typ=="spatial" else unit_weights(t,blk,cs[g])
            w=uw[ui]/pc[ui];w=w/w.sum()
            try:
                vec.append(estimate(B,Bsq,sp,pavd,y,w))
            except ValueError:
                continue
        result["converged"]=len(vec)
        if len(vec)<.95*len(counts):
            result["stage"]="CONVERGENCE_STOP";continue
        cov=np.cov(np.array(vec),rowvar=False)
        pd.DataFrame(cov,index=species,columns=species).to_csv(OUT/(typ+"_cov.csv"))
        np.savez_compressed(OUT/(typ+"_draws.npz"),species=species,draws=vec)
        lo=float(np.linalg.eigvalsh(helmert(n)@cov@helmert(n).T).min())
        result["min_contrast_eigenvalue"]=lo
        if lo<=0:
            result["stage"]="SINGULAR_COVARIANCE";continue
        covs[typ]=cov;result["stage"]="COMPLETE";save("support.json",info)
    save("support.json",info)
    if len(covs)!=2:
        return save("decision.json",{"status":"JOINT_BOOTSTRAP_ADMISSION_STOP","admitted_covariances":list(covs)})
    phase_c(species,AR,point,covs)
    save("decision.json",{"status":"COMPLETE","response":"coarse relative lower-half PAVD, monitored-label log-odds contrasts"})

def phase_c(species, AR, y, covs):
    with tempfile.TemporaryDirectory() as tmp:
        archive=Path(tmp)/"phylo.zip"
        urllib.request.urlretrieve(phylo.URL,archive)
        with archive.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest()==phylo.ZIP_HASH
        with zipfile.ZipFile(archive) as z:
            raw=z.read(phylo.MEMBER)
        assert hashlib.sha256(raw).hexdigest()==phylo.MEMBER_HASH
        trees=np.array([phylo.extract(t,species)[0] for t in phylo.selected_trees(raw)])
    assert len(trees)==20
    np.savez_compressed(OUT/"trees.npz",species=species,matrices=trees,indices=phylo.INDICES)
    x=np.log(AR); ids=np.arange(len(y)); genera=np.array([s.split()[0] for s in species])
    for typ,S in covs.items():
        full=[]; scores=[]
        for scale in [.05,.1,.2]:
            for trait,pool in [(False,False),(True,False),(False,True),(True,True)]:
                model=("AR" if trait else "null")+(" + phylogeny" if pool else " + IID")
                f=posterior(y,S,x,trees,ids,[],trait,pool,scale)
                full.append(dict(model=model,scale=scale,**f))
                if scale==.1:
                    if trait and pool:
                        finer=posterior(y,S,x,trees,ids,[],trait,pool,scale,counts=(63,33))
                        assert all(abs(finer[k]-f[k])<.002 for k in ["beta_mean","tau_mean","lambda_mean"])
                    for genus in sorted(set(genera)):
                        train=ids[genera!=genus];test=ids[genera==genus]
                        pred,obs=posterior(y,S,x,trees,train,test,trait,pool,scale)
                        for i,t in enumerate(test):
                            scores.append(dict(model=model,genus=genus,species=species[t],observed=obs[i],predicted=pred[i],squared_error=(obs[i]-pred[i])**2))
        scores=pd.DataFrame(scores)
        scores.to_csv(OUT/(typ+"_logo.csv"),index=False)
        mse=scores.groupby(["model","genus"]).squared_error.mean().groupby(level=0).mean().to_dict()
        save(typ+"_model.json",dict(fits=full,genus_equal_MSE=mse,n_genus=len(set(genera))))

if __name__=="__main__":
    v17.main(on_design=prepare, climate_source=mirrored_climate)
    if not (OUT/"decision.json").exists():
        raise RuntimeError("V17 replay failed before a decision")
