"""Update two-layer relative capture allocation on the archived horizontal domain.

Exploratory follow-up to Run 47763988027. No new independent field data.
Keep the original horizontal scores and masks identical. Compare matched forest
holdouts before interpreting canopy-dependent projections. Never interpret q as
a calibrated probability of biological presence.
"""
from pathlib import Path
import sys
import json
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import expit, xlogy, xlog1py
from numpy.polynomial.hermite import hermgauss
from netCDF4 import Dataset
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"phylogenetic_layer_meta_regression"))
from analysis import load_inputs, panel, INPUT
EXTERNAL={"Pinkaiti","Rio_Itaya","Madre_Selva","Mocoa","Caparu"}
MODELS=("null","phylogeny","canopy")
NODES, WEIGHTS = hermgauss(40)
WEIGHTS /= np.sqrt(np.pi)
OUT=HERE/"results"

def fit(d,k,model):
    # Canopy is standardized on unique training forests, not species rows.
    env=model=="canopy"
    if env:
        a=d.drop_duplicates("forest").canopy.to_numpy()
        center,scale=float(a.mean()),float(a.std())
        assert scale>0
        z=(d.canopy.to_numpy()-center)/scale
        X=np.column_stack([np.ones(len(d)),z])
    else:
        center,scale=0.,1.
        z=np.zeros(len(d))
        X=np.ones((len(d),1))
    tips=d.tip.to_numpy()
    F=(d.forest.to_numpy()[:,None]==d.forest.to_numpy()).astype(float)
    S=(tips[:,None]==tips).astype(float)
    P=k[np.ix_(tips,tips)]
    kernels=np.stack([P,S,F,F*S,P*np.outer(z,z)])
    active={"null":[2,3],"phylogeny":[0,1,2,3],"canopy":[0,1,2,3,4]}[model]
    kernels=kernels[active]
    n=len(d)
    y,v=d.y.to_numpy(),d.v.to_numpy()
    def objective(t,detail=False):
        C=np.einsum("i,ijk->jk",t,kernels)
        C[np.diag_indices(n)]+=v
        L=cho_factor(C,lower=True,check_finite=False)
        iX=cho_solve(L,X,check_finite=False)
        iy=cho_solve(L,y,check_finite=False)
        A=X.T@iX
        B=np.linalg.inv(A)
        beta=B@(X.T@iy)
        alpha=iy-iX@beta
        val=.5*(2*np.log(np.diag(L[0])).sum()+np.linalg.slogdet(A)[1]+(y-X@beta)@alpha)
        if detail:
            theta=np.zeros(5);theta[active]=t
            return dict(theta=theta,L=L,iX=iX,B=B,beta=beta,alpha=alpha,tips=tips,z=z,center=center,scale=scale,env=env,objective=float(val))
        iC=cho_solve(L,np.eye(n),check_finite=False)
        proj=iC-iX@B@iX.T
        grad=.5*np.einsum("ij,kij->k",proj-np.outer(alpha,alpha),kernels)
        return val,grad
    starts=[np.array([1.,.25,.25,.36,.1]),np.array([.16,1.,1.,.16,1.])]
    runs=[minimize(objective,s[active],jac=True,bounds=[(0,None)]*len(active),method="L-BFGS-B",
                   options={"ftol":1e-12,"gtol":1e-7,"maxiter":1000}) for s in starts]
    good=[r for r in runs if r.success and np.isfinite(r.fun)]
    if not good: raise RuntimeError([str(r.message) for r in runs])
    if len(good)==2 and abs(good[0].fun-good[1].fun)>1e-5:
        raise RuntimeError("initializations disagree")
    best=min(good,key=lambda r:r.fun)
    out=objective(best.x,True)
    out["converged_starts"]=len(good)
    return out

def predict(g,k,tips,canopy,effort):
    tips=np.asarray(tips,dtype=int)
    canopy=np.broadcast_to(canopy,tips.shape)
    effort=np.broadcast_to(effort,tips.shape)
    z=(canopy-g["center"])/g["scale"] if g["env"] else np.zeros(len(tips))
    X=np.column_stack([np.ones(len(tips)),z]) if g["env"] else np.ones((len(tips),1))
    P=k[np.ix_(tips,g["tips"])]
    t=g["theta"]
    cross=t[0]*P+t[1]*(tips[:,None]==g["tips"])+t[4]*P*np.outer(z,g["z"])
    ci=cho_solve(g["L"],cross.T,check_finite=False)
    mu=X@g["beta"]+cross@g["alpha"]
    delta=X-cross@g["iX"]
    var=t[:4].sum()+t[4]*z*z-(cross*ci.T).sum(axis=1)+np.einsum("ij,jk,ik->i",delta,g["B"],delta)
    assert var.min()>-1e-7
    sd=np.sqrt(np.maximum(var,0))
    eta=mu+np.log(effort)
    q=expit(eta[:,None]+np.sqrt(2)*sd[:,None]*NODES)@WEIGHTS
    return q,expit(eta-1.96*sd),expit(eta+1.96*sd)

def forecasts(d,k,domain,models):
    out=[]
    folds=[("one_forest",{s}) for s in sorted(d.forest.unique())]
    folds.append(("five_together",EXTERNAL))
    for hold,held in folds:
        train=d[~d.forest.isin(held)].copy()
        test=d[d.forest.isin(held)].copy()
        if test.empty: continue
        assert len(set(train.forest)&set(test.forest))==0
        for model in models:
            g=fit(train,k,model)
            p,lo,hi=predict(g,k,test.tip,test.canopy,test.effort_ratio)
            p=np.clip(p,1e-12,1-1e-12)
            obs=test.high.to_numpy()/test.records.to_numpy()
            block=test[["forest","condition","species","records","high","low","effort_ratio","canopy"]].copy()
            block["domain"]=domain;block["holdout"]=hold;block["model"]=model
            block["known_species"]=test.species.isin(train.species)
            block["canopy_in_train"]=test.canopy.between(train.canopy.min(),train.canopy.max()) if model=="canopy" else True
            block["p"]=p;block["lo"]=lo;block["hi"]=hi
            block["loss"]=-xlogy(obs,p)-xlog1py(1-obs,-p)
            block["converged_starts"]=g["converged_starts"]
            out.append(block)
    return pd.concat(out,ignore_index=True)

def summaries(rows):
    # Paired support; all models evaluated on precisely the same rows.
    keys=["domain","holdout","forest","condition","species","known_species"]
    wide=rows.pivot(index=keys,columns="model",values="loss").reset_index()
    out=[]
    byforest=[]
    for (domain,hold),g in wide.groupby(["domain","holdout"]):
        models=["null","phylogeny"]+(["canopy"] if domain=="mapped13" else [])
        assert g[models].notna().all().all()
        for support,s in [("all",g),("known",g[g.known_species]),("novel",g[~g.known_species])]:
            if s.empty:continue
            site=s.groupby(["forest","species"])[models].mean().groupby("forest").mean()
            site=site.assign(domain=domain,holdout=hold,support=support).reset_index()
            byforest.append(site)
            rec=dict(domain=domain,holdout=hold,support=support,forests=len(site),rows=len(s),species=s.species.nunique())
            rec.update({f"loss_{m}":site[m].mean() for m in models})
            rec["phylogeny_wins_null"]=int((site.phylogeny<site["null"]).sum())
            if "canopy" in models:
                rec["canopy_wins_phylogeny"]=int((site.canopy<site.phylogeny).sum())
            out.append(rec)
    return pd.DataFrame(out),pd.concat(byforest,ignore_index=True)

def map_update(d,k,names,summary):
    # Do not select based on favourable individual species. Freeze a simple
    # exploratory promotion rule before running: canopy improves the paired
    # all-species loss for both holdouts, and a majority of forests in both.
    s=summary.query("domain=='mapped13' and support=='all'")
    promote=bool(len(s)==2 and (s.loss_canopy<s.loss_phylogeny).all() and
                 (s.canopy_wins_phylogeny>s.forests/2).all())
    base=s.loss_phylogeny<s.loss_null
    base_transfer=bool(len(s)==2 and base.all() and (s.phylogeny_wins_null>s.forests/2).all())
    # No claim of geographically validated mapping unless blocked support passes.
    fits={m:fit(d,k,m) for m in ("phylogeny","canopy")}
    model_names=["reml_phylogeny","reml_canopy_scenario"]
    with Dataset(INPUT/"bat_layer_sdm.nc") as old:
        H=np.ma.filled(old["horizontal_suitability"][:],np.nan).astype(float)
        labels=list(old["species"][:])
        height=np.ma.filled(old["woody_canopy_height"][:],np.nan)
        oldZ=np.ma.filled(old["relative_suitability"][1],np.nan).astype(float)
        assert set(labels)<=set(names)
        assert len(labels)==H.shape[0]
        lookup={s:i for i,s in enumerate(names)}
        Z=np.full((2,len(labels),2,*H.shape[1:]),np.nan,dtype=np.float32)
        q=np.full((2,len(labels),*H.shape[1:]),np.nan,dtype=np.float32)
        bounds=np.full((2,len(labels),2,*H.shape[1:]),np.nan,dtype=np.float32)
        support=[]
        for i,species in enumerate(labels):
            mask=np.isfinite(H[i])
            if not mask.any():continue
            assert np.isfinite(height[mask]).all()
            assert np.all((height[mask]>=d.canopy.min()-1e-5)&(height[mask]<=d.canopy.max()+1e-5))
            ti=np.full(mask.sum(),lookup[species])
            for j,m in enumerate(("phylogeny","canopy")):
                v,lo,hi=predict(fits[m],k,ti,height[mask],1.)
                q[j,i,mask]=v
                bounds[j,i,0,mask]=lo; bounds[j,i,1,mask]=hi
                Z[j,i,0,mask]=H[i,mask]*(1-v); Z[j,i,1,mask]=H[i,mask]*v
                support.append((species,model_names[j],int(mask.sum()),float(v.min()),float(v.max()),float(np.mean(hi-lo))))
        assert np.array_equal(np.isfinite(Z).all(axis=2),np.broadcast_to(np.isfinite(H),Z.shape[:2]+Z.shape[3:]))
        assert np.nanmax(np.abs(Z.sum(axis=2)-H[None]))<2e-7
        target=OUT/"updated_layer_sdm.nc"
        with Dataset(target,"w") as ds:
            ds.title="REML relative capture allocation on archived Neotropical horizontal support"
            ds.interpretation="Scenario scores, not occupancy; survey-relative lower and upper, equal effort. Horizontal support unchanged."
            ds.source="Parent bat_layer_sdm.nc; field_inventory.csv and mean 20-tree covariance."
            ds.canopy_promotion_passed=int(promote);ds.blocked_phylogeny_passed=int(base_transfer)
            for dim,n in [("model",2),("species",len(labels)),("layer",2),("bound",2),("y",H.shape[1]),("x",H.shape[2])]:ds.createDimension(dim,n)
            for dim,values in [("model",model_names),("species",labels),("layer",["lower","upper"]),("bound",["p025","p975"])]:ds.createVariable(dim,str,(dim,))[:]=np.array(values,dtype=object)
            for name in ["x","y","lat","lon","crs","woody_canopy_height","woody_fraction"]:
                src=old[name]
                var=ds.createVariable(name,src.dtype,src.dimensions,**({"fill_value":src.getncattr("_FillValue")} if "_FillValue" in src.ncattrs() else {}))
                var.setncatts({k:src.getncattr(k) for k in src.ncattrs() if k!="_FillValue"})
                var[:]=src[:]
            for name,a,dims in [("horizontal_suitability",H,("species","y","x")),("relative_suitability",Z,("model","species","layer","y","x")),("upper_fraction",q,("model","species","y","x")),("upper_fraction_bounds",bounds,("model","species","bound","y","x"))]:
                v=ds.createVariable(name,"f4",dims,zlib=True,fill_value=-9999)
                v[:]=np.ma.masked_invalid(a);v.units="1";v.grid_mapping="crs";v.coordinates="lat lon"
        pd.DataFrame(support,columns=["species","model","cells","q_min","q_max","mean_predictive_interval_width"]).to_csv(OUT/"map_support.csv",index=False)
    def D(a,b):
        return float(np.minimum(a/a.sum(),b/b.sum()).sum())
    rows=[]
    for i,j in combinations(range(len(labels)),2):
        mask=np.isfinite(H[[i,j]]).all(axis=0)
        if not mask.any():continue
        hd=D(H[i,mask],H[j,mask])
        vals=[D(oldZ[i,:,mask],oldZ[j,:,mask]),D(Z[0,i,:,mask],Z[0,j,:,mask]),D(Z[1,i,:,mask],Z[1,j,:,mask])]
        assert max(vals)<=hd+1e-6
        rows.append((labels[i],labels[j],int(mask.sum()),hd,*vals))
    pair=pd.DataFrame(rows,columns=["a","b","shared_cells","horizontal_D","archived_canopy_D","reml_phylogeny_D","reml_canopy_D"])
    pair.to_csv(OUT/"map_pairs.csv",index=False)
    report=dict(canopy_promotion_passed=promote,blocked_phylogeny_passed=base_transfer,
                species=int(np.isfinite(H).any(axis=(1,2)).sum()),cells=int(np.isfinite(H).any(axis=0).sum()),
                species_cells=int(np.isfinite(H).sum()),pairs=len(pair),
                q_interval_width=pd.DataFrame(support).groupby(1)[5].mean().to_dict(),
                median_D_reduction={m:float((pair.horizontal_D-pair[m]).median()) for m in pair.columns[-3:]},
                focal=pair[(pair.a=="artibeus_lituratus") & pair.b.isin(["carollia_perspicillata","uroderma_bilobatum"])].to_dict("records"),
                variance={m:fits[m]["theta"].tolist() for m in fits})
    return report

def main():
    OUT.mkdir(exist_ok=True)
    raw,k=load_inputs()
    with np.load(INPUT/"node_ages.npz",allow_pickle=False) as npz:names=npz["names"].tolist()
    capture=panel(raw,"capture",5,30)
    capture["canopy"]=np.nan
    coords=pd.read_csv(INPUT/"sdm_forest_inputs.csv")[["forest","canopy"]]
    mapped=capture.drop(columns="canopy").merge(coords,on="forest",validate="many_to_one")
    assert mapped.forest.nunique()==13
    rows=pd.concat([forecasts(capture,k,"capture16",MODELS[:2]),forecasts(mapped,k,"mapped13",MODELS)],ignore_index=True)
    rows.to_csv(OUT/"held_rows.csv",index=False)
    summary,site=summaries(rows)
    summary.to_csv(OUT/"held_summary.csv",index=False)
    site.to_csv(OUT/"held_forests.csv",index=False)
    print(summary.to_string(index=False))
    report=map_update(mapped,k,names,summary)
    (OUT/"map_decision.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    with threadpool_limits(limits=1):main()
