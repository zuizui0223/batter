"""Matched physical-coordinate transfer, not a continuous-height occupancy model."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize
from scipy.linalg import cho_factor,cho_solve
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"phylogenetic_layer_meta_regression"))
from analysis import load_inputs,panel,INPUT
OUT=HERE/"results"
EXT={"Pinkaiti","Rio_Itaya","Madre_Selva","Mocoa","Caparu"}
GL,GW=leggauss(12);GW=GW/2
COORDS=("effort","ordinal","absolute","relative")
def interval(lo,hi):
    assert np.isfinite([lo,hi]).all() and 0<=lo<hi<=80
    return (hi+lo)/2+(hi-lo)/2*GL,GW
def inputs():
    raw,K=load_inputs()
    meta=pd.read_csv(HERE.parent/"layer_height_alignment/height_envelopes.csv")
    canopy=pd.read_csv(INPUT/"sdm_forest_inputs.csv")[["forest","canopy"]]
    meta=meta.merge(canopy,on="forest",validate="one_to_one").set_index("forest")
    a=pd.read_csv(INPUT.parent/"height_sdm/observations.csv",dtype={"heights_m":str})
    with np.load(INPUT/"node_ages.npz",allow_pickle=False) as f:names=f["names"].tolist()
    lookup={s:i for i,s in enumerate(names)}
    assert len(a)==92 and a.species.nunique()==16 and a.forest.nunique()==6
    assert a.species.isin(lookup).all()
    return raw,K,meta,a,lookup
def capture_panels(raw,meta,minimum,cohort,geometry):
    d=panel(raw,"capture",minimum,30)
    quality=["bounded"] if cohort=="bounded" else ["bounded","top_proxy"]
    m=meta[meta.quality.isin(quality)]
    d=d[d.forest.isin(m.index)]
    out=[]
    for x in d.itertuples():
        a=m.loc[x.forest]
        hi=(a.upper_min,a.upper_max) if geometry=="primary" else (a.alternative_min,a.alternative_max)
        h=[interval(a.lower_min,a.lower_max),interval(*hi)]
        out.append(dict(forest=x.forest,condition=x.condition,species=x.species,tip=int(x.tip),canopy=float(a.canopy),
                        counts=np.array([x.low,x.high],float),effort=np.array([1.,x.effort_ratio]),heights=h))
    return out
def acoustic_panels(a,lookup,minimum):
    out=[]
    for (f,s),g in a.groupby(["forest","species"]):
        g=g.sort_values("level")
        counts=g["count"].to_numpy(float)
        if counts.sum()<minimum:continue
        h=[np.fromstring(v,sep="|") for v in g.heights_m]
        assert all(len(z)>0 and np.isfinite(z).all() and (z>=0).all() for z in h)
        assert g.canopy_m.nunique()==1 and g.canopy_m.iloc[0]>0 and g.effort.gt(0).all()
        out.append(dict(forest=f,condition="pooled",species=s,tip=lookup[s],canopy=float(g.canopy_m.iloc[0]),
                        counts=counts,effort=g.effort.to_numpy(float),heights=[(z,np.full(len(z),1/len(z))) for z in h]))
    return out
def coordinate(p,j,name):
    z,w=p["heights"][j]
    if name=="ordinal":return np.full(len(z),j/(len(p["heights"])-1)),w
    if name=="absolute":return z,w
    if name=="relative":return z/p["canopy"],w
    raise ValueError(name)
def scaling(panels,coord):
    seen=set();first=[];second=[]
    for p in panels:
        key=(p["forest"],p["condition"])
        if key in seen:continue
        seen.add(key)
        first.append(np.mean([w@z for j in range(len(p["heights"])) for z,w in [coordinate(p,j,coord)]]))
        second.append(np.mean([w@(z*z) for j in range(len(p["heights"])) for z,w in [coordinate(p,j,coord)]]))
    mu=float(np.mean(first));sd=float(np.sqrt(np.mean(second)-mu*mu))
    assert sd>1e-8
    return mu,sd
def weights(panels):
    d=pd.DataFrame([{k:p[k] for k in ("forest","species","condition")} for p in panels])
    w=1/d.groupby(["forest","species"]).species.transform("size")/d.groupby("forest").species.transform("nunique")/d.forest.nunique()
    assert np.isclose(w.sum(),1)
    return w.to_numpy()
def design(panels,coord,center,scale,degree,tipmap):
    feats=[];node_species=[];node_layer=[];logweight=[];layer_panel=[];effort=[];observed=[];pw=weights(panels)
    for i,p in enumerate(panels):
        y=p["counts"]/p["counts"].sum()
        for j in range(len(y)):
            l=len(layer_panel)
            z,w=coordinate(p,j,coord)
            z=(z-center)/scale
            X=np.column_stack([z**(k+1) for k in range(degree)])
            feats.extend(X);node_species.extend([tipmap[p["tip"]]]*len(z));node_layer.extend([l]*len(z));logweight.extend(np.log(w))
            layer_panel.append(i);effort.append(p["effort"][j]);observed.append(y[j])
    return dict(X=np.array(feats),s=np.array(node_species),nl=np.array(node_layer),lw=np.array(logweight),lp=np.array(layer_panel),
                le=np.log(effort),y=np.array(observed),pw=pw,npanel=len(panels),nlayer=len(layer_panel))
def lse_group(x,idx,n):
    mx=np.full(n,-np.inf);np.maximum.at(mx,idx,x)
    ex=np.exp(x-mx[idx]);su=np.bincount(idx,weights=ex,minlength=n)
    return mx+np.log(su),ex/su[idx]
def probability(d,B):
    eta=np.einsum("ij,ij->i",d["X"],B[d["s"]])+d["lw"]
    lg,within=lse_group(eta,d["nl"],d["nlayer"])
    lg+=d["le"]
    _,prob=lse_group(lg,d["lp"],d["npanel"])
    return prob,within
def fit(train,K,coord,degree,pen):
    tips=sorted({p["tip"] for p in train})
    idx={s:i for i,s in enumerate(tips)}
    center,scale=scaling(train,coord)
    d=design(train,coord,center,scale,degree,idx)
    C=.5*K[np.ix_(tips,tips)]+.5*np.eye(len(tips))
    inverse=cho_solve(cho_factor(C),np.eye(len(tips)))
    common_pen=.02*pen;species_pen=.03*pen/len(tips)
    def objective(v):
        common=v[:degree];dev=v[degree:].reshape(len(tips),degree)
        p,within=probability(d,common+dev)
        residual=(p-d["y"])*d["pw"][d["lp"]]
        val=-np.sum(d["pw"][d["lp"]]*d["y"]*np.log(np.maximum(p,1e-300)))+.5*common_pen*(common@common)+.5*species_pen*np.sum(dev*(inverse@dev))
        g=np.zeros_like(dev)
        np.add.at(g,d["s"],d["X"]*(residual[d["nl"]]*within)[:,None])
        grad=np.r_[g.sum(axis=0)+common_pen*common,(g+species_pen*inverse@dev).ravel()]
        return val,grad
    x=np.zeros((len(tips)+1)*degree)
    opt=minimize(objective,x,jac=True,method="L-BFGS-B",options={"ftol":1e-12,"gtol":1e-8,"maxiter":1500})
    if not opt.success:raise RuntimeError(str(opt.message))
    assert np.isfinite(opt.fun)
    return dict(tips=tips,common=opt.x[:degree],dual=inverse@opt.x[degree:].reshape(len(tips),degree),center=center,scale=scale,degree=degree)
def predict(train,test,K,coord,degree,pen):
    if coord=="effort":return [p["effort"]/p["effort"].sum() for p in test]
    g=fit(train,K,coord,degree,pen)
    tips=sorted({p["tip"] for p in test})
    idx={t:i for i,t in enumerate(tips)}
    tr=g["tips"]
    cross=.5*K[np.ix_(tips,tr)]+.5*(np.array(tips)[:,None]==np.array(tr)[None,:])
    B=g["common"]+cross@g["dual"]
    d=design(test,coord,g["center"],g["scale"],degree,idx)
    p,_=probability(d,B)
    out=[p[d["lp"]==i] for i in range(len(test))]
    assert all(np.isclose(z.sum(),1) for z in out)
    return out
def run(panels,K,cohort,scenario,degree,pen,block):
    forests=sorted({p["forest"] for p in panels})
    folds=[("one_forest",{f}) for f in forests]
    if block:folds.append(("original_block_subset",EXT))
    rows=[];coverage=[]
    for hold,held in folds:
        train=[p for p in panels if p["forest"] not in held]
        test=[p for p in panels if p["forest"] in held]
        ntrain=len({p["forest"] for p in train});n_test=len({p["forest"] for p in test})
        fold="|".join(sorted({p["forest"] for p in test}))
        ok=ntrain>=4 and n_test>0
        coverage.append(dict(cohort=cohort,scenario=scenario,holdout=hold,fold=fold,train_forests=ntrain,test_forests=n_test,train_panels=len(train),test_panels=len(test),eligible=ok))
        if not ok:continue
        known={p["species"] for p in train}
        for coord in COORDS:
            pr=predict(train,test,K,coord,degree,pen)
            for p,v in zip(test,pr,strict=True):
                y=p["counts"]/p["counts"].sum()
                rows.append(dict(cohort=cohort,scenario=scenario,holdout=hold,forest=p["forest"],condition=p["condition"],species=p["species"],known=p["species"] in known,levels=len(y),model=coord,loss=float(-y@np.log(np.maximum(v,1e-300))),mae=float(np.mean(abs(y-v))),observed="|".join(map(str,y)),predicted="|".join(map(str,v)),canopy=p["canopy"]))
    return rows,coverage
def main():
    OUT.mkdir(exist_ok=True)
    raw,K,meta,a,lookup=inputs()
    rows=[];cov=[];inventory=[]
    scenarios=[("primary",5,"primary",1,1.),("min10",10,"primary",1,1.),("half_penalty",5,"primary",1,.5),("double_penalty",5,"primary",1,2.)]
    for cohort in ("bounded","expanded","acoustic"):
        scenarios2=scenarios+([("quadratic",5,"primary",2,1.)] if cohort=="acoustic" else [("alternative",5,"alternative",1,1.)])
        for scenario,minimum,geometry,degree,pen in scenarios2:
            d=acoustic_panels(a,lookup,minimum) if cohort=="acoustic" else capture_panels(raw,meta,minimum,cohort,geometry)
            f={p["forest"]:p["canopy"] for p in d}
            inventory.append(dict(cohort=cohort,scenario=scenario,forests=len(f),species=len({p["species"] for p in d}),panels=len(d),three_layer=sum(len(p["counts"])==3 for p in d),canopy_min=min(f.values()),canopy_max=max(f.values())))
            rr,cc=run(d,K,cohort,scenario,degree,pen,cohort!="acoustic")
            rows+=rr;cov+=cc
    a=pd.DataFrame(rows);c=pd.DataFrame(cov);inv=pd.DataFrame(inventory)
    a.to_csv(OUT/"held_rows.csv",index=False);c.to_csv(OUT/"coverage.csv",index=False);inv.to_csv(OUT/"inventory.csv",index=False)
    assert not a.duplicated(["cohort","scenario","holdout","forest","condition","species","model"]).any()
    sums=[];sites=[]
    for name,g in [("all",a),("known",a[a.known]),("novel",a[~a.known]),("three_layer",a[a.levels==3])]:
        if g.empty:continue
        site=g.groupby(["cohort","scenario","holdout","model","forest","species"])[["loss","mae"]].mean().groupby(["cohort","scenario","holdout","model","forest"]).mean().reset_index()
        site["support"]=name;sites.append(site)
        w=site.pivot(index=["cohort","scenario","holdout","forest"],columns="model",values="loss")
        assert w.notna().all().all()
        for (cohort,scenario,hold),q in w.groupby(level=[0,1,2]):
            d=dict(cohort=cohort,scenario=scenario,holdout=hold,support=name,forests=len(q),**q.mean().to_dict())
            for coord in ("absolute","relative"):
                for ref in ("ordinal","effort","absolute" if coord=="relative" else "relative"):
                    d[coord+"_wins_"+ref]=int((q[coord]<q[ref]).sum())
            sums.append(d)
    s=pd.DataFrame(sums);s.to_csv(OUT/"summary.csv",index=False)
    pd.concat(sites).to_csv(OUT/"forest_scores.csv",index=False)
    print("INVENTORY");print(inv.to_string(index=False))
    print("PRIMARY AND SENSITIVITY SCORES");print(s.query("support=='all'").to_string(index=False))
    print("PRIMARY SUPPORT");print(s.query("scenario=='primary' and support!='all'").to_string(index=False))
    print("PRIMARY FOREST SCORES");print(pd.concat(sites).query("scenario=='primary' and support=='all'").pivot(index=["cohort","holdout","forest"],columns="model",values="loss").to_string())
    print("BLOCK COVERAGE");print(c.query("scenario=='primary' and holdout=='original_block_subset'").to_string(index=False))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
