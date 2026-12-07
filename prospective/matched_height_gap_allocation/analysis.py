"""Conditional allocation to a canopy gap at the same nominal height/night.
Only archived E1 paired records. No new field measurements; see PROTOCOL.md.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"macro_community_fd/wing_call_transfer"
OUT=HERE/"results"
CODES={"Pnat":"pipistrellus_nathusii","Ppyg":"pipistrellus_pygmaeus","Vmur":"vespertilio_murinus","Mnat":"myotis_nattereri","Mdas":"myotis_dasycneme","Bbar":"barbastella_barbastellus","Mdau":"myotis_daubentonii","Ppip":"pipistrellus_pipistrellus","Enil":"eptesicus_nilssonii","Nlei":"nyctalus_leisleri","Nnoc":"nyctalus_noctula","Eser":"eptesicus_serotinus","Malc":"myotis_alcathoe"}
HEIGHT={"low":-1.,"mid":0.,"high":1.}
KEY=["date","species","height"]
MODELS={
 "uniform":(),
 "common":("intercept",),
 "height":("intercept","height"),
 "species":("intercept","species"),
 "species_height":("intercept","species","height"),
 "species_height_variable":("intercept","species","height","species_height"),
 "trait_main":("intercept","species","height","AR","PF"),
 "trait_interaction":("intercept","species","height","AR","PF","AR_height","PF_height")
}
BASEMODELS=list(MODELS)[:6]
def load():
    d=pd.read_csv(BASE/"multicontinent_strata_profiles/belarus_matched_nights.csv")
    assert len(d)==42 and d.date.nunique()==7 and d.plot_def.nunique()==1 and d.plot_def.iloc[0]=="E1"
    assert not d.duplicated(["date","structure","height"]).any()
    assert set(d.structure)=={"gap","closed canopy"} and set(d.height)==set(HEIGHT)
    assert d.groupby("date").size().eq(6).all()
    assert d[list(CODES)].notna().all().all() and d[list(CODES)].ge(0).all().all()
    x=d.melt(id_vars=["date","structure","height"],value_vars=list(CODES),var_name="code",value_name="count")
    x["species"]=x.code.map(CODES)
    p=x.pivot(index=KEY,columns="structure",values="count").reset_index().rename(columns={"closed canopy":"closed"})
    assert p[["closed","gap"]].notna().all().all() and len(p)==273
    p["total"]=p.closed+p.gap
    p["genus"]=p.species.str.split("_").str[0]
    p["h"]=p.height.map(HEIGHT)
    p["season"]=p.date.str.slice(0,7)
    t=pd.read_csv(BASE/"structure_height_transfer/traits.csv")[["species","AR","PF"]]
    assert t.species.is_unique
    p=p.merge(t,on="species",how="left",validate="many_to_one")
    for c in ["AR","PF"]:p[c]=np.log(p[c].where(p[c]>0))
    return p
def roster(d,minimum,trait):
    n=d.groupby("species").total.sum()
    p=d[d.species.isin(n[n>=minimum].index)].copy()
    if trait:p=p.dropna(subset=["AR","PF"])
    return p[p.total>0].reset_index(drop=True)
def weights(d):
    w=1/d.groupby(["date","species"]).height.transform("size")/d.groupby("date").species.transform("nunique")/d.date.nunique()
    assert np.isclose(w.sum(),1)
    return w.to_numpy()
def features(train,test,model,pen):
    cols=MODELS[model]
    a=[];b=[];pp=[];names=[]
    train_species=sorted(train.species.unique())
    def add(n,x,y,lam):
        a.append(x);b.append(y);pp.append(lam*pen);names.append(n)
    trait={}
    for c in ["AR","PF"]:
        if c in cols or c+"_height" in cols:
            x=train.drop_duplicates("species")[c]
            mu,sd=x.mean(),x.std(ddof=0)
            assert np.isfinite(sd)
            sd=sd if sd>1e-8 else 1.
            trait[c]=((train[c]-mu).to_numpy()/sd,(test[c]-mu).to_numpy()/sd)
    for c in cols:
        if c=="intercept":add(c,np.ones(len(train)),np.ones(len(test)),.005)
        elif c=="height":add(c,train.h.to_numpy(),test.h.to_numpy(),.02)
        elif c in ["species","species_height"]:
            for sp in train_species:
                u=train.species.eq(sp).to_numpy(float);v=test.species.eq(sp).to_numpy(float)
                if c=="species_height":u*=train.h.to_numpy();v*=test.h.to_numpy()
                add(c+":"+sp,u,v,.03/len(train_species))
        else:
            u,v=trait[c.replace("_height","")]
            if c.endswith("_height"):u=u*train.h.to_numpy();v=v*test.h.to_numpy()
            add(c,u,v,.02)
    return np.column_stack(a),np.column_stack(b),np.array(pp),names
def predict(train,test,model,pen):
    if model=="uniform":return np.full(len(test),.5),[]
    x,z,penalty,names=features(train,test,model,pen)
    w=weights(train);y=(train.gap/train.total).to_numpy()
    def obj(beta):
        eta=x@beta;p=expit(eta)
        return np.sum(w*(np.logaddexp(0,eta)-y*eta))+.5*np.sum(penalty*beta**2), x.T@(w*(p-y))+penalty*beta
    # Strictly convex objective (all ridge penalties positive). Newton with
    # Armijo backtracking avoids L-BFGS-B roundoff near the stationary point.
    beta=np.zeros(x.shape[1])
    for step in range(100):
        val,grad=obj(beta)
        if np.max(np.abs(grad))<1e-9:break
        prob=expit(x@beta)
        hessian=x.T@((w*prob*(1-prob))[:,None]*x)+np.diag(penalty)
        direction=np.linalg.solve(hessian,grad)
        decrease=grad@direction
        size=1.
        for _ in range(60):
            candidate=beta-size*direction
            if obj(candidate)[0]<=val-1e-4*size*decrease+1e-15:
                beta=candidate
                break
            size*=.5
        else:raise RuntimeError("Newton line search failed")
    else:raise RuntimeError("Newton iteration limit")
    assert np.max(np.abs(obj(beta)[1]))<2e-6
    return np.clip(expit(z@beta),1e-12,1-1e-12),list(zip(names,beta))
def design(d,scheme):
    if scheme=="date":
        for date in sorted(d.date.unique()):yield date,d[d.date!=date],d[d.date==date]
    elif scheme=="season":
        for season in sorted(d.season.unique()):yield season,d[d.season!=season],d[d.season==season]
    else:
        for date in sorted(d.date.unique()):
            for genus in sorted(d[d.date==date].genus.unique()):
                yield date+"|"+genus,d[(d.date!=date)&(d.genus!=genus)],d[(d.date==date)&(d.genus==genus)]
def evaluate(d,models,cohort,scenario,pen):
    rows=[];coverage=[];coef=[]
    for model in models:
        _,terms=predict(d,d,model,pen)
        coef.extend(dict(cohort=cohort,scenario=scenario,model=model,term=n,estimate=v) for n,v in terms)
    for scheme in ["date","genus_date","season"]:
        for fold,train,test in design(d,scheme):
            ok=train.date.nunique()>=3 and train.species.nunique()>=3 and train.genus.nunique()>=2 and len(test)>0
            coverage.append(dict(cohort=cohort,scenario=scenario,scheme=scheme,fold=fold,train_dates=train.date.nunique(),train_species=train.species.nunique(),train_genera=train.genus.nunique(),test_rows=len(test),eligible=ok))
            if not ok:continue
            assert not set(train.date)&set(test.date)
            if scheme=="genus_date":assert not set(train.genus)&set(test.genus)
            for model in models:
                p,_=predict(train,test,model,pen)
                q=test[KEY+["genus","gap","closed","total"]].copy()
                q["cohort"]=cohort;q["scenario"]=scenario;q["scheme"]=scheme;q["model"]=model
                q["known_species"]=q.species.isin(train.species);q["p"]=p
                y=(q.gap/q.total).to_numpy()
                q["loss"]=-y*np.log(p)-(1-y)*np.log1p(-p)
                rows.append(q)
    return pd.concat(rows,ignore_index=True),pd.DataFrame(coverage),pd.DataFrame(coef)
def main():
    OUT.mkdir(exist_ok=True)
    d=load()
    out=[];cov=[];coef=[];inv=[];obs=[]
    for cohort,trait in [("all",False),("traits",True)]:
        for scenario,minimum,pen in [("primary",5,1.),("min10",10,1.),("half_penalty",5,.5),("double_penalty",5,2.)]:
            p=roster(d,minimum,trait)
            inv.append(dict(cohort=cohort,scenario=scenario,species=p.species.nunique(),genera=p.genus.nunique(),dates=p.date.nunique(),pairs=len(p),minutes=int(p.total.sum()),species_dates=len(p[["species","date"]].drop_duplicates())))
            a,b,c=evaluate(p,BASEMODELS+(["trait_main","trait_interaction"] if trait else []),cohort,scenario,pen)
            out.append(a);cov.append(b);coef.append(c)
            if scenario=="primary":
                g=p.groupby(["height","species"])[["gap","closed","total"]].sum().reset_index()
                g["share"]=g.gap/g.total;g["cohort"]=cohort
                obs.append(g)
    a=pd.concat(out,ignore_index=True);c=pd.concat(cov,ignore_index=True);cf=pd.concat(coef,ignore_index=True)
    iv=pd.DataFrame(inv);o=pd.concat(obs,ignore_index=True)
    assert not a.duplicated(["cohort","scenario","scheme","model"]+KEY).any()
    a.to_csv(OUT/"held_rows.csv",index=False);c.to_csv(OUT/"coverage.csv",index=False);cf.to_csv(OUT/"coefficients.csv",index=False);iv.to_csv(OUT/"inventory.csv",index=False);o.to_csv(OUT/"species_height_observed.csv",index=False)
    site=a.groupby(["cohort","scenario","scheme","model","date","species"]).loss.mean().groupby(["cohort","scenario","scheme","model","date"]).mean().reset_index()
    site.to_csv(OUT/"date_scores.csv",index=False)
    w=site.pivot(index=["cohort","scenario","scheme","date"],columns="model",values="loss")
    s=w.groupby(level=[0,1,2]).mean()
    for new,old in [("height","common"),("species_height","species"),("species_height_variable","species_height"),("trait_main","species_height"),("trait_interaction","trait_main")]:
        v=w[[new,old]].dropna()
        s[new+"_gain"]=(v[old]-v[new]).groupby(level=[0,1,2]).mean()
        s[new+"_wins"]=(v[new]<v[old]).groupby(level=[0,1,2]).sum()
    s["dates"]=w.groupby(level=[0,1,2]).size()
    s.to_csv(OUT/"summary.csv")
    print("INVENTORY");print(iv.to_string(index=False))
    print("PRIMARY OBSERVED POOLED");print(o.groupby(["cohort","height"]).agg(taxa=("species","size"),gap=("gap","sum"),total=("total","sum"),equal_species_share=("share","mean")).to_string())
    print("PRIMARY COEFFICIENTS");print(cf.query("scenario=='primary' and term in ['intercept','height','AR','PF','AR_height','PF_height']").to_string(index=False))
    print("PRIMARY SCORES");print(s.xs("primary",level="scenario").to_string())
    print("SENSITIVITY HEIGHT GAINS");print(s[["species_height_gain","species_height_wins","species_height_variable_gain","species_height_variable_wins","trait_interaction_gain","trait_interaction_wins","dates"]].to_string())
    print("COVERAGE");print(c.groupby(["cohort","scenario","scheme"]).agg(folds=("fold","size"),eligible=("eligible","sum"),test_rows=("test_rows","sum")).to_string())
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
