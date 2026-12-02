"""V3C: observed label composition versus within-label recorded height allocation."""
import hashlib,io,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit,logit
import paired_height_allocation_v3b as v
OUT=Path("layered_v3ca");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"a650d69a8e8d42e1d290e14a5972082d9587f07d","scope":"conditional on recorded label composition; not prospective SDM or actual flight height"}
LABELS=["Pkuh_Pnat","Ppip","Ppyg"]
MODELS=["L","LH","LHI"]
GROUP="Pipistrelloid"
ck=v.ck
def sha(x):return hashlib.sha256(x).hexdigest()
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V3CA_STAGE",R["status"],flush=True)
def archive():
    raw=Path("v3b.zip").read_bytes()
    ck(sha(raw)=="59fa5df333bf68dc8b9c8a7077e53f70fb05e5c6e761b1c4424ff58b17c32e07","V3B archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"V3B CRC");b=z.read("receipt.json");f=z.read("held_fold_scores.csv")
        ck(sha(b)=="e024cd0d5880a1990e6b260cd8824cf5ca5bd0c969949a537d5a28d558b1c5cb" and sha(f)=="e4d2022190482b3fdd6755efcd6725c08c5df80859c0764f9f74c8626cd5ee27","V3B member hashes")
    r=json.loads(b);ck(r["status"]=="COMPLETE" and r["habitat_promoted_groups"]==[GROUP],"V3B decision")
    return r,pd.read_csv(io.BytesIO(f))
def precise_fit(X,y,w,xt):
    pen=np.r_[.001,np.full(X.shape[1]-1,.1)]
    def objective(b):
        u=X@b;return float(w@(np.logaddexp(0,u)-y*u)+.5*(pen*b*b).sum())
    def solve(b):
        for _ in range(150):
            u=X@b;p=expit(u)
            g=X.T@(w*(p-y))+pen*b
            if np.max(abs(g))<=1e-12:return b,float(np.max(abs(g)))
            H=X.T@((w*p*(1-p))[:,None]*X)+np.diag(pen)
            step=np.linalg.solve(H,g)
            if np.max(abs(g))<1e-7:
                b=b-step;continue
            old=objective(b);rate=1.
            for _ in range(50):
                nxt=b-rate*step
                if objective(nxt)<=old-1e-4*rate*float(g@step)+1e-15:break
                rate*=.5
            else:raise ValueError("Newton line search")
            b=nxt
        raise ValueError("Newton convergence")
    init=np.r_[logit(np.clip(w@y,1e-5,1-1e-5)),np.zeros(X.shape[1]-1)]
    b1,g1=solve(init);b2,g2=solve(np.zeros(X.shape[1]))
    a=expit(xt@b1);b=expit(xt@b2)
    ck(np.max(abs(a-b))<=1e-9 and np.isfinite(a).all(),"Newton two-start equivalence")
    return np.clip(a,1e-12,1-1e-12),max(g1,g2)
def prepare(data,prev,foldtable):
    t=v.prepare(data);d=t[(t.echolocation_group==GROUP)&(t.total>0)].copy().reset_index(drop=True)
    ck(len(d)==85,"positive group roster")
    drone=sorted(t.multicopter.unique());hab=sorted(t.habitat.unique())
    # Original BFGS replay is preserved as a distinct numerical diagnostic.
    # Independently converged Newton solutions are checked against the archived and fresh BFGS scores.
    old=prev["results"][GROUP];errors=[];cases={};diagnostics={};stable={}
    original_fit=v.fit
    R["numerical_replay"]={"runtime":{"python":__import__("sys").version,"numpy":np.__version__,"pandas":pd.__version__,"scipy":__import__("scipy").__version__},"splits":diagnostics}
    for split in v.SPLITS:
        f,info=v.folds(d,split);ck(info==old["support"][split],"V3B support replay")
        v.fit=original_fit
        fresh,rows=v.evaluate(d,GROUP,split,f,drone,hab);cases[split]=f
        prior=old["splits"][split]
        a=pd.DataFrame(rows).sort_values("fold").reset_index(drop=True)
        b=foldtable[(foldtable.group==GROUP)&(foldtable.split==split)].sort_values("fold").reset_index(drop=True)
        ck(len(a)==len(b) and np.array_equal(a.fold,b.fold),"V3B fold roster")
        ck(np.array_equal(a.surveys,b.surveys) and np.max(abs(a.weight-b.weight))<1e-12 and np.max(abs(a.N-b.N))<1e-12,"V3B weights/counts/neutral")
        score_error={name:abs(val-prior["scores"][name]) for name,val in fresh["scores"].items()}
        gain_error={name:abs(val-prior["gains"][name]) for name,val in fresh["gains"].items()}
        fold_gain_error=float(np.max(abs(np.array(fresh["fold_DH_D"])-np.array(prior["fold_DH_D"]))))
        fold_error=float(np.max(abs(a[["weight","surveys"]+v.MODELS+["DH_D"]].to_numpy()-b[["weight","surveys"]+v.MODELS+["DH_D"]].to_numpy())))
        worst=max(*score_error.values(),*gain_error.values(),fold_gain_error,fold_error);errors.append(worst)
        diag={"fresh_original_score_error":score_error,"fresh_original_gain_error":gain_error,"fresh_original_fold_gain_error":fold_gain_error,"fresh_original_fold_table_error":fold_error,"original_strict_error":worst,"archived_max_gradient":prior["max_gradient"],"fresh_max_gradient":fresh["max_gradient"]}
        diagnostics[split]=diag;save()
        v.fit=precise_fit
        converged,rows2=v.evaluate(d,GROUP,split,f,drone,hab)
        z=pd.DataFrame(rows2).sort_values("fold").reset_index(drop=True)
        ck(np.array_equal(z.fold,b.fold) and np.array_equal(z.surveys,b.surveys) and np.max(abs(z.weight-b.weight))<1e-12 and np.max(abs(z.N-b.N))<1e-12,"Newton support/neutral")
        diag["newton_max_gradient"]=converged["max_gradient"];diag["bounds"]={}
        for model,pdim in [("G",1),("D",2),("H",3),("DH",4)]:
            checks={}
            for name,table,gmax in [("archived",b,prior["max_gradient"]),("fresh",a,fresh["max_gradient"])]:
                bound=pdim*(float(gmax)+converged["max_gradient"])/.001
                actual=np.abs(table[model].to_numpy()-z[model].to_numpy())/z.weight.to_numpy()
                maxerr=float(actual.max())
                checks[name]={"max_normalized_fold_score_error":maxerr,"strong_convexity_bound":bound,"pass":bool(maxerr<=bound+1e-12)}
            diag["bounds"][model]=checks
        diag["converged_gains"]=converged["gains"]
        diag["converged_interval"]=converged["DH_D_interval"]
        diag["converged_fold_gain"]=converged["fold_DH_D"]
        save()
        ck(all(q["pass"] for a0 in diag["bounds"].values() for q in a0.values()),"replay exceeds certified numerical bound")
        stable[split]=converged
    R["V3B_max_replay_error"]=max(errors)
    R["original_strict_replay_pass"]=bool(max(errors)<1e-9)
    R["converged_V3B_screen"]=bool(all(x["gains"]["DH_D"]>0 and x["gains"]["DH_G"]>0 for x in stable.values()) and all(stable[k]["DH_D_interval"][0]>0 for k in ["night","route"]) and len(stable["site"]["fold_DH_D"])==2 and min(stable["site"]["fold_DH_D"])>0)
    save()
    ck(R["converged_V3B_screen"] and old["habitat_screen"],"converged V3B decision changed")
    R["numerical_equivalence_pass"]=True
    v.fit=precise_fit
    raw=pd.read_csv(io.BytesIO(data["table"]),sep="\t",encoding="utf-8-sig",dtype=str,keep_default_na=False)
    raw=raw[raw.echolocation_group==GROUP].copy();raw.bat_activity=pd.to_numeric(raw.bat_activity,errors="raise")
    ck(sorted(raw.species.unique())==LABELS,"fixed recorded labels")
    table=raw.pivot(index=v.KEY,columns=["species","recording_height"],values="bat_activity")
    table=table.reindex(pd.MultiIndex.from_frame(d[v.KEY]))
    lo=table.loc[:,[(s,"ground") for s in LABELS]].to_numpy(float)
    hi=table.loc[:,[(s,"104m") for s in LABELS]].to_numpy(float)
    n=lo+hi
    ck(np.isfinite(n).all() and np.array_equal(lo.sum(1),d.ground.to_numpy()) and np.array_equal(hi.sum(1),d["104m"].to_numpy()),"label reconciliation")
    a=n/d.total.to_numpy()[:,None];y=np.divide(hi,n,out=np.zeros_like(hi),where=n>0)
    ck(np.allclose(a.sum(1),1,atol=1e-12) and np.max(abs((a*y).sum(1)-d.y))<1e-12,"mixture identity")
    R["label_support"]={s:{"positive_surveys":int((n[:,k]>0).sum()),"ground":int(lo[:,k].sum()),"high":int(hi[:,k].sum()),"habitats":{h:int(((d.habitat==h)&(n[:,k]>0)).sum()) for h in hab}} for k,s in enumerate(LABELS)}
    return d,a,y,n,drone,hab,cases
def decompose(d,a,y,hab):
    w=v.wt(d);by={}
    for h in hab:
        m=d.habitat.eq(h).to_numpy();ww=w[m]/w[m].sum()
        p=ww@a[m];num=ww@(a[m]*y[m]);q=np.divide(num,p,out=np.full_like(p,np.nan),where=p>0)
        mu=float(ww@d.loc[m,"y"].to_numpy())
        ck(abs(num.sum()-mu)<1e-12 and abs(p.sum()-1)<1e-12,"habitat mixture")
        by[h]={"surveys":int(m.sum()),"p":p.tolist(),"Q":[float(x) if np.isfinite(x) else None for x in q],"group_share":mu}
    out={}
    for h in ["forest","meadow"]:
        a1,a0=by[h],by["waterbody"];p1,p0=np.array(a1["p"]),np.array(a0["p"])
        if min(p1.min(),p0.min())<=0:
            out[h+"_waterbody"]={"support":False};continue
        q1,q0=np.array(a1["Q"]),np.array(a0["Q"])
        comp=(p1-p0)*(q1+q0)/2;within=(q1-q0)*(p1+p0)/2;delta=a1["group_share"]-a0["group_share"]
        ck(abs(comp.sum()+within.sum()-delta)<1e-12,"decomposition")
        out[h+"_waterbody"]={"support":True,"delta":delta,"composition":float(comp.sum()),"within_label":float(within.sum()),"label_composition_terms":comp.tolist(),"label_within_terms":within.tolist()}
    return {"habitat":by,"contrasts":out,"labels":LABELS}
def design(d,drone,hab):
    n=len(d);L=np.tile(np.eye(3),(n,1))
    D=np.repeat(d.multicopter.eq(drone[1]).to_numpy(float),3)[:,None]
    H=np.repeat(np.column_stack([d.habitat.eq(h).to_numpy(float) for h in hab[1:]]),3,axis=0)
    base=np.column_stack([L,D]);interaction=np.column_stack([L[:,i]*H[:,j] for i in [1,2] for j in [0,1]])
    return {"L":base,"LH":np.column_stack([base,H]),"LHI":np.column_stack([base,H,interaction])}
def fit(X,y,w,xt):
    pen=np.r_[np.full(3,.001),np.full(X.shape[1]-3,.1)]
    def fun(b):
        u=X@b;return float(w@(np.logaddexp(0,u)-y*u)+.5*(pen*b*b).sum())
    def jac(b):return X.T@(w*(expit(X@b)-y))+pen*b
    init=np.zeros(X.shape[1]);init[:3]=logit(np.clip(w@y,1e-5,1-1e-5))
    r=minimize(fun,init,jac=jac,method="BFGS",options={"gtol":1e-10,"maxiter":500})
    grad=float(np.max(abs(jac(r.x))))
    ck(np.isfinite(r.x).all() and grad<1e-7,"label ridge gradient")
    return np.clip(expit(xt@r.x),1e-12,1-1e-12),grad
def admission(d,a,n,original):
    w=v.wt(d);use=np.zeros(len(d),bool);cases=[];omitted=[];interaction=[]
    for k,tr,te in original:
        ds=d.loc[tr];nn=n[tr];support=[]
        for j,s in enumerate(LABELS):
            g=ds.loc[nn[:,j]>0]
            support.append({"label":s,"positive_surveys":len(g),"nights":g.night.nunique(),"routes":g.route.nunique()})
        gate=all(x["positive_surveys"]>=5 and x["nights"]>=3 and x["routes"]>=2 for x in support)
        if not gate:
            omitted.append({"fold":len(cases)+len(omitted),"labels":support});continue
        ck(not (use&te).any(),"fold overlap");use|=te;cases.append((k,tr,te))
        interaction.append({s:[h for h in sorted(d.habitat.unique()) if not ((ds.habitat==h)&(nn[:,j]>0)).any()] for j,s in enumerate(LABELS)})
    wa=w[:,None]*a
    label_cov=np.divide(wa[use].sum(0),wa.sum(0),out=np.zeros(3),where=wa.sum(0)>0)
    cov=float(w[use].sum());acov=float(wa[use].sum())
    info={"original_folds":len(original),"admitted_folds":len(cases),"group_coverage":cov,"label_weight_coverage":acov,"label_coverage":dict(zip(LABELS,label_cov.tolist())),"omitted":omitted,"unsupported_label_habitats":interaction,"pass":bool(cov>=.8-1e-12 and acov>=.8-1e-12 and min(label_cov)>=.8-1e-12)}
    return cases,info
def evaluate(d,a,y,n,drone,hab,split,cases):
    X=design(d,drone,hab);groupX=v.Xmat(d,drone,hab);p=np.full((len(d),3,len(MODELS)),np.nan);base=np.full(len(d),np.nan);grads=[]
    for k,tr,te in cases:
        ck(not (set(d.loc[tr,split])&set(d.loc[te,split])),"disjoint split")
        w=v.wt(d.loc[tr]);ww=(w[:,None]*a[tr]).ravel();positive=ww>0;yt=y[tr].ravel()
        ck(abs(ww.sum()-1)<1e-12,"label row weights")
        for i,model in enumerate(MODELS):
            z,g=fit(X[model][np.repeat(tr,3)][positive],yt[positive],ww[positive],X[model][np.repeat(te,3)])
            p[te,:,i]=z.reshape(-1,3);grads.append(g)
        base[te],g=v.fit(groupX["D"][tr],d.loc[tr,"y"].to_numpy(),w,groupX["D"][te]);grads.append(g)
    use=np.isfinite(p).all((1,2));dd=d.loc[use];w=v.wt(dd);aa=a[use];yy=y[use];pp=p[use];weight=w[:,None]*aa
    ck(abs(weight.sum()-1)<1e-12,"held label weights")
    ll=v.score(yy[:,:,None],pp);mix=(aa[:,:,None]*pp).sum(1);gl=v.score(dd.y.to_numpy()[:,None],mix);bl=v.score(dd.y.to_numpy(),base[use])
    l=(weight[:,:,None]*ll).sum((0,1));g=w@gl;bd=float(w@bl)
    perlabel={}
    for j,s in enumerate(LABELS):
        z=weight[:,j].sum();ck(z>0,"held label support")
        perlabel[s]={k:float(weight[:,j]@ll[:,j,i]/z) for i,k in enumerate(MODELS)}
    records=[]
    for k in sorted(dd[split].unique()):
        m=dd[split].eq(k).to_numpy();r={"split":split,"fold":len(records),"weight":float(w[m].sum()),"surveys":int(m.sum()),"group_D":float(w[m]@bl[m])}
        for i,model in enumerate(MODELS):
            r["label_"+model]=float((weight[m]*ll[m,:,i]).sum());r["group_"+model]=float(w[m]@gl[m,i])
        r["label_LH_L"]=r["label_LH"]-r["label_L"];r["group_LH_L"]=r["group_LH"]-r["group_L"]
        records.append(r)
    tab=pd.DataFrame(records)
    ck(max(abs(tab["label_"+k].sum()-l[i]) for i,k in enumerate(MODELS))<1e-12 and max(abs(tab["group_"+k].sum()-g[i]) for i,k in enumerate(MODELS))<1e-12,"held fold identity")
    result={"surveys":len(dd),"label_scores":dict(zip(MODELS,l.tolist())),"group_scores":dict(zip(MODELS,g.tolist())),"group_D":bd,"label_LH_L":float(l[1]-l[0]),"label_LHI_LH":float(l[2]-l[1]),"group_LH_L":float(g[1]-g[0]),"group_L_D":float(g[0]-bd),"group_LHI_LH":float(g[2]-g[1]),"label_interval":v.boot(tab,"label_LH_L",20261202) if split!="site" else None,"mixture_interval":v.boot(tab,"group_LH_L",20261202) if split!="site" else None,"fold_label_gain":(tab.label_LH_L/tab.weight).tolist(),"fold_mixture_gain":(tab.group_LH_L/tab.weight).tolist(),"label_scores_by_label":perlabel,"max_gradient":max(grads)}
    return result,records
def toy():
    d=pd.DataFrame({"site":["a","a","b","b"],"night":["1","2","1","2"],"habitat":["forest","waterbody","forest","waterbody"],"multicopter":["x","y","x","y"]})
    a=np.array([[.2,.3,.5],[.4,.1,.5],[.3,.2,.5],[.2,.4,.4]]);y=np.full((4,3),.5);d["y"]=(a*y).sum(1)
    X=design(d,["x","y"],["forest","meadow","waterbody"]);ww=(v.wt(d)[:,None]*a).ravel();p,g=fit(X["L"],y.ravel(),ww,X["L"]);ck(np.max(abs(p-.5))<1e-8,"neutral toy")
def main():
    toy();R["status"]="SOURCE";save();prev,tab=archive();data=v.fetch()
    R["status"]="REPLAY";save();d,a,y,n,drone,hab,orig=prepare(data,prev,tab)
    R["decomposition"]=decompose(d,a,y,hab);R["status"]="SUPPORT";save();results={};support={};rows=[]
    for split in v.SPLITS:
        cases,info=admission(d,a,n,orig[split]);support[split]=info;R["support"]=support;save()
        if info["pass"]:
            results[split],rr=evaluate(d,a,y,n,drone,hab,split,cases);rows.extend(rr)
        R["results"]=results;save()
    R["within_label_habitat_screen"]=bool(len(results)==3 and all(x["label_LH_L"]>0 and x["group_LH_L"]>0 for x in results.values()) and all(results[k]["label_interval"][0]>0 for k in ["night","route"]) and len(results["site"]["fold_label_gain"])==2 and min(results["site"]["fold_label_gain"])>0)
    if rows:pd.DataFrame(rows).to_csv(OUT/"held_fold_scores.csv",index=False)
    R["status"]="COMPLETE" if len(results)==3 else "PARTIAL_SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,ValueError) else None);save();raise
