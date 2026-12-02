"""Axis-restricted composition prediction; fixed existing forest panels only."""
import importlib.util
import json
import pathlib
import sys
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
import score
import belarus

ROOT=pathlib.Path(__file__).resolve().parent
OUT=pathlib.Path("axis_restricted_v1");OUT.mkdir(exist_ok=True)
BASIS=np.array([[-1.,0.,1.],[-1.,2.,-1.]])/np.sqrt([[2.],[6.]])
REPORT=OUT/"report.json"
report={"status":"START","protocol_commit":"ae3ab570a8c957383c4b20ac06a5d0443995afb9","old_input_head":"6dfa0c63266ce077daab7dd2a95930fab649222c","panels":[],"unsupported":[],"limits":["Post-result exploratory model comparison, not independent confirmation.","Recorded compositions, not true flight heights or occupancy.","Uniform and regional rosters differ; no choosing one after scores."]}
def require(ok,msg):
    if not bool(ok):raise ValueError(msg)
def save():
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
def design(train,test,features,kernel):
    mu=train[features].mean()
    sd=train[features].std(ddof=0).replace(0,1)
    tips=train.tip.to_numpy(int)
    chol=np.linalg.cholesky(kernel[np.ix_(tips,tips)])
    def matrix(d):
        k=kernel[np.ix_(d.tip.to_numpy(int),tips)]
        return np.column_stack([np.ones(len(d)),(d[features]-mu)/sd,np.linalg.solve(chol,k.T).T])
    return matrix(train),matrix(test)
def mask_for(p,n_features,model):
    mask=np.ones((p,2),bool)
    # row 0 intercept, row 1 mass, rows 2..n_features additional traits,
    # remaining rows phylogenetic effects. Both baseline axes stay free.
    if model=="V":mask[2:1+n_features,1]=False
    if model=="M":mask[2:1+n_features,0]=False
    return mask
def objective(flat,x,freq,offset,mask):
    beta=np.zeros(mask.shape);beta[mask]=flat
    eta=x@beta@BASIS+offset
    lp=eta-logsumexp(eta,axis=1,keepdims=True)
    grad=x.T@(np.exp(lp)-freq)@BASIS.T
    grad[1:]+=beta[1:]
    return float(-np.sum(freq*lp)+.5*np.sum(beta[1:]**2)),grad[mask]
def predict(train,test,features,kernel,model,offset=None):
    x,z=design(train,test,features,kernel)
    raw=train[score.LAYERS].to_numpy(float)
    require(np.isfinite(raw).all() and (raw>=0).all() and (raw.sum(1)>0).all(),"invalid training counts")
    freq=raw/raw.sum(1,keepdims=True)
    off=score.offsets(train)
    mask=mask_for(x.shape[1],len(features),model)
    fit=minimize(objective,np.zeros(mask.sum()),args=(x,freq,off,mask),jac=True,method="L-BFGS-B",
                 options={"ftol":1e-15,"gtol":1e-9,"maxiter":1500,"maxls":50})
    grad=float(np.max(np.abs(fit.jac)))
    require(fit.success and grad<1e-6,"optimizer failed "+model+" "+str(fit.message)+" "+str(grad))
    beta=np.zeros(mask.shape);beta[mask]=fit.x
    require((beta[~mask]==0).all(),"masked coefficient not zero")
    if offset is None:offset=score.offsets(test)
    eta=z@beta@BASIS+offset
    lp=eta-logsumexp(eta,axis=1,keepdims=True)
    require(np.isfinite(lp).all() and np.allclose(np.exp(lp).sum(1),1),"invalid probability")
    return lp,{"free_parameters":int(mask.sum()),"max_gradient":grad,"iterations":int(fit.nit)}
def self_test():
    require(np.allclose(BASIS@BASIS.T,np.eye(2)) and np.allclose(BASIS.sum(1),0),"basis")
    rng=np.random.default_rng(20261202)
    x=np.column_stack([np.ones(8),rng.normal(size=(8,5))])
    f=rng.dirichlet([1,2,3],size=8);off=rng.normal(size=(8,3))
    require(mask_for(6,3,"V").sum()==mask_for(6,3,"M").sum(),"parameter count")
    for m in ["B","F","V","M"]:
        mask=mask_for(6,3,m);b=rng.normal(scale=.3,size=mask.sum())
        val,grad=objective(b,x,f,off,mask)
        eps=1e-6;fd=[]
        for i in range(len(b)):
            p=b.copy();q=b.copy();p[i]+=eps;q[i]-=eps
            fd.append((objective(p,x,f,off,mask)[0]-objective(q,x,f,off,mask)[0])/(2*eps))
        require(np.max(np.abs(grad-np.array(fd)))<1e-7,"gradient")
    for axis,m in [(0,"V"),(1,"M")]:
        beta=np.zeros((6,2));beta[2,axis]=.7
        effect=(x@beta@BASIS)@BASIS.T
        require(np.allclose(effect[:,1-axis],0),"axis leakage")
    # Full likelihood is invariant under orthonormal rotation, including penalty.
    b=rng.normal(size=(6,2));old_basis=score.BASIS
    bo=b@BASIS@old_basis.T
    require(np.allclose(x@b@BASIS,x@bo@old_basis) and np.allclose((b[1:]**2).sum(),(bo[1:]**2).sum()),"basis invariance")
    print("AXIS_SELF_TEST_OK",flush=True)
def metrics(y,lp):
    require(np.isfinite(y).all() and (y>=0).all() and (y.sum(1)>0).all() and len(y)>=3,"invalid test counts")
    freq=y/y.sum(1,keepdims=True)
    e=np.log(y+.5)-lp;e-=e.mean(1,keepdims=True)
    total=float(2*e.var(0,ddof=1).mean())
    ans={"pair_clr_mse":total,"log_loss":float(-(freq*lp).sum(1).mean())}
    if y.shape[1]==3:
        a=e@BASIS.T
        ans.update(vertical_mse=float(2*a[:,0].var(ddof=1)/3),middle_mse=float(2*a[:,1].var(ddof=1)/3))
        require(abs(ans["vertical_mse"]+ans["middle_mse"]-total)<1e-10,"component sum")
    return ans
def replay_metrics(new,old,description):
    for k in ["pair_clr_mse","log_loss"]:
        ref=float(old["species_pair_clr_mse"] if k=="pair_clr_mse" and "species_pair_clr_mse" in old else old[k])
        diff=abs(new[k]-ref)
        require(diff<=1e-6,description+" legacy metric mismatch "+k+" "+str(diff))
        report["max_metric_replay_difference"]=max(report.get("max_metric_replay_difference",0.),diff)
def original_probs(lp,train,test,cols,kernel,offset):
    old=score.predict(train,test,cols,kernel,test_log_effort=offset)
    diff=float(np.max(np.abs(np.exp(lp)-np.exp(old))))
    require(diff<=1e-6,"rotated old probability replay mismatch "+str(diff))
    report["max_probability_replay_difference"]=max(report.get("max_probability_replay_difference",0.),diff)
def comparison(train,test,full,kernel,tag,legacy,offset=None,swiss=False,legacy_probs=None):
    require(min(len(train),len(test))>=3,"insufficient support")
    trnames=train.species if "species" in train else train.index
    tenames=test.species if "species" in test else test.index
    require(len(set(trnames)&set(tenames))==0,"species leakage")
    y=test[["closed_low","closed_high"] if swiss else score.LAYERS].to_numpy(float)
    preds={};models={}
    # B and F must replay prior fits before evaluating V and M.
    for m in ["B","F","V","M"]:
        cols=score.MASS if m=="B" else full
        lp,diag=predict(train,test,cols,kernel,m,offset)
        if m in ("B","F"):
            original_probs(lp,train,test,cols,kernel,offset)
            if legacy_probs is not None:
                prev=legacy_probs[m].loc[list(tenames)].to_numpy(float)
                diff=float(np.max(np.abs(np.exp(lp)-prev)))
                require(diff<=1e-6,"saved probabilities mismatch")
                report["max_saved_probability_difference"]=max(report.get("max_saved_probability_difference",0.),diff)
        if swiss:
            lp=lp[:,[0,2]]
            lp=lp-logsumexp(lp,axis=1,keepdims=True)
        met=metrics(y,lp)
        if m in ("B","F"):replay_metrics(met,legacy[m],str(tag)+" "+m)
        models[m]={**met,**diag}
    require(models["V"]["free_parameters"]==models["M"]["free_parameters"],"unequal restricted dimensions")
    gains={}
    for m in ["F","V","M"]:
        gains[m+"_vs_B"]={k:models["B"][k]-models[m][k] for k in models["B"] if k in ("pair_clr_mse","log_loss","vertical_mse","middle_mse")}
    for m in ["V","M"]:
        gains[m+"_vs_F"]={k:models["F"][k]-models[m][k] for k in models["B"] if k in ("pair_clr_mse","log_loss","vertical_mse","middle_mse")}
    gains["V_vs_M"]={k:models["M"][k]-models["V"][k] for k in models["B"] if k in ("pair_clr_mse","log_loss","vertical_mse","middle_mse")}
    report["panels"].append({**tag,"train":len(train),"test":len(test),"models":models,"gains":gains})
    print("AXIS_PANEL="+json.dumps({"tag":tag,"train":len(train),"test":len(test),"gains":gains},allow_nan=False),flush=True)
def old_rows(df,models):
    return {m:df.loc[df.model.eq(n)].iloc[0].to_dict() for m,n in models.items()}
def saved_probs(df,models,columns=score.LAYERS):
    return {m:df.loc[df.model.eq(n)].set_index("species")[columns] for m,n in models.items()}
def primary():
    for regional in [False,True]:
        data,models,rosters,kernel=score.model_data(regional)
        required=dict(rosters)["with_call"]
        full_name="aspect_diet_call" if regional else "wing_diet_call"
        prefix="regional_" if regional else ""
        olds=pd.read_csv(ROOT/(prefix+"scores.csv"))
        probs=pd.read_csv(ROOT/(prefix+"predictions.csv"))
        for cutoff in [5,10]:
            eligible=data[data[score.LAYERS].sum(1)>=cutoff].dropna(subset=required+["tip"])
            for held in score.EFFORT:
                test=eligible[eligible.forest.eq(held)]
                train=eligible[eligible.forest.ne(held)&~eligible.species.isin(test.species)]
                tag={"source":"regional" if regional else "uniform","held_forest":held,"threshold":cutoff}
                old=olds.query("threshold==@cutoff and roster=='with_call' and held_forest==@held")
                pr=probs.query("threshold==@cutoff and roster=='with_call' and held_forest==@held")
                if min(len(train),len(test))<3:
                    require(old.empty and pr.empty,"old support mismatch")
                    report["unsupported"].append({**tag,"train":len(train),"test":len(test)})
                    continue
                lookup={"B":"base","F":full_name}
                require(set(test.species)==set(pr.loc[pr.model.eq("base"),"species"]),"old roster mismatch")
                comparison(train,test,models[full_name],kernel,tag,old_rows(old,lookup),legacy_probs=saved_probs(pr,lookup))
    # Exact regional Belarus panels from original seven matched nights.
    data,models,rosters,kernel=score.model_data(True)
    required=dict(rosters)["with_call"]
    european=data.loc[data.forest.eq("Bavarian")].dropna(subset=required+["tip"])
    nights=pd.read_csv(ROOT/"belarus_matched_nights.csv")
    require(len(nights)==42 and nights.date.nunique()==7 and nights.plot_def.nunique()==1 and not nights.duplicated(["plot_def","date","structure","height"]).any(),"Belarus support")
    grouped=nights.groupby(["structure","height"])[list(belarus.CODES)].sum().rename(columns=belarus.CODES)
    profiles={s:grouped.loc[s].reindex(belarus.LEVELS).T.set_axis(score.LAYERS,axis=1) for s in belarus.STRUCTURES}
    olds=pd.read_csv(ROOT/"belarus_scores.csv");probs=pd.read_csv(ROOT/"belarus_predictions.csv")
    ref=pd.read_csv(ROOT/"regional_predictions.csv")
    for cutoff in [5,10]:
        train=data.loc[data.forest.eq("Amana")&(data[score.LAYERS].sum(1)>=cutoff)].dropna(subset=required+["tip"])
        eligible={s:set(p.index[p.sum(1)>=cutoff]) for s,p in profiles.items()}
        for structure,p in profiles.items():
            test=european.drop(columns=score.LAYERS).merge(p,left_on="species",right_index=True,validate="one_to_one")
            for roster,named in [("within_structure",eligible[structure]),("same_species_both",set.intersection(*eligible.values()))]:
                take=test[test.species.isin(named)].sort_values("species")
                tag={"source":"belarus","held_forest":"Belarus","structure":structure,"roster":roster,"threshold":cutoff}
                old=olds.query("threshold==@cutoff and structure==@structure and roster==@roster")
                pr=probs.query("threshold==@cutoff and structure==@structure and roster==@roster")
                require(len(old)==3 and int(old.test.iloc[0])==len(take),"Belarus roster/support")
                if min(len(train),len(take))<3:
                    require(pr.empty and old.species_pair_clr_mse.isna().all(),"old Belarus admission")
                    report["unsupported"].append({**tag,"train":len(train),"test":len(take)})
                    continue
                lookup={"B":"base","F":"aspect_diet_call"}
                require(set(take.species)==set(pr.loc[pr.model.eq("base"),"species"]),"Belarus roster mismatch")
                saved=saved_probs(pr,lookup,["predicted_"+l for l in score.LAYERS])
                for m in lookup:
                    refm=ref.query("threshold==@cutoff and roster=='with_call' and held_forest=='Bavarian' and model==@lookup[@m]") if False else ref[(ref.threshold==cutoff)&ref.roster.eq("with_call")&ref.held_forest.eq("Bavarian")&ref.model.eq(lookup[m])]
                    refm=refm.set_index("species")[score.LAYERS]
                    shared=saved[m].index.intersection(refm.index)
                    require(np.allclose(saved[m].loc[shared].to_numpy(),refm.loc[shared].to_numpy(),atol=1e-8),"Belarus shared prediction mismatch")
                comparison(train,take,models["aspect_diet_call"],kernel,tag,old_rows(old,lookup),offset=np.zeros(3),legacy_probs=saved)
def swiss_external():
    f=ROOT.parent/"structure_height_transfer"/"analyze.py"
    spec=importlib.util.spec_from_file_location("structure_height_transfer_analysis",f)
    a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
    eu,kernel=a.with_traits(False);br,_=a.with_traits(True)
    brazil=pd.read_csv(ROOT/"profiles.csv").query("forest=='Amana'").set_index("species").join(br,how="inner")
    sr=pd.read_csv(f.parent/"swiss.csv").query("exact")
    swiss=sr.set_index(a.species_key(sr.taxon)).join(eu,how="inner")
    olds=pd.read_csv(f.parent/"swiss_vertical.csv")
    for cutoff in [5,10]:
        train=brazil[brazil[score.LAYERS].sum(1)>=cutoff]
        test=swiss[(swiss.closed_low+swiss.closed_high)>=cutoff]
        require(len(train)==(7 if cutoff==5 else 6) and len(test)==(8 if cutoff==5 else 7),"Swiss support")
        tag={"source":"swiss_two_layer","held_forest":"Swiss","threshold":cutoff}
        comparison(train,test,a.FEATURES,kernel,tag,old_rows(olds[olds.threshold.eq(cutoff)],{"B":"base","F":"traits"}),offset=np.zeros(3),swiss=True)
def decide():
    p=[x for x in report["panels"] if x["source"]=="regional" or (x["source"]=="belarus" and x["structure"]=="gap" and x["roster"]=="within_structure")]
    require(len(p)==6,"primary panel count")
    def pass_panel(x):
        return x["gains"]["V_vs_B"]["pair_clr_mse"]>0 and x["gains"]["V_vs_F"]["pair_clr_mse"]>0 and x["gains"]["V_vs_B"]["vertical_mse"]>0
    report["decision"]={"regional_cutoff5_screen":all(pass_panel(x) for x in p if x["threshold"]==5),
        "regional_cutoff10_screen":all(pass_panel(x) for x in p if x["threshold"]==10),
        "whole_composition_nonworse_vs_B":all(x["gains"]["V_vs_B"]["log_loss"]>=0 for x in p),
        "uniform_support_complete":not any(x["source"]=="uniform" for x in report["unsupported"]),
        "uniform_all_supported_panels_pass":all(pass_panel(x) for x in report["panels"] if x["source"]=="uniform"),
        "independent_confirmation":False,"note":"No positive-screen promotion if matched uniform sensitivity fails or unavailable; retain all scores."}
    report["status"]="COMPLETE_EXPLORATORY";save()
    print("AXIS_DECISION="+json.dumps(report["decision"],allow_nan=False),flush=True)
if __name__=="__main__":
    self_test()
    if "--self-test" not in sys.argv:
        save()
        try:primary();swiss_external();decide()
        except Exception as exc:
            report.update(status="STOP",error=type(exc).__name__+": "+str(exc));save();raise
