"""Matched-roster mechanistic REML forecast; see PROTOCOL.md."""
from pathlib import Path
import sys, json
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import expit, xlogy, xlog1py
from numpy.polynomial.hermite import hermgauss
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"phylogenetic_layer_meta_regression"))
from analysis import load_inputs,panel,INPUT
OUT=HERE/"results"
EXT={"Pinkaiti","Rio_Itaya","Madre_Selva","Mocoa","Caparu"}
NODES,W=hermgauss(30);W/=np.sqrt(np.pi)
DIET=["det_inv","det_vend","det_vect","det_vfish","det_vunk","det_scav","det_fruit","det_nect","det_seed","det_plantother"]
BASE=("canopy","profile")
D=("plant",)
T=("AR","PF")
MODELS={
 "diet16":{"phylogeny":(),"diet":D,"diet_iid":D},
 "diet11":{"phylogeny":(),"environment":BASE,"diet":BASE+D,"diet_context":BASE+D+("plant:profile",),"diet_context_iid":BASE+D+("plant:profile",)},
 "traits11":{"phylogeny":(),"environment":BASE,"traits":BASE+T,"wing_context":BASE+T+("AR:profile",),"call_context":BASE+T+("PF:profile",),"both_context":BASE+T+("AR:profile","PF:profile"),"both_context_iid":BASE+T+("AR:profile","PF:profile")},
 "joint11":{"phylogeny":(),"environment":BASE,"diet":BASE+D,"traits":BASE+T,"joint":BASE+D+T,"joint_diet_context":BASE+D+T+("plant:profile",),"joint_wing_context":BASE+D+T+("AR:profile",),"joint_call_context":BASE+D+T+("PF:profile",),"joint_context":BASE+D+T+("plant:profile","AR:profile","PF:profile"),"joint_context_iid":BASE+D+T+("plant:profile","AR:profile","PF:profile")}
}
EXPECTED={"diet16":(175,55,16),"diet11":(146,43,11),"traits11":(156,48,11),"joint11":(130,35,11)}

def inputs():
    raw,K=load_inputs()
    d=panel(raw,"capture",5,30)
    diet=pd.read_csv(INPUT.parent/"traits.csv")
    ok=diet[DIET].notna().all(axis=1)&np.isclose(diet[DIET].sum(axis=1),100)&diet[DIET].ge(0).all(axis=1)
    diet=diet.loc[ok].copy()
    diet["plant"]=diet[DIET[-4:]].sum(axis=1)/100
    diet=diet[["species","plant"]]
    root=INPUT/"pair_rank/vegetation"
    t=pd.read_csv(root/"reported_traits.csv")
    for col,src in [("AR","aspect.ratio"),("PF","peak.f")]:
        t[col]=np.log(t[src].where(t[src]>0))
    t=t[["species","AR","PF"]]
    e=pd.read_csv(root/"sites.csv")[["forest","profile"]].merge(pd.read_csv(INPUT/"sdm_forest_inputs.csv")[["forest","canopy"]],on="forest",validate="one_to_one")
    d=d.merge(diet,on="species",how="left",validate="many_to_one").merge(t,on="species",how="left",validate="many_to_one").merge(e,on="forest",how="left",validate="many_to_one")
    subsets={"diet16":["plant"],"diet11":[*BASE,"plant"],"traits11":[*BASE,*T],"joint11":[*BASE,*D,*T]}
    rosters={}
    for name,cols in subsets.items():
        q=d.dropna(subset=cols).copy()
        q=q[q.groupby(["forest","condition"]).forest.transform("size")>=2].reset_index(drop=True)
        assert (len(q),q.species.nunique(),q.forest.nunique())==EXPECTED[name],(name,len(q),q.species.nunique(),q.forest.nunique())
        rosters[name]=q
    return rosters,K

def features(train,test,cols):
    names=sorted(set(x for c in cols for x in c.split(":")))
    A={};B={};support=np.ones(len(test),dtype=bool)
    for x in names:
        group="forest" if x in BASE else "species"
        a=train.drop_duplicates(group)[x].to_numpy()
        m,s=a.mean(),a.std()
        if s<=1e-12: raise ValueError("constant training predictor "+x)
        A[x]=(train[x].to_numpy()-m)/s
        B[x]=(test[x].to_numpy()-m)/s
        support &= test[x].between(a.min(),a.max()).to_numpy()
    def matrix(p,n):
        return np.column_stack([np.prod([p[x] for x in c.split(":")],axis=0) for c in cols]) if cols else np.empty((n,0))
    return matrix(A,len(train)),matrix(B,len(test)),support

def fit(train,test,K,cols,iid=False,ridge=1.):
    A,B,support=features(train,test,cols)
    ti=train.tip.to_numpy();tj=test.tip.to_numpy()
    S=(ti[:,None]==ti).astype(float)
    f=train.forest.to_numpy();F=(f[:,None]==f).astype(float)
    P=K[np.ix_(ti,ti)]
    active=[1,2,3] if iid else [0,1,2,3]
    kernels=np.stack([P,S,F,S*F])[active]
    n=len(train);one=np.ones(n);y=train.y.to_numpy();v=train.v.to_numpy()
    base=ridge*(A@A.T)+np.diag(v)
    def obj(t,detail=False):
        C=base+np.einsum("i,ijk->jk",t,kernels)
        L=cho_factor(C,lower=True,check_finite=False)
        i1=cho_solve(L,one,check_finite=False);iy=cho_solve(L,y,check_finite=False)
        xx=one@i1;beta=one@iy/xx;alpha=iy-beta*i1
        val=.5*(2*np.log(np.diag(L[0])).sum()+np.log(xx)+(y-beta)@alpha)
        if detail:
            theta=np.zeros(4);theta[active]=t
            return theta,L,i1,xx,beta,alpha,val
        inv=cho_solve(L,np.eye(n),check_finite=False)
        grad=.5*np.einsum("ij,kij->k",inv-np.outer(i1,i1)/xx-np.outer(alpha,alpha),kernels)
        return val,grad
    starts=[np.array([1.,.25,.25,.36]),np.array([.16,1.,1.,.16])]
    opt=[minimize(obj,s[active],jac=True,bounds=[(0,None)]*len(active),method="L-BFGS-B",options={"ftol":1e-12,"gtol":1e-7,"maxiter":1000}) for s in starts]
    good=[x for x in opt if x.success and np.isfinite(x.fun)]
    if not good: raise RuntimeError([x.message for x in opt])
    if len(good)==2 and abs(good[0].fun-good[1].fun)>1e-5: raise RuntimeError("different optima")
    t,L,i1,xx,beta,alpha,val=obj(min(good,key=lambda x:x.fun).x,True)
    cross=t[0]*K[np.ix_(tj,ti)]+t[1]*(tj[:,None]==ti)+ridge*(B@A.T)
    mu=beta+cross@alpha
    prior=t.sum()+ridge*(B*B).sum(axis=1)
    var=prior-(cross*cho_solve(L,cross.T,check_finite=False).T).sum(axis=1)+(1-cross@i1)**2/xx
    if var.min()<-1e-7: raise RuntimeError("negative variance")
    p=expit(mu[:,None]+np.log(test.effort_ratio.to_numpy())[:,None]+np.sqrt(2*np.maximum(var,0))[:,None]*NODES)@W
    p=np.clip(p,1e-12,1-1e-12)
    coef=ridge*(A.T@alpha)
    if len(cols):
        ca=cho_solve(L,A,check_finite=False)
        vc=ridge*np.eye(len(cols))-ridge**2*(A.T@ca)+ridge**2*np.outer(A.T@i1,A.T@i1)/xx
        se=np.sqrt(np.maximum(np.diag(vc),0))
    else:se=[]
    return p,support,t,coef,se,len(good)

def run(roster,d,K,models):
    rows=[];coefrows=[];varrows=[]
    folds=[("full",set()),*[("one_forest",{x}) for x in sorted(d.forest.unique())],("five_together",EXT)]
    for hold,held in folds:
        train=d[~d.forest.isin(held)].copy()
        test=d[d.forest.isin(held)].copy() if held else train.copy()
        fold="|".join(sorted(held)) if held else "all"
        for model,cols in models.items():
            pred,support,t,coef,se,starts=fit(train,test,K,cols,model.endswith("_iid"))
            varrows.append(dict(roster=roster,holdout=hold,fold=fold,model=model,phylogeny=t[0],species=t[1],forest=t[2],species_forest=t[3],phylo_share=t[0]/t.sum(),converged_starts=starts))
            for c,est,sd in zip(cols,coef,se):coefrows.append(dict(roster=roster,holdout=hold,fold=fold,model=model,term=c,estimate=est,sd=sd,lo=est-1.96*sd,hi=est+1.96*sd))
            if not held:continue
            obs=test.high.to_numpy()/test.records.to_numpy()
            q=test[["forest","condition","species","high","low","records"]].copy()
            q["roster"]=roster;q["holdout"]=hold;q["model"]=model;q["known_species"]=test.species.isin(train.species);q["within_feature_ranges"]=support
            q["p"]=pred;q["loss"]=-xlogy(obs,pred)-xlog1py(1-obs,-pred)
            rows.append(q)
    return pd.concat(rows,ignore_index=True),pd.DataFrame(coefrows),pd.DataFrame(varrows)

def main():
    OUT.mkdir(exist_ok=True)
    rosters,K=inputs()
    rows=[];coefs=[];variances=[]
    for r,d in rosters.items():
        a,b,c=run(r,d,K,MODELS[r])
        rows.append(a);coefs.append(b);variances.append(c)
    a=pd.concat(rows);b=pd.concat(coefs);c=pd.concat(variances)
    a.to_csv(OUT/"held_rows.csv",index=False);b.to_csv(OUT/"coefficients.csv",index=False);c.to_csv(OUT/"variance.csv",index=False)
    assert not a.duplicated(["roster","holdout","model","forest","condition","species"]).any()
    summ=[]
    for support,g in [("all",a),("known",a[a.known_species]),("novel",a[~a.known_species])]:
        s=g.groupby(["roster","holdout","model","forest","species"]).loss.mean().groupby(["roster","holdout","model","forest"]).mean().unstack("model")
        for (r,h),f in s.groupby(level=[0,1]):
            for m in MODELS[r]:
                v=f[m]
                assert v.notna().all()
                summ.append(dict(roster=r,holdout=h,support=support,model=m,forests=len(v),loss=v.mean(),gain_vs_phylogeny=(f.phylogeny-v).mean(),wins_vs_phylogeny=int((v<f.phylogeny).sum())))
    ss=pd.DataFrame(summ)
    ss.to_csv(OUT/"summary.csv",index=False)
    # Paired forest counts versus each relevant simpler parent.
    parents={"diet16":{"diet":"phylogeny"},"diet11":{"diet":"environment","diet_context":"diet"},"traits11":{"traits":"environment","wing_context":"traits","call_context":"traits","both_context":"traits"},"joint11":{"diet":"environment","traits":"environment","joint":"environment","joint_diet_context":"joint","joint_wing_context":"joint","joint_call_context":"joint","joint_context":"joint"}}
    site=a.groupby(["roster","holdout","model","forest","species"]).loss.mean().groupby(["roster","holdout","model","forest"]).mean().unstack("model")
    gates=[]
    for r,ms in parents.items():
        for m,parent in ms.items():
            v=site.loc[r]
            scores=[]
            for h,g in v.groupby(level=0):
                x=g[parent]-g[m];y=g.phylogeny-g[m]
                scores.append(dict(holdout=h,gain_parent=x.mean(),wins_parent=int((x>0).sum()),gain_phylo=y.mean(),wins_phylo=int((y>0).sum()),forests=len(g)))
            passed=all(x["gain_parent"]>0 and x["gain_phylo"]>0 and x["wins_parent"]>x["forests"]/2 and x["wins_phylo"]>x["forests"]/2 for x in scores)
            gates.append(dict(roster=r,model=m,parent=parent,passed=bool(passed),scores=scores))
    (OUT/"gates.json").write_text(json.dumps(gates,indent=2)+"\n")
    print(ss.query("support=='all'").to_string(index=False))
    print("FULL FIT COEFFICIENTS")
    print(b.query("holdout=='full'").to_string(index=False))
    print("FULL FIT VARIANCES")
    print(c.query("holdout=='full'").to_string(index=False))
    print("GATES",json.dumps(gates))

if __name__=="__main__":
    with threadpool_limits(limits=1):main()
