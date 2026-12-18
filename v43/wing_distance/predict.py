"""Cross-fit three two-species ordering rules without sharing targets or focal taxa."""
import numpy as np
import pandas as pd
from scipy.special import expit
from records import records,panels,forest,save,KEY,HERE

MODELS={"history":["X"],"wing":["W"],"joint":["X","W"]}


def examples(t):
    # Recompute after removing all outer test forests, including any influence on donors.
    z=t.copy()
    g=z.groupby(KEY)
    z["n_donors"]=g.gap.transform("size")-1
    z=z[z.n_donors>0].copy()
    z["X"]=(z.groupby(KEY).gap.transform("sum")-z.gap)/(25*z.n_donors)
    z.loc[z.X.abs()<1e-12,"X"]=0.
    z["W"]=z.D/.1
    z["q"]=(1+z.s)/2
    return z


def fit(U,R,q):
    # Each row of R contains the permitted training weights for one outer case.
    # Batched Newton steps on sum of pair-average cross-entropies + ||beta||^2/2.
    m,d=len(R),U.shape[1]
    beta=np.zeros((m,d))
    hessian_products=(U[:,:,None]*U[:,None,:]).reshape(len(U),d*d)
    for _ in range(40):
        p=expit(beta@U.T)
        grad=(R*(p-q))@U+beta
        if np.max(np.abs(grad))<1e-10:
            return beta
        h=((R*p*(1-p))@hessian_products).reshape(m,d,d)+np.eye(d)
        beta-=np.linalg.solve(h,grad[:,:,None])[:,:,0]
    raise ArithmeticError("Penalized logistic fit did not converge")


def forecast(t,exclude_genus=False):
    full=examples(t)
    blocks=[]
    for f,test in full.groupby("target"):
        test=test.copy()
        train=examples(t[t.target!=f])
        assert f not in set(train.target) and train.n_donors.min()>=1
        def names(data):
            labels=data[KEY].to_numpy()
            return np.array([[s.split("_")[0] for s in row] for row in labels]) if exclude_genus else labels
        A,B=names(test),names(train)
        keep=np.ones((len(test),len(train)),dtype=bool)
        for i in (0,1):
            for j in (0,1):
                keep &= A[:,i,None]!=B[None,:,j]
        R=keep/(train.n_donors.to_numpy()+1)
        test["train_rows"]=keep.sum(axis=1)
        test["train_pairs"]=np.rint(R.sum(axis=1)).astype(int)
        np.testing.assert_allclose(test.train_pairs,R.sum(axis=1))
        assert test.train_pairs.min()>0
        for model,cols in MODELS.items():
            beta=fit(train[cols].to_numpy(),R,train.q.to_numpy())
            for j,c in enumerate(cols):
                test[model+"_"+c.lower()]=beta[:,j]
            eta=(test[cols].to_numpy()*beta).sum(axis=1)
            p=expit(eta)
            test[model+"_p"]=p
            test["brier_"+model]=p*p-2*test.q*p+test.q
            test["score_"+model]=50+50*np.sign(eta)*test.s
        blocks.append(test)
    z=pd.concat(blocks,ignore_index=True).sort_values(KEY+["target"]).reset_index(drop=True)
    z["delta_brier"]=z.brier_joint-z.brier_history
    z["delta_score"]=z.score_joint-z.score_history
    z["directions"]=np.select([z.X==0,z.X*z.W>0],["history_tied","same"],"opposed")
    assert len(z)==len(full) and not z.duplicated(KEY+["target"]).any()
    return z


def report(z,tag):
    fields=[name+"_"+m for m in MODELS for name in ["brier","score"]]+["delta_brier","delta_score"]
    p=z.groupby(KEY)[fields].mean()
    f=z.groupby("target")[fields].mean()
    return [dict(scenario=tag,weight=key,pairs=len(p),forests=len(f),rows=len(z),**tab.mean().to_dict())
            for key,tab in [("pair",p),("forest",f)]]


def diagnostics(z):
    wt=1/(z.n_donors+1)/z.groupby(KEY).ngroups
    assert np.isclose(wt.sum(),1.)
    out=[]
    for key,b in z.groupby("directions"):
        w=wt.loc[b.index]
        out.append(dict(directions=key,rows=len(b),pairs=b.groupby(KEY).ngroups,weight=w.sum(),
                        **{c:w@b[c]/w.sum() for c in ["score_history","score_wing","score_joint",
                                                       "brier_history","brier_wing","brier_joint"]},
                        contribution_score=w@b.delta_score,contribution_brier=w@b.delta_brier))
    save(out,"directions")
    f=z.assign(pair_weight=wt).groupby("target").agg(
        rows=("q","size"),pair_weight=("pair_weight","sum"),
        **{c:(c,"mean") for c in z if c.startswith(("score_","brier_","delta_"))})
    save(f.reset_index(),"by_forest")


def main():
    x=records()
    p=panels(x)
    t=forest(p)
    z=forecast(t)
    save(z,"forecasts")
    diagnostics(z)
    summary=report(z,"main")
    for label,mask in [("one",z.n_donors==1),("multiple",z.n_donors>1),("nonzero_history",z.X!=0)]:
        summary+=report(z[mask],label)
    summary+=report(forecast(t,exclude_genus=True),"no_shared_genus")
    # Historical coverage means the exact same eligible pairs as the previous turnover study.
    earlier=pd.read_csv(HERE.parent/"turnover/results/contrasts.csv").dropna(subset=["wing_a"])
    assert earlier.pair.nunique()==243
    old=set(earlier.pair)
    clean=~(p.a.eq("artibeus_lituratus")|p.b.eq("artibeus_lituratus"))
    choices=[("prior_coverage",p[(p.a+" / "+p.b).isin(old)]),
             ("without_lituratus",p[clean]),("ten",p[p.n>=10]),("verified_zeros",p[p.flag==0])]
    for label,subset in choices:
        v=forecast(forest(subset))
        summary+=report(v,label)
    save(summary,"models")
    print(pd.DataFrame(summary)[["scenario","weight","pairs","rows","delta_brier","delta_score"]].round(6).to_string(index=False))
    out=[]
    for f in sorted(t.target.unique()):
        v=forecast(t[t.target!=f])
        out+=report(v,f)
    save(out,"delete_refit")


if __name__=="__main__":
    main()
