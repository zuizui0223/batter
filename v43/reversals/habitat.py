"""Exact forest-label diagnostic and refits with the entire history reselected."""
from itertools import permutations, combinations
import pandas as pd
import numpy as np
from features import save,table,prepare,environment,KEY,OUT
from models import BASE,CTRL,augment,fit,model_scores,scores,slope

def exact(u):
    names=sorted(set(u.target)|set(u.donors.str.split("|").explode()))
    assert len(names)==9
    d=environment()[1].loc[names,names].to_numpy()
    a,b=np.triu_indices(len(names),1)
    M=np.zeros((len(u),len(a)))
    edges=dict(zip(zip(a,b),range(len(a))))
    for i,r in enumerate(u.itertuples()):
        for donor in r.donors.split("|"):
            h=tuple(sorted([names.index(r.target),names.index(donor)]))
            M[i,edges[h]]=1/r.n_donors
    np.testing.assert_allclose(M@d[a,b],u.profile,atol=1e-9)
    perm=np.array(list(permutations(range(len(names)))),dtype=np.int8)
    result=[]
    for k,cols in [("base",BASE),("age",BASE+["age"]),("adjusted",CTRL+["distance","effort","age","different"])]:
        w=np.sqrt(u.weight.to_numpy())
        Z=np.column_stack([np.ones(len(u)),u[cols]])*w[:,None]
        Q=np.linalg.qr(Z,mode="reduced")[0]
        def remove(A):
            return A-Q@(Q.T@A)
        y=remove(w*u.score.to_numpy())
        A=remove(M*w[:,None])
        B=A.T@A
        c=A.T@y
        def stats(p):
            x=d[p[:,a],p[:,b]]
            return x@c/np.sqrt(((x@B)*x).sum(1)*(y@y))
        s=np.concatenate([stats(v) for v in np.array_split(perm,90)])
        assert np.isfinite(s).all()
        actual=s[0]
        both=np.mean(np.abs(s)>=abs(actual)-1e-10)
        result.append(dict(model=k,rows=len(u),labels=len(names),permutations=len(s),
                     slope=slope(u,cols,"profile"),partial_r=actual,p_abs=both,
                     q025=np.quantile(s,.025),q975=np.quantile(s,.975)))
    save(result,"profile_permutation")
    print(pd.DataFrame(result).round(4).to_string(index=False),flush=True)


def matched(s):
    # A common nonempty donor set defines disagreement for both targets independently of their outcomes.
    eligible=s[(s["first"]!="tie")&(s["second"]!="tie")&(s["first"]!=s["second"])].copy()
    rows=[]
    for c in s.filter(like="_diff"):
        r=eligible.assign(x=eligible[c]*np.sign(eligible.yf-eligible.yh)).dropna(subset=["x"])
        means=r.groupby(KEY).x.mean()
        rows.append(dict(variable=c,n_rows=len(r),n_pairs=len(means),positive=(means>1e-9).sum(),
                         negative=(means < -1e-9).sum(),mean=means.mean(),median=means.median()))
    save(rows,"paired_differences")


def refit(pool):
    eligible=lambda x:augment(x.dropna(subset=["profile"]))
    source=eligible(table(pool))
    allforests=sorted(set(source.target)|set(source.donors.str.split("|").explode()))
    memo={}
    def get(exclude):
        key=tuple(sorted(exclude))
        if key not in memo:
            memo[key]=eligible(table(pool,list(key)))
        return memo[key]
    results=[]
    for omitted in ["none"]+allforests:
        remove=[] if omitted=="none" else [omitted]
        z=get(remove)
        runs=[]
        for f,t in z.groupby("target"):
            u=get(remove+[f])
            for label,cols in [("baseline",BASE),("age",BASE+["age"]),("age_profile",BASE+["age","profile"])]:
                p=fit(u,t,cols)
                a=model_scores(t,p,np.full(len(t),.5),label,"forest")
                a["n_train"]=len(u)
                runs.append(a)
        rows=scores(pd.concat(runs))
        rows["omitted"]=omitted
        results.append(rows)
    output=pd.concat(results)
    save(output,"profile_refit")
    ref=pd.read_csv(OUT/"cv.csv").query("model=='age_profile' and block=='forest'")
    for r in ref.itertuples():
        tmp=output[(output.omitted=="none")&(output.weighting==r.weighting)].set_index("model")
        np.testing.assert_allclose([r.loss,r.baseline_loss],[tmp.loc["age_profile","loss"],tmp.loc["age","loss"]])
    print(output[output.weighting=="original"].pivot(index="omitted",columns="model",values="loss").round(4).to_string())


if __name__=="__main__":
    z=augment(pd.read_csv(OUT/"cases.csv"))
    exact(z.dropna(subset=["profile"]))
    matched(pd.read_csv(OUT/"shared_history.csv"))
    refit(prepare())
