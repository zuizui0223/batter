"""Post hoc history-depth diagnostics, including exhaustive one-donor thinning."""
import numpy as np
import pandas as pd
from features import KEY, OUT, case, prepare, save, table

def by_depth():
    # Do not re-fit on subgroups. Stratify existing held-forest predictions.
    v=pd.read_csv(OUT/"probabilities.csv").merge(pd.read_csv(OUT/"cases.csv"),on=KEY+["target"],validate="m:1")
    rows=[]
    for (block,m,one),g in v.groupby(["block","model",v.n_donors==1]):
        y=g.score/100
        def loss(p):
            return p*p-2*p*y+y
        a,b=loss(g.baseline_p),loss(g.p)
        np.testing.assert_allclose(a-b,g.gain,atol=1e-9)
        for name,w in [("original",g.weight),("forest",1/g.groupby("target").score.transform("size"))]:
            base,full=np.average([a,b],axis=1,weights=w)
            rows.append(dict(block=block,model=m,history="one" if one else "multiple",weighting=name,
                    rows=len(g),pairs=g.groupby(KEY).ngroups,targets=g.target.nunique(),
                    baseline_loss=base,loss=full,gain=base-full))
    save(rows,"cv_depth")

def thin():
    pool=prepare()
    z=table(pool)
    many=z[z.n_donors>1]
    original=set(map(tuple,many[KEY].to_numpy()))
    rows=[]
    for info,sites,attr,ext in pool:
        m=len(sites)
        if m<3:
            continue
        for f in sites:
            donors=[g for g in sites if g!=f]
            full=case(info,sites,attr,f,donors,{})
            for h in donors:
                r=case(info,sites,attr,f,[h],{})
                if r is None:
                    continue
                # Equal probability across the m targets, then m-1 donors, before selection.
                rows.append(dict(a=r["a"],b=r["b"],target=f,donor=h,sites=m,
                                 same_guild=r["same_guild"],score=r["score"],weight=1/m/(m-1),
                                 original_pair=(r["a"],r["b"]) in original,
                                 original_case=full is not None))
    u=pd.DataFrame(rows)
    assert len(original)==34 and len(u)==313
    assert set(map(tuple,u[u.original_case][KEY+["target"]].to_numpy()))==set(map(tuple,many[KEY+["target"]].to_numpy()))
    save(u,"one_donor")
    def summarize(sample,g):
        out=[]
        for k,v in g.groupby("same_guild"):
            out.append(dict(sample=sample,guild="same" if k else "different",rows=len(v),
                    unique_cases=v.groupby(KEY+["target"]).ngroups,pairs=v.groupby(KEY).ngroups,
                    targets=v.target.nunique(),score=np.average(v.score,weights=v.weight)))
        return out
    rows=(summarize("two_sites",z[z.n_donors==1])+summarize("three_plus_full",many)+
          summarize("three_plus_thinned",u)+summarize("thinned_same_pairs",u[u.original_pair])+
          summarize("thinned_same_cases",u[u.original_case])+summarize("thinned_new_cases",u[~u.original_case]))
    save(rows,"depth")
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=="__main__":
    by_depth()
    thin()
