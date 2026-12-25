"""Direct within-forest and within-strategy association, using species-level null draws."""
import numpy as np
import pandas as pd
from inputs import HERE,PAIR,database,write
from trait_models import trait_table


def calculate():
    _,sp=database()
    t=trait_table(sp,"db")
    field=pd.read_csv(HERE/"forest_differences.csv")
    arch=np.load(PAIR/"node_ages.npz")
    tips=list(arch["names"])
    ages=arch["ages_ma"]
    bm=np.mean([1-a/a.max() for a in ages],axis=0)
    eligible=set(t.index)&set(tips)
    field=field[field.a.isin(eligible)&field.b.isin(eligible)].copy()
    rng=np.random.default_rng(104)
    rows=[]
    for method,g in field.groupby("method"):
        g=g[g.groupby(["forest","strategy"]).a.transform("size")>=2].reset_index(drop=True)
        names=sorted(set(g.a)|set(g.b))
        ix=[tips.index(s) for s in names]
        ai,bi=[np.array([names.index(s) for s in g[k]]) for k in ["a","b"]]
        blocks=g.groupby(["forest","strategy"]).ngroup().to_numpy()
        n=np.bincount(blocks)
        w=1/g.groupby("forest").a.transform("size").to_numpy()/g.forest.nunique()
        def center(x):
            return x-(np.bincount(blocks,weights=x)/n)[blocks]
        def norm(x):
            x=center(x)
            scale=np.sqrt(w@(x*x))
            return x/scale if scale>1e-12 else np.zeros_like(x)
        y=center(np.abs(g.delta.to_numpy()))
        ss=w@(y*y)
        logt=np.log(t.loc[names].to_numpy())
        m=logt[:,0]
        time=np.sqrt(ages.mean(axis=0)[np.ix_(ix,ix)][ai,bi])
        base=np.column_stack((norm(time),norm(np.abs(m[ai]-m[bi]))))
        def fit(X):
            WX=np.sqrt(w)[:,None]*X
            coef,_,rank,_=np.linalg.lstsq(WX,np.sqrt(w)*y,rcond=None)
            return coef,1-w@((y-X@coef)**2)/ss,rank
        _,r0,_=fit(base)
        def with_traits(vals):
            A=np.column_stack((base,norm(abs(vals[ai,0]-vals[bi,0])),norm(abs(vals[ai,1]-vals[bi,1]))))
            return fit(A)
        out=dict(method=method,forests=g.forest.nunique(),species=len(names),dyads=len(g[["a","b"]].drop_duplicates()),
                 rows=len(g),forest_strategies=len(n),baseline_r2=r0)
        beta,r1,rank=with_traits(logt[:,1:])
        if rank<4:
            rows.append(dict(**out,estimable=False))
            continue
        tags=pd.concat([g[["a","strategy"]].rename(columns={"a":"species"}),g[["b","strategy"]].rename(columns={"b":"species"})]).drop_duplicates()
        assert tags.species.is_unique
        S=pd.get_dummies(tags.set_index("species").loc[names,"strategy"],dtype=float).values
        L=np.linalg.cholesky(bm[np.ix_(ix,ix)])
        fixed=np.linalg.solve(L,np.column_stack((S,m)))
        U,s,_=np.linalg.svd(fixed,full_matrices=True)
        r=np.linalg.matrix_rank(fixed)
        U,V=U[:,:r],U[:,r:]
        Y=np.linalg.solve(L,logt[:,1:])
        expected=U@(U.T@Y)
        resid=V.T@Y
        stats=[]
        for _ in range(999):
            Q,R=np.linalg.qr(rng.normal(size=(V.shape[1],V.shape[1])))
            Q*=np.where(np.diag(R)>=0,1,-1)
            ys=L@(expected+V@Q@resid)
            _,rs,rank_sim=with_traits(ys)
            assert rank_sim==4
            stats.append(rs-r0)
        inc=r1-r0
        rows.append(dict(**out,estimable=True,wing_pp_per_sd=beta[2],voice_pp_per_sd=beta[3],full_r2=r1,
            incremental_r2=inc,null_mean=np.mean(stats),null_upper=(1+sum(i>=inc-1e-12 for i in stats))/1000,residual_df=V.shape[1]))
    write(pd.DataFrame(rows),"within_strategy_association")


if __name__=="__main__":
    calculate()
