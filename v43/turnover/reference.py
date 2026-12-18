"""Shared draws for all comparisons reusing a species-by-panel record."""
import sys
import numpy as np
import pandas as pd
from pairs import HERE, save, weights, high, slope_weights, sign

sys.path.insert(0,str(HERE.parent))
from sampler import draw

B=19999
SEED=2026121809

def coefficients(z,d):
    # Statistics are linear in the score of each raw cross-panel comparison.
    # Collapse into a single matrix so that every draw has the same grouping.
    top=high(d.bc)
    inside=d.groupby("pair").bc.agg(["min","max"])
    dual=inside.index[high(inside["max"])&~high(inside["min"])]
    both=d.pair.isin(dual)
    def w(mask):
        out=np.zeros(len(d))
        out[mask]=weights(d[mask])
        return out
    W=pd.DataFrame(dict(overall=weights(d),high=w(top),same_high=w(top&both),
                        same_low=w((~top)&both),slope=slope_weights(d),adjusted=slope_weights(d,adjust=True)))
    W["change"]=W.same_high-W.same_low
    loc=pd.MultiIndex.from_frame(d[["pair","link"]])
    index=loc.get_indexer(pd.MultiIndex.from_frame(z[["pair","link"]]))
    assert index.min()>=0
    M=(W.to_numpy()/d.n_panels.to_numpy()[:,None])[index]
    np.testing.assert_allclose(z.score.to_numpy()@M,d.score.to_numpy()@W.to_numpy(),atol=1e-10)
    return M, list(W.columns)

def generator(x,key):
    rng=np.random.default_rng(SEED)
    if key=="fixed_upper_totals":
        u=draw(x.N,x.U,x.r,x.name,B,SEED+1)
        return 100*u/(u+(x.N.to_numpy()-u)*x.r.to_numpy())
    y=np.tile(x.y.to_numpy(),(B,1))
    if key=="panel_shuffle":
        for _,g in x.groupby("panel"):
            y[:,g.index]=rng.permuted(y[:,g.index],axis=1)
    elif key=="species_forest_shuffle":
        for _,g in x.groupby("name"):
            by=list(g.groupby("forest"))
            v=np.array([part.y.mean() for _,part in by])
            draws=rng.permuted(np.tile(v,(B,1)),axis=1)
            for j,(_,part) in enumerate(by):
                y[:,part.index]=draws[:,j,None]
    else:
        raise ValueError(key)
    return y

def simulate(x,z,d):
    M,columns=coefficients(z,d)
    i,j,k,l=z[["i","j","k","l"]].to_numpy().T
    def get(y):
        return (50+50*sign(y[:,i]-y[:,j])*sign(y[:,k]-y[:,l]))@M
    results=[]
    for model in ["panel_shuffle","fixed_upper_totals","species_forest_shuffle"]:
        if model=="species_forest_shuffle":
            y0=x.groupby(["name","forest"]).y.transform("mean").to_numpy()
        else:
            y0=x.y.to_numpy()
        observed=get(y0[None,:])[0]
        if model!="species_forest_shuffle":
            np.testing.assert_allclose(observed,z.score.to_numpy()@M,atol=1e-10)
        Y=generator(x,model)
        sims=np.concatenate([get(Y[start:start+256]) for start in range(0,B,256)])
        for label,val,s in zip(columns,observed,sims.T):
            p_lo=(1+(s<=val+1e-9).sum())/(B+1)
            p_hi=(1+(s>=val-1e-9).sum())/(B+1)
            results.append(dict(reference=model,stat=label,draws=B,observed=val,expected=s.mean(),
                              q025=np.quantile(s,.025),q975=np.quantile(s,.975),
                              lower=p_lo,upper=p_hi,twosided=min(1.,2*min(p_lo,p_hi))))
        del Y
    save(results,"reference")
    return pd.DataFrame(results)
