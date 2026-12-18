"""Exploratory references for the observed agreement of morphology with rank history."""
import numpy as np
import pandas as pd
from records import records,panels,forest,KEY,OUT,save
from conditional import B,SEED


def evaluate(x,t,p):
    tid=pd.MultiIndex.from_frame(t[KEY+["target"]])
    rows=tid.get_indexer(pd.MultiIndex.from_frame(p[KEY+["target"]]))
    i,j=p.loc[rows>=0,["i","j"]].to_numpy().T
    rows=rows[rows>=0]
    size=t.panels.to_numpy()
    pair=t.groupby(KEY).ngroup().to_numpy()
    freq=np.bincount(pair)[pair]
    site=pd.factorize(t.target,sort=True)[0]
    names=pd.Index(sorted(set(t.a)|set(t.b)))
    a,b=names.get_indexer(t.a),names.get_indexer(t.b)
    ratio=x.groupby("name").wing.first().loc[names].to_numpy()
    def total(index,values):
        width=index.max()+1
        keys=index[None,:]+np.arange(len(values))[:,None]*width
        return np.bincount(keys.ravel(),weights=values.ravel(),minlength=width*len(values)).reshape(-1,width)
    def weakly_matched(y,traits):
        # Matrix of resamples x test records. Recompute co-occurrence comparisons and donors.
        gaps=y[:,i]-y[:,j]
        current=total(rows,gaps)/size
        s=total(rows,np.sign(gaps.round(10)))/size
        hist=(total(pair,current)[:,pair]-current)/(freq-1)
        direction=np.sign(hist.round(10))
        score=50+50*direction*s
        wing=np.sign(traits[:,a]-traits[:,b])
        positive=(direction*wing)>0
        negative=(direction*wing)<0
        def estimate(strata,width):
            keys=strata+np.arange(len(score))[:,None]*width
            def sums(value):
                return np.bincount(keys.ravel(),weights=(value/freq).ravel(),minlength=len(score)*width).reshape(-1,width)
            wp,wm=sums(positive),sums(negative)
            up,um=sums(positive*score),sums(negative*score)
            w=np.divide(1.,wp+wm,out=np.zeros_like(wp),where=(wp+wm)>0)
            # WLS indicator coefficient after absorbing forest x history-margin fixed effects.
            return ((up*wm-um*wp)*w).sum(1)/(wp*wm*w).sum(1)
        bins=np.searchsorted([10,25,50],abs(hist).round(9),side="right")
        return np.column_stack([estimate(np.zeros_like(bins),1),estimate(4*site+bins,4*(site.max()+1))])
    y=x.y.to_numpy()[None,:]
    obs=weakly_matched(y,ratio[None,:])[0]
    marginal=pd.read_csv(OUT/"margin.csv").iloc[0]
    cells=pd.read_csv(OUT/"within_forest.csv")
    np.testing.assert_allclose(obs,[marginal.difference,np.average(cells.difference,weights=cells.weight)],atol=1e-8)
    results=[]
    for method in ["all_species","within_genus","within_species_panels"]:
        sim_y=np.tile(y,(B,1))
        sim_traits=np.tile(ratio,(B,1))
        rng=np.random.default_rng(SEED+(1 if method=="within_species_panels" else 3))
        if method=="within_species_panels":
            for _,v in x.groupby("name"):
                sim_y[:,v.index]=rng.permuted(sim_y[:,v.index],axis=1)
        elif method=="all_species":
            sim_traits=rng.permuted(sim_traits,axis=1)
        else:
            genus=names.str.split("_").str[0]
            for g in sorted(set(genus)):
                ix=np.flatnonzero(genus==g)
                sim_traits[:,ix]=rng.permuted(sim_traits[:,ix],axis=1)
        sims=np.vstack([weakly_matched(sim_y[h:h+200],sim_traits[h:h+200]) for h in range(0,B,200)])
        assert np.isfinite(sims).all()
        for metric,val,vals in zip(["raw","forest_band"],obs,sims.T):
            lo=(1+(vals<=val+1e-9).sum())/(B+1)
            hi=(1+(vals>=val-1e-9).sum())/(B+1)
            results.append(dict(method=method,metric=metric,observed=val,expected=vals.mean(),draws=B,
                   q025=np.quantile(vals,.025),q975=np.quantile(vals,.975),lower=lo,upper=hi,p_two=min(1,2*min(lo,hi))))
    return pd.DataFrame(results)


if __name__=="__main__":
    x=records()
    p=panels(x)
    result=evaluate(x,forest(p),p)
    print(result.round(5).to_string(index=False))
    save(result,"order_reference")
