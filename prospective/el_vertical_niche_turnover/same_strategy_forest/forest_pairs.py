"""Observed and held-out comparisons in percentage points (second species minus first)."""
from itertools import combinations
import numpy as np
import pandas as pd
from inputs import HERE, FIELDS, database, write

ID=["method","a","b"]
SITE=ID+["forest"]
FLAGS={("capture","PedrasGrandes"),("capture","Makiling"),("capture","BDFFP"),("acoustic","Amana")}


def comparisons(field,cut=5,cap=30,clean=False,nosplit=False,draws=False):
    traits=pd.read_csv(HERE/"reported_strategy.csv")
    if nosplit:
        traits=traits[~traits.split_source]
    g=field.merge(traits,on="species",validate="many_to_one")
    g=g[(g.low+g.high>=cut)&(g.effort_ratio>0)].copy()
    if clean:
        g=g[[k not in FLAGS for k in zip(g.method,g.forest)]]
    g=g.sort_values(["method","forest","condition","species"])
    n=g.low+g.high
    mult=n.clip(upper=cap)/n if cap else np.ones(len(n))
    H=g.high*mult+.5
    L=g.low*mult+.5
    g["q"]=100*H/(H+g.effort_ratio*L)
    g["strategy"]=g[FIELDS].astype(str).agg("|".join,axis=1)
    rng=np.random.default_rng(104)
    sims={}
    if draws:
        for r,h,l in zip(g.itertuples(),H,L):
            u=rng.beta(h,l,2000)
            sims[r.panel_id,r.species]=100*u/(u+r.effort_ratio*(1-u))
    rows=[]
    for (forest,method,cond,strategy),sub in g.groupby(["forest","method","condition","strategy"]):
        for a,b in combinations(sub.itertuples(),2):
            rows.append((method,a.species,b.species,forest,cond,a.panel_id,strategy,b.q-a.q,a.q,b.q))
    panels=pd.DataFrame(rows,columns=SITE+["condition","panel","strategy","delta","q_a","q_b"])
    data=panels.groupby(SITE,as_index=False).agg(delta=("delta","mean"),q_a=("q_a","mean"),q_b=("q_b","mean"),
              strategy=("strategy","first"),conditions=("condition","size"))
    if draws:
        probs={}
        for key,sub in panels.groupby(SITE):
            _,a,b,_=key
            v=np.mean([sims[i,b]-sims[i,a] for i in sub.panel],axis=0)
            probs[key]=(np.mean(v>5),np.mean(v< -5))
        data["p_plus"],data["p_minus"]=zip(*(probs[k] for k in data[SITE].itertuples(index=False,name=None)))
    return data,panels


def recurrent(data):
    return data[data.groupby(ID).forest.transform("size")>=3].copy()


def pairs(data,band):
    rows=[]
    for key,g in recurrent(data).groupby(ID):
        y=g.delta.to_numpy()
        plus=(y>band+1e-10).sum()
        minus=(y< -band-1e-10).sum()
        near=len(g)-plus-minus
        state="reversal" if plus and minus else ("all_near" if not plus+minus else ("direction_and_near" if near else "one_direction"))
        rows.append((*key,g.strategy.iloc[0],len(g),plus,minus,near,state,y.min(),y.max(),np.median(np.abs(y)),
                     y.max()-y.min(),(g.p_plus.max()>=.9 and g.p_minus.max()>=.9) if "p_plus" in g else None))
    return pd.DataFrame(rows,columns=ID+["strategy","forests","above","below","near","pattern","min_pp","max_pp","median_abs_pp","span_pp","opposed_90"])


def history(data):
    eligible=recurrent(data)
    rows=[]
    for (method,forest),g in eligible.groupby(["method","forest"]):
        train=data[(data.method==method)&(data.forest!=forest)]
        rr=train.groupby(["a","b"]).delta.agg(["mean","size",lambda s:s.abs().mean()])
        for r in g.itertuples():
            mu,n,gap=rr.loc[r.a,r.b]
            # All generic donors are within a shared strategy; first use the identical
            # strategy code. Also record the broader same-strategy-dyad baseline.
            other=train[(~train.a.isin([r.a,r.b]))&(~train.b.isin([r.a,r.b]))]
            def mean_gap(t):
                return t.delta.abs().groupby(t.forest).mean().mean() if len(t) else np.nan
            rows.append((method,r.a,r.b,forest,r.strategy,r.delta,n,mu,gap,mean_gap(other[other.strategy==r.strategy]),mean_gap(other)))
    return pd.DataFrame(rows,columns=SITE+["strategy","delta","donors","pred","gap_pred","generic_identical","generic_all"])


def credit(x,y):
    return np.where((np.abs(x)<1e-10)|(np.abs(y)<1e-10),.5,(x*y>0).astype(float))


def balanced(g,values):
    s=pd.Series(np.asarray(values),index=g.index)
    return s.groupby(g.forest).mean().mean()


def score(g):
    gap=g.gap_pred if "gap_pred" in g else abs(g.pred)
    return dict(n=len(g),dyads=len(g[["a","b"]].drop_duplicates()),forests=g.forest.nunique(),
         agreement=balanced(g,credit(g.pred,g.delta)),signed_mae=balanced(g,abs(g.pred-g.delta)),
         zero_mae=balanced(g,abs(g.delta)),gap_mae=balanced(g,abs(gap-abs(g.delta))))


def main():
    field,_=database()
    summaries=[]
    for label,opts in [("primary",{"draws":True}),("min10",{"cut":10,"draws":True}),("uncapped",{"cap":None}),
                       ("campaign_audit",{"clean":True,"draws":True}),("campaign_min10",{"clean":True,"cut":10,"draws":True}),("no_split",{"nosplit":True})]:
        data,panels=comparisons(field,**opts)
        h=history(data)
        if label=="primary":
            write(recurrent(data),"forest_differences")
            write(h,"history_predictions")
        for band in ([0,5,10] if label=="primary" else [5]):
            dy=pairs(data,band)
            if label=="primary" and band==5:
                write(dy,"dyad_patterns")
            for m,g in dy.groupby("method"):
                q=h[h.method==m]
                row=dict(setting=label,band_pp=band,method=m,**score(q),species=len(set(g.a)|set(g.b)),
                         median_pair_gap=g.median_abs_pp.median(),median_pair_span=g.span_pp.median(),
                         opposed_90=g.opposed_90.sum() if "draws" in opts else np.nan)
                for k in ["one_direction","direction_and_near","reversal","all_near"]:
                    row[k]=sum(g.pattern==k)
                for generic in ["generic_all","generic_identical"]:
                    keep=q.dropna(subset=[generic])
                    row[generic+"_n"]=len(keep)
                    row[generic+"_mae"]=balanced(keep,abs(keep[generic]-abs(keep.delta)))
                    row[generic+"_pair_mae"]=balanced(keep,abs(keep.gap_pred-abs(keep.delta)))
                summaries.append(row)
    write(pd.DataFrame(summaries),"ecology_summary")


if __name__=="__main__":
    main()
