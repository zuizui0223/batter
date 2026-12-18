"""Build focal pair contrasts in the capture stratum archive."""
from pathlib import Path
from itertools import combinations, product
from collections import defaultdict
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/"results"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE.parent/"pooled"))
from model import KM, LEGACY, MAP, RAW, X, DATA

def save(rows, stem):
    pd.DataFrame(rows).to_csv(OUT/(stem+".csv"),index=False,float_format="%.12g",lineterminator="\n")

def sign(v):
    return np.where(abs(v)<1e-9,0.,np.sign(v))

def high(x,level=.8):
    return x>=level-1e-12

def inputs(focal=5,other=1,names=True,legacy=True,verified=False):
    name_map=MAP if names else {}
    x=X.loc[X.N>=focal].copy()
    a=RAW.loc[RAW.count_total>=other].copy()
    if not legacy:
        x=x[~x.sp.isin(LEGACY)].copy()
        a=a[~a.taxon_key.isin(LEGACY)].copy()
    if verified:
        x=x[x.flag.eq(0)].copy()
    a["name"]=a.taxon_key.replace(name_map)
    x["name"]=x.sp.replace(name_map)
    assert not a.duplicated(["panel_id","name"]).any()
    assert not x.duplicated(["panel","name"]).any()
    assert x.groupby("panel").r.nunique().eq(1).all()
    x["guild"]=np.select([x.fruit>=50,x.plant<=.2],["fruit","animal"],"unknown")
    x=x.sort_values(["panel","name"]).reset_index(drop=True)
    counts=a.pivot(index="panel_id",columns="name",values="count_total").fillna(0.)
    return x,counts

def build(**kwargs):
    x,counts=inputs(**kwargs)
    sites=defaultdict(lambda:defaultdict(list))
    col={s:i for i,s in enumerate(counts.columns)}
    background={p:t.to_numpy() for p,t in counts.iterrows()}
    for p,g in x.groupby("panel"):
        if p not in background:
            continue
        for r,s in combinations(g.itertuples(),2):
            a,b=r.name,s.name
            assert a<b
            c=background[p].copy()
            for species in (a,b):
                if species in col:
                    c[col[species]]=0
            if not c.sum():
                continue
            rel=c/c.sum()
            sites[a,b][r.forest].append((r.Index,s.Index,rel,c.sum(),p))
    rows=[]
    n=x.N.to_numpy()
    eff=x.r.to_numpy()
    y=x.y.to_numpy()
    guild=x.guild.to_numpy()
    for (a,b),fs in sorted(sites.items()):
        if len(fs)<2:
            continue
        for u,v in combinations(sorted(fs),2):
            for (i,j,c,nt,p),(k,l,d,mt,q) in product(fs[u],fs[v]):
                g1,g2=y[i]-y[j],y[k]-y[l]
                # Order can also be computed before applying any shared effort correction.
                qsign=sign(g1)*sign(g2)
                co=((c>0)&(d>0)).sum()
                richness1,richness2=(c>0).sum(),(d>0).sum()
                rows.append(dict(a=a,b=b,pair=a+" / "+b,f=u,h=v,link=u+" / "+v,
                    p=p,q=q,i=i,j=j,k=k,l=l,n_forests=len(fs),
                    bc=abs(c-d).sum()/2,jaccard=1-co/(richness1+richness2-co),
                    overlap_loss=1-co/min(richness1,richness2),km=KM.at[u,v],
                    n_other1=nt,n_other2=mt,richness1=richness1,richness2=richness2,
                    gap1=g1,gap2=g2,score=50*(1+qsign),tie=float(qsign==0),
                    gap_change=abs(abs(g1)-abs(g2)),count_risk=sum(1/n[t] for t in [i,j,k,l]),
                    other_diff=abs(np.log(nt/mt)),effort_diff=abs(np.log(eff[i]/eff[k])),
                    congeneric=a.split("_")[0]==b.split("_")[0],
                    guild=guild[i] if guild[i]==guild[j] and guild[i]!="unknown" else "other"))
    df=pd.DataFrame(rows)
    assert np.allclose(sign(df.gap1)*sign(df.gap2),sign(df.score-50))
    return x,df

def collapse(z):
    keys=["pair","a","b","link","f","h","congeneric","guild"]
    fields=["bc","jaccard","overlap_loss","km","score","tie","gap_change","count_risk","other_diff","effort_diff"]
    groups=z.groupby(keys,sort=True)
    tab=groups[fields].mean()
    tab["n_panels"]=groups.size()
    return tab.reset_index()

def weights(d,group="pair"):
    return (1/d.groupby(group)[group].transform("size")/d[group].nunique()).to_numpy()

def slope_weights(d,metric="bc",adjust=False):
    # Each pair has unit total weight. Pairs seen at only two sites contribute zero.
    control=["km","other_diff","effort_diff","count_risk"] if adjust else []
    a=d[[metric]+control].copy()
    a[metric]*=10
    if adjust:
        a["km"]=np.log1p(a.km)
    a-=a.groupby(d.pair).transform("mean")
    a=a.to_numpy()
    w=weights(d)
    design=np.sqrt(w)[:,None]*a
    if np.linalg.matrix_rank(design)!=len(control)+1:
        return np.full(len(d),np.nan)
    return np.linalg.pinv(design)[0]*np.sqrt(w)

def summary(d,tag,metric="bc",cut=.8):
    # Forest combinations are the rows. Cross-pair comparisons are descriptive only.
    x=d[metric]
    top=d[high(x,cut)]
    sub=d[~high(x,cut)]
    eligible=d.groupby("pair")[metric].agg(["size","min","max"])
    fit=eligible[(eligible["size"]>1)&((eligible["max"]-eligible["min"])>1e-10)]
    near=sub.groupby("pair").score.mean()
    far=top.groupby("pair").score.mean()
    keep=far.index.intersection(near.index)
    return dict(scenario=tag,metric=metric,threshold=cut,species=len(set(d.a)|set(d.b)),
                forests=len(set(d.f)|set(d.h)),links=d.link.nunique(),pairs=d.pair.nunique(),
                rows=len(d),overall=weights(d)@d.score,
                high_pairs=top.pair.nunique(),high_rows=len(top),high_links=top.link.nunique(),
                high_forests=len(set(top.f)|set(top.h)),high_mean=far.mean(),low_mean=near.mean(),
                high_link_mean=top.groupby("link").score.mean().mean(),
                overlap_pairs=len(keep),paired_high=far.loc[keep].mean(),paired_low=near.loc[keep].mean(),
                paired_change=(far.loc[keep]-near.loc[keep]).mean(),
                slope_pairs=len(fit),slope_rows=fit["size"].sum(),
                slope=slope_weights(d,metric)@d.score,
                adjusted=slope_weights(d,metric,True)@d.score,
                gap_slope=slope_weights(d,metric)@d.gap_change)

def predict(z,d):
    # Hold all panels of the target out at once. Predict order, not gap magnitude.
    contrasts=z.groupby(["pair","f","p"]).gap1.first()
    extra=z.groupby(["pair","h","q"]).gap2.first()
    extra.index.names=contrasts.index.names
    all_gaps=contrasts.combine_first(extra)
    # Assert repeated uses of one panel have the same focal observation.
    for r in z.itertuples():
        assert abs(all_gaps[r.pair,r.f,r.p]-r.gap1)<1e-9 and abs(all_gaps[r.pair,r.h,r.q]-r.gap2)<1e-9
    forest=all_gaps.groupby(level=[0,1]).mean()
    signs=all_gaps.map(lambda x:0 if abs(x)<1e-9 else np.sign(x)).groupby(level=[0,1]).mean()
    rows=[]
    for pair,t in d.groupby("pair"):
        names=sorted(set(t.f)|set(t.h))
        if len(names)<3:
            continue
        table={r.link:r.bc for r in t.itertuples()}
        for f in names:
            train=[h for h in names if h!=f]
            bc=np.array([table[" / ".join(sorted([f,h]))] for h in train])
            km=KM.loc[f,train].to_numpy()
            g=np.array([forest[pair,h] for h in train])
            w=np.maximum(0.,1-bc)
            same=bc<=bc.min()+1e-12
            closest=km<=km.min()+1e-8
            vals=dict(history=g.mean(),similarity=np.average(g,weights=w) if w.sum()>1e-12 else g.mean(),
                      closest_community=g[same].mean(),closest_geography=g[closest].mean())
            obs=signs[pair,f]
            row=dict(pair=pair,target=f,n_train=len(g),donors="|".join(train),
                     mean_sign=obs,min_bc=bc.min(),max_bc=bc.max(),uniform_fallback=int(w.sum()<=1e-12))
            for key,v in vals.items():
                row[key+"_gap"]=v
                row[key]=50*(1+obs*float(sign(v)))
            rows.append(row)
    folds=pd.DataFrame(rows)
    results=[]
    for name in vals:
        w=weights(folds)
        score=w@folds[name]
        results.append(dict(model=name,pairs=folds.pair.nunique(),forests=folds.target.nunique(),
                            rows=len(folds),pair_mean=score,delta=score-w@folds.history,
                            forest_mean=weights(folds,"target")@folds[name],
                            wins=(folds[name]>folds.history+1e-9).sum(),
                            losses=(folds[name]<folds.history-1e-9).sum()))
    return folds,pd.DataFrame(results)
